"""Exact, generation-atomic delivery of the Cellucid web application."""

from __future__ import annotations

import hashlib
import ipaddress
import json
import os
import re
import tempfile
import threading
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import quote, urlparse

from ._contracts import _protected_directories
from ._file_versions import file_version, path_version
from ._server_base import (
    CELLUCID_WEB_URL,
    WEB_ASSET_INVENTORY_FILENAME,
    _extract_web_build_id,
    _remove_web_cache_dir,
    _require_web_cache_directory_or_missing,
    _web_cache_dir,
)

_WEB_CACHE_SOURCE_FILENAME = ".cellucid-web-source.json"
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_MIME_RE = re.compile(
    r"^[a-z0-9][a-z0-9!#$&^_.+-]*/[a-z0-9][a-z0-9!#$&^_.+-]*"
    r"(?:; [a-z0-9][a-z0-9!#$&^_.+-]*=[a-z0-9][a-z0-9!#$&^_.+-]*)*$"
)
_WINDOWS_RESERVED_NAMES = {
    "CON",
    "PRN",
    "AUX",
    "NUL",
    *(f"COM{number}" for number in range(1, 10)),
    *(f"LPT{number}" for number in range(1, 10)),
}
_CACHE_LOCK = threading.RLock()
# RFC 6761 reserves this name for the loopback interface. IP literals are
# classified by the stdlib instead, which covers all of 127.0.0.0/8, ::1, and
# the IPv4-mapped forms.
_LOOPBACK_HOST_NAMES = frozenset({"localhost"})


def _is_loopback_host(hostname: str) -> bool:
    """Report whether a URL host unambiguously names this machine's loopback."""
    try:
        return ipaddress.ip_address(hostname).is_loopback
    except ValueError:
        return hostname in _LOOPBACK_HOST_NAMES


@dataclass(frozen=True)
class WebAsset:
    """One immutable object declared by the web build inventory."""

    path: str
    sha256: str
    bytes: int
    content_type: str


@dataclass(frozen=True)
class WebAssetInventory:
    """The exact published web build inventory.

    ``pages_without_isolation_headers`` names the pages of the build a host
    serves without the cross-origin isolation headers
    (:data:`cellucid._server_base.ISOLATION_HEADERS`), each by its asset path.
    """

    version: int
    build_id: str
    pages_without_isolation_headers: tuple[str, ...]
    assets: tuple[WebAsset, ...]


@dataclass(frozen=True)
class FetchedWebResponse:
    """A fully read HTTP response with required delivery metadata."""

    data: bytes
    content_type: str
    content_length: int


@dataclass(frozen=True)
class WebCachePrefetchSummary:
    """Result of establishing one complete local web build.

    ``unreachable`` is why the source could not be read when the cached build
    is served without it (offline), else None.
    """

    cache_dir: Path
    source_url: str
    build_id: str
    downloaded_files: int
    downloaded_bytes: int
    skipped_files: int
    unreachable: str | None = None


# What a start says when the source cannot be reached, word for word as the R
# package says it (`web-cache.R`; `tests/test_r_python_parity_contract.py`
# pins the two): the cached build served offline, or why nothing can be
# served and how to get the app.
WEB_APP_OFFLINE_NOTICE = "Could not reach {source}; serving the cached web app (build {build_id})."
WEB_APP_UNAVAILABLE = (
    "The Cellucid web app could not be downloaded from {source} ({reason}), and {cache}. "
    "Connect to the internet once, or set web_cache_dir to a folder that holds a verified build."
)
WEB_APP_NOT_CACHED = "no copy of it is cached in {cache_dir}"
WEB_APP_CACHE_UNVERIFIED = "the copy cached in {cache_dir} does not check out ({problem})"


def _require_source_url(value: str) -> str:
    if (
        not isinstance(value, str)
        or not value
        or value != value.strip()
        or any(character.isspace() for character in value)
    ):
        raise ValueError("source_url must be a non-empty URL without surrounding whitespace")
    if value.endswith("/"):
        raise ValueError("source_url must not end with '/'")
    parsed = urlparse(value)
    if parsed.scheme not in {"http", "https"} or not parsed.netloc:
        raise ValueError("source_url must be an absolute HTTP or HTTPS URL")
    if parsed.username is not None or parsed.password is not None:
        raise ValueError("source_url must not contain credentials")
    if parsed.query or parsed.fragment:
        raise ValueError("source_url must not contain a query or fragment")
    try:
        if parsed.hostname is None:
            raise ValueError("source_url must contain a hostname")
        _ = parsed.port
    except ValueError as error:
        raise ValueError("source_url contains an invalid host or port") from error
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
        raise ValueError(
            "source_url must use https; plaintext http is accepted only for a "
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


def _require_dedicated_cache_dir(value: str | Path) -> Path:
    """Require one dedicated cache directory that is safe to remove whole.

    ``clear_web_cache`` removes the named directory outright, and a forced
    refresh renames the whole existing directory aside and then removes it, so
    every file the named directory holds is destroyed either way. A directory
    nobody set aside for the web build -- the filesystem root, the working
    directory, the home directory, or the directory holding every home -- is
    refused here, where the argument is first resolved and before any path is
    inspected, staged, renamed, or removed.

    A leading ``~`` and every symbolic link are resolved before the
    comparison, both on the whole path and on the parent alone, so neither an
    alias to a protected directory nor a symbolic link standing in for one is
    accepted as a cache directory.
    """
    if not isinstance(value, str | os.PathLike):
        raise TypeError("cache_dir must be a native string or os.PathLike path.")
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
        raise ValueError(
            f"cache_dir must name a dedicated web cache directory, not {resolved}. "
            "Clearing or refreshing the cache removes the whole directory, so the "
            "filesystem root, the current working directory, the home directory, "
            "and the directory holding it are refused. Pass a child directory of "
            "your own, such as './cellucid-web-cache'."
        )
    return expanded


def _require_cache_dir(value: str | Path | None) -> Path:
    # The default location is validated on the same terms as a caller's path:
    # every route to the destructive sinks passes through here, so this is the
    # one place the invariant has to hold.
    selected = _web_cache_dir() if value is None else value
    # The lexical absolute path is preserved deliberately: a cache reached
    # through a symlinked parent is removed and republished at the name the
    # caller gave, not at the name the link resolves to.
    cache_dir = Path(os.path.abspath(_require_dedicated_cache_dir(selected)))
    _require_web_cache_directory_or_missing(cache_dir)
    return cache_dir


def _require_content_type(value: Any, *, label: str) -> str:
    if not isinstance(value, str) or not _MIME_RE.fullmatch(value):
        raise ValueError(f"{label} must be an exact normalized MIME type")
    return value


# The names one kind of file goes by on hosts: JavaScript is ``text/javascript``
# (RFC 9239), and its historic names are still what many hosts send
# (GitHub Pages and nginx ``application/javascript``; Node's and Python's own
# servers ``text/javascript``).
_MEDIA_TYPE_ALIASES = {
    "application/javascript": "text/javascript",
    "application/x-javascript": "text/javascript",
    "application/ecmascript": "text/javascript",
    "text/ecmascript": "text/javascript",
}


def _media_type(content_type: str) -> str:
    """Return the bare media type, discarding parameters such as ``charset``.

    Names of one kind of file are one media type (``_MEDIA_TYPE_ALIASES``):
    the check only tells a file of another kind (an HTML error page) apart.
    """
    bare = content_type.split(";", 1)[0].strip().lower()
    return _MEDIA_TYPE_ALIASES.get(bare, bare)


def _require_asset_path(value: Any) -> str:
    if not isinstance(value, str) or not value:
        raise ValueError("Web asset path must be a non-empty string")
    if value.startswith("/") or "\\" in value or "?" in value or "#" in value:
        raise ValueError(f"Web asset path is not root-relative POSIX: {value!r}")
    if any(character.isspace() for character in value):
        raise ValueError(f"Web asset path contains whitespace: {value!r}")
    if any(ord(character) < 32 or ord(character) == 127 for character in value):
        raise ValueError(f"Web asset path contains a control character: {value!r}")
    if any(character in '<>:"|*' for character in value):
        raise ValueError(f"Web asset path is not portable across platforms: {value!r}")
    parts = value.split("/")
    if any(part in {"", ".", ".."} for part in parts):
        raise ValueError(f"Web asset path contains an empty or dot segment: {value!r}")
    for part in parts:
        if part.endswith(".") or part.split(".", 1)[0].upper() in _WINDOWS_RESERVED_NAMES:
            raise ValueError(
                f"Web asset path is not portable across platforms: {value!r}"
            )
    if value == WEB_ASSET_INVENTORY_FILENAME:
        raise ValueError("The web asset inventory cannot declare itself as an asset")
    return value


def _require_pages_without_isolation_headers(
    value: Any,
    assets: list[WebAsset],
) -> tuple[str, ...]:
    """The inventory's pages served without the isolation headers, checked.

    Only a page of the build may be listed: an HTML document the inventory
    declares, as the build's generator lists them. Every other file is served
    under the headers, and a worker's script must be: a listed script would
    stop every worker a page under the embedder policy starts from it.
    """
    if not isinstance(value, list):
        raise ValueError(
            "Web asset inventory pages_without_isolation_headers must be an array"
        )
    declared = {asset.path: asset for asset in assets}
    pages: list[str] = []
    for entry in value:
        page = _require_asset_path(entry)
        asset = declared.get(page)
        if (
            asset is None
            or not page.endswith(".html")
            or _media_type(asset.content_type) != "text/html"
        ):
            raise ValueError(
                "Web asset inventory pages_without_isolation_headers entry "
                f"{page!r} is not an HTML page of the inventory"
            )
        pages.append(page)
    if pages != sorted(pages):
        raise ValueError(
            "Web asset inventory pages_without_isolation_headers must be sorted"
        )
    if len(pages) != len(set(pages)):
        raise ValueError(
            "Web asset inventory pages_without_isolation_headers must be unique"
        )
    return tuple(pages)


def parse_web_asset_inventory(payload: bytes) -> WebAssetInventory:
    """Parse the one accepted web asset inventory schema."""
    if not isinstance(payload, bytes):
        raise TypeError("Web asset inventory payload must be bytes")
    try:
        raw = json.loads(payload.decode("utf-8"))
    except UnicodeDecodeError as error:
        raise ValueError("Web asset inventory must be valid UTF-8") from error
    except json.JSONDecodeError as error:
        raise ValueError("Web asset inventory must be valid JSON") from error

    if not isinstance(raw, dict) or set(raw) != {
        "version",
        "build_id",
        "pages_without_isolation_headers",
        "assets",
    }:
        raise ValueError(
            "Web asset inventory must contain exactly version, build_id, "
            "pages_without_isolation_headers, and assets"
        )
    if type(raw["version"]) is not int or raw["version"] != 1:
        raise ValueError("Web asset inventory version must be integer 1")
    build_id = raw["build_id"]
    if (
        not isinstance(build_id, str)
        or not build_id
        or build_id != build_id.strip()
        or len(build_id) > 200
    ):
        raise ValueError("Web asset inventory build_id must be a non-empty exact string")
    raw_assets = raw["assets"]
    if not isinstance(raw_assets, list) or not raw_assets:
        raise ValueError("Web asset inventory assets must be a non-empty array")

    assets: list[WebAsset] = []
    for index, raw_asset in enumerate(raw_assets):
        if not isinstance(raw_asset, dict) or set(raw_asset) != {
            "path",
            "sha256",
            "bytes",
            "content_type",
        }:
            raise ValueError(
                f"Web asset inventory entry {index} must contain exactly "
                "path, sha256, bytes, and content_type"
            )
        path = _require_asset_path(raw_asset["path"])
        sha256 = raw_asset["sha256"]
        if not isinstance(sha256, str) or not _SHA256_RE.fullmatch(sha256):
            raise ValueError(f"Web asset {path!r} has an invalid sha256")
        byte_count = raw_asset["bytes"]
        if type(byte_count) is not int or byte_count < 0:
            raise ValueError(f"Web asset {path!r} has an invalid byte length")
        content_type = _require_content_type(
            raw_asset["content_type"],
            label=f"Web asset {path!r} content_type",
        )
        assets.append(
            WebAsset(
                path=path,
                sha256=sha256,
                bytes=byte_count,
                content_type=content_type,
            )
        )

    paths = [asset.path for asset in assets]
    if paths != sorted(paths):
        raise ValueError("Web asset inventory paths must be sorted")
    if len(paths) != len(set(paths)):
        raise ValueError("Web asset inventory paths must be unique")
    if "index.html" not in set(paths):
        raise ValueError("Web asset inventory must contain index.html")

    return WebAssetInventory(
        version=1,
        build_id=build_id,
        pages_without_isolation_headers=_require_pages_without_isolation_headers(
            raw["pages_without_isolation_headers"], assets
        ),
        assets=tuple(assets),
    )


def _source_control_bytes(source_url: str) -> bytes:
    return json.dumps(
        {"version": 1, "source_url": source_url},
        separators=(",", ":"),
    ).encode("utf-8")


def _read_cache_source(cache_dir: Path) -> str:
    source_path = cache_dir / _WEB_CACHE_SOURCE_FILENAME
    try:
        raw = json.loads(source_path.read_text(encoding="utf-8"))
    except FileNotFoundError as error:
        raise ValueError(f"Web cache source control is missing: {source_path}") from error
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f"Web cache source control is invalid: {source_path}") from error
    if not isinstance(raw, dict) or set(raw) != {"version", "source_url"}:
        raise ValueError("Web cache source control has a noncanonical schema")
    if type(raw["version"]) is not int or raw["version"] != 1:
        raise ValueError("Web cache source control version must be integer 1")
    return _require_source_url(raw["source_url"])


def _verify_asset_bytes(asset: WebAsset, data: bytes) -> None:
    if len(data) != asset.bytes:
        raise ValueError(
            f"Web asset {asset.path!r} byte length is {len(data)}, expected {asset.bytes}"
        )
    digest = hashlib.sha256(data).hexdigest()
    if digest != asset.sha256:
        raise ValueError(
            f"Web asset {asset.path!r} sha256 is {digest}, expected {asset.sha256}"
        )


def _load_cached_inventory(
    cache_dir: Path,
    *,
    expected_source_url: str | None = None,
) -> WebAssetInventory:
    if not cache_dir.is_dir():
        raise ValueError(f"Web cache directory does not exist: {cache_dir}")
    source_url = _read_cache_source(cache_dir)
    if expected_source_url is not None:
        expected = _require_source_url(expected_source_url)
        if source_url != expected:
            raise ValueError(
                f"Web cache source is {source_url!r}, expected {expected!r}"
            )
    inventory_path = cache_dir / WEB_ASSET_INVENTORY_FILENAME
    try:
        inventory = parse_web_asset_inventory(inventory_path.read_bytes())
    except FileNotFoundError as error:
        raise ValueError(f"Web asset inventory is missing: {inventory_path}") from error
    index_path = cache_dir / "index.html"
    try:
        index_build_id = _extract_web_build_id(index_path.read_bytes())
    except FileNotFoundError as error:
        raise ValueError(f"Web cache index is missing: {index_path}") from error
    if index_build_id != inventory.build_id:
        raise ValueError(
            f"Web cache index build id is {index_build_id!r}, "
            f"inventory declares {inventory.build_id!r}"
        )
    return inventory


def verify_web_ui_cache(
    cache_dir: str | Path,
    *,
    expected_source_url: str | None = None,
) -> WebAssetInventory:
    """Verify every control file and every declared object in a cache generation."""
    resolved = _require_cache_dir(cache_dir)
    with _CACHE_LOCK:
        inventory = _load_cached_inventory(
            resolved,
            expected_source_url=expected_source_url,
        )
        for path in resolved.rglob("*"):
            if path.is_symlink():
                raise ValueError(f"Web cache contains a symbolic link: {path}")
        expected_files = {
            WEB_ASSET_INVENTORY_FILENAME,
            _WEB_CACHE_SOURCE_FILENAME,
            *(asset.path for asset in inventory.assets),
        }
        actual_files = {
            path.relative_to(resolved).as_posix()
            for path in resolved.rglob("*")
            if path.is_file()
        }
        if actual_files != expected_files:
            missing = sorted(expected_files - actual_files)
            unexpected = sorted(actual_files - expected_files)
            raise ValueError(
                f"Web cache file set differs from its inventory; "
                f"missing={missing}, unexpected={unexpected}"
            )
        for asset in inventory.assets:
            _verify_asset_bytes(asset, (resolved / asset.path).read_bytes())
        return inventory


def _file_version(path: Path) -> str | None:
    """One file's version (:func:`cellucid._file_versions.path_version`), None when absent."""
    try:
        return path_version(path)[1]
    except FileNotFoundError:
        return None


@dataclass(frozen=True)
class _CachedBuild:
    """What a cache directory's inventory declares, as last read: the versions
    of the files it was checked from, its assets by path, and its pages served
    without the isolation headers."""

    versions: tuple[Any, ...]
    assets: dict[str, WebAsset]
    pages_without_isolation_headers: frozenset[str]


#: The inventory each cache directory was last read with, and every asset
#: whose bytes were verified, keyed by the file version they were verified at.
_INVENTORY_MEMO: dict[Path, _CachedBuild] = {}
_VERIFIED_ASSETS: dict[tuple[Path, str], tuple[str, str]] = {}


def _cached_build(resolved: Path) -> _CachedBuild:
    """The inventory of the cache at ``resolved``, read and checked once per
    version of the files it is checked from."""
    versions = tuple(
        _file_version(resolved / name)
        for name in (WEB_ASSET_INVENTORY_FILENAME, "index.html", _WEB_CACHE_SOURCE_FILENAME)
    )
    with _CACHE_LOCK:
        build = _INVENTORY_MEMO.get(resolved)
        if build is None or build.versions != versions:
            inventory = _load_cached_inventory(resolved)
            build = _CachedBuild(
                versions=versions,
                assets={asset.path: asset for asset in inventory.assets},
                pages_without_isolation_headers=frozenset(
                    inventory.pages_without_isolation_headers
                ),
            )
            _INVENTORY_MEMO[resolved] = build
    return build


def cached_pages_without_isolation_headers(cache_dir: str | Path) -> frozenset[str]:
    """The pages the cached build is served without the isolation headers, by
    asset path, as its inventory lists them (``pages_without_isolation_headers``).

    Read with the inventory, once per version of its files, as
    :func:`read_cached_web_asset` reads it: a server answers from the build
    its cache holds now.
    """
    return _cached_build(_require_cache_dir(cache_dir)).pages_without_isolation_headers


def read_cached_web_asset(
    cache_dir: str | Path,
    asset_path: str,
) -> tuple[bytes, str] | None:
    """Read and verify one inventory-declared object without network access.

    The inventory is read and checked once per version of its files, and an
    asset's bytes are hashed once per version of the asset's file; a page
    loading hundreds of modules then costs one read each. (Re-reading the
    inventory and hashing every asset on every request, under one lock, would
    put seconds before a viewer's first frame; measured:
    26_decisions_served_store_and_widgets.md.) A changed or replaced file has
    another version, and is checked again.
    """
    resolved = _require_cache_dir(cache_dir)
    normalized_path = _require_asset_path(asset_path)
    asset = _cached_build(resolved).assets.get(normalized_path)
    if asset is None:
        return None
    with (resolved / normalized_path).open("rb") as file:
        version = file_version(file.fileno())[1]
        data = file.read()
    key = (resolved, normalized_path)
    if _VERIFIED_ASSETS.get(key) != (version, asset.sha256):
        _verify_asset_bytes(asset, data)
        with _CACHE_LOCK:
            _VERIFIED_ASSETS[key] = (version, asset.sha256)
    return data, asset.content_type


def _fetch_web_response(
    *,
    source_url: str,
    asset_path: str,
    timeout: float,
) -> FetchedWebResponse:
    import urllib.request

    source = _require_source_url(source_url)
    path = (
        WEB_ASSET_INVENTORY_FILENAME
        if asset_path == WEB_ASSET_INVENTORY_FILENAME
        else _require_asset_path(asset_path)
    )
    if not isinstance(timeout, int | float) or isinstance(timeout, bool) or timeout <= 0:
        raise ValueError("timeout must be a positive number")
    remote_url = f"{source}/{quote(path, safe='/-._~')}"
    request = urllib.request.Request(
        remote_url,
        headers={"User-Agent": "cellucid-python/web-cache"},
    )
    with urllib.request.urlopen(request, timeout=float(timeout)) as response:
        status = response.status
        if type(status) is not int or status != 200:
            raise RuntimeError(f"Expected HTTP 200 for {remote_url}, received {status!r}")
        content_type = _require_content_type(
            response.headers.get("Content-Type"),
            label=f"HTTP Content-Type for {remote_url}",
        )
        raw_content_length = response.headers.get("Content-Length")
        if not isinstance(raw_content_length, str) or not raw_content_length.isdecimal():
            raise ValueError(f"HTTP Content-Length is missing or invalid for {remote_url}")
        content_length = int(raw_content_length)
        data = response.read()
    if len(data) != content_length:
        raise ValueError(
            f"HTTP body length for {remote_url} is {len(data)}, expected {content_length}"
        )
    return FetchedWebResponse(
        data=data,
        content_type=content_type,
        content_length=content_length,
    )


def _require_fetched_response(
    response: FetchedWebResponse,
    *,
    label: str,
) -> FetchedWebResponse:
    if type(response) is not FetchedWebResponse:
        raise TypeError(f"{label} must be returned as FetchedWebResponse")
    if not isinstance(response.data, bytes):
        raise TypeError(f"{label} body must be bytes")
    _require_content_type(response.content_type, label=f"{label} Content-Type")
    if type(response.content_length) is not int or response.content_length < 0:
        raise ValueError(f"{label} Content-Length must be a non-negative integer")
    if len(response.data) != response.content_length:
        raise ValueError(
            f"{label} body length is {len(response.data)}, "
            f"Content-Length is {response.content_length}"
        )
    return response


def _verify_fetched_asset(asset: WebAsset, response: FetchedWebResponse) -> None:
    _require_fetched_response(response, label=f"Web asset {asset.path!r}")
    if response.content_length != asset.bytes:
        raise ValueError(
            f"Web asset {asset.path!r} response byte length is "
            f"{response.content_length}, expected {asset.bytes}"
        )
    # The inventory's content_type is the header this package serves the asset
    # with; it is not a prediction of how the source host formats its own
    # header. Only the media type is compared, because a host is free to add or
    # omit parameters such as charset -- GitHub Pages serves .xml without one.
    # Integrity does not rest on this check: every byte is SHA-256 verified
    # below, so a mismatched media type only signals a source serving something
    # of a different kind, such as an HTML error page.
    if _media_type(response.content_type) != _media_type(asset.content_type):
        raise ValueError(
            f"Web asset {asset.path!r} response media type is "
            f"{_media_type(response.content_type)!r}, expected "
            f"{_media_type(asset.content_type)!r}"
        )
    _verify_asset_bytes(asset, response.data)


#: Downloads in flight at once while a generation is established: the six
#: connections per host a browser opens to a site, so the source sees no more
#: than a browser loading the app asks of it. One file at a time, a build of
#: over a thousand files takes minutes
#: (measured: 26_decisions_served_store_and_widgets.md).
_CONCURRENT_DOWNLOADS = 6


def _active_copy(cache_dir: Path, source_url: str, asset: WebAsset) -> bytes | None:
    """The bytes the active generation from ``source_url`` holds for ``asset``
    when they are exactly the ones the new inventory declares (length and
    SHA-256), else None: an unchanged file is not downloaded again."""
    try:
        if _read_cache_source(cache_dir) != source_url:
            return None
        data = (cache_dir / asset.path).read_bytes()
        _verify_asset_bytes(asset, data)
    except (OSError, ValueError):
        return None
    return data


def _establish_staged_generation(
    *,
    cache_dir: Path,
    source_url: str,
    inventory: WebAssetInventory,
    inventory_payload: bytes,
    timeout: float,
    show_progress: bool,
) -> tuple[Path, int, int]:
    """Stage one complete generation beside ``cache_dir``: each file the active
    generation already holds with the declared bytes is copied from it, every
    other one downloaded (several at once) and verified. Returns the stage, the
    bytes downloaded and the number of files downloaded."""
    from concurrent.futures import ThreadPoolExecutor, as_completed

    cache_dir.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(
        tempfile.mkdtemp(
            prefix=f".{cache_dir.name}.staging-",
            dir=cache_dir.parent,
        )
    )
    progress = None

    def place(asset: WebAsset, data: bytes) -> None:
        target = stage / asset.path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        if progress is not None:
            progress.update(1)

    try:
        if show_progress:
            from tqdm.auto import tqdm

            progress = tqdm(
                total=len(inventory.assets),
                desc="Cellucid web UI cache",
                unit="file",
            )
        missing: list[WebAsset] = []
        for asset in inventory.assets:
            kept = _active_copy(cache_dir, source_url, asset)
            if kept is None:
                missing.append(asset)
            else:
                place(asset, kept)
        downloaded_bytes = 0
        pool = ThreadPoolExecutor(max_workers=_CONCURRENT_DOWNLOADS)
        try:
            pending = {
                pool.submit(
                    _fetch_web_response,
                    source_url=source_url,
                    asset_path=asset.path,
                    timeout=timeout,
                ): asset
                for asset in missing
            }
            for future in as_completed(pending):
                asset = pending[future]
                response = future.result()
                _verify_fetched_asset(asset, response)
                place(asset, response.data)
                downloaded_bytes += len(response.data)
        finally:
            # A failure stops the downloads not yet started.
            pool.shutdown(wait=True, cancel_futures=True)
        (stage / WEB_ASSET_INVENTORY_FILENAME).write_bytes(inventory_payload)
        (stage / _WEB_CACHE_SOURCE_FILENAME).write_bytes(
            _source_control_bytes(source_url)
        )
        verify_web_ui_cache(stage, expected_source_url=source_url)
        return stage, downloaded_bytes, len(missing)
    except BaseException as error:
        try:
            _remove_web_cache_dir(stage)
        except BaseException as cleanup_error:
            raise cleanup_error from error
        raise
    finally:
        if progress is not None:
            progress.close()


def _activate_staged_generation(stage: Path, cache_dir: Path) -> None:
    backup = cache_dir.parent / f".{cache_dir.name}.previous-{uuid.uuid4().hex}"
    if not _require_web_cache_directory_or_missing(stage):
        raise FileNotFoundError(f"Staged web cache directory does not exist: {stage}")
    if _require_web_cache_directory_or_missing(backup):
        raise FileExistsError(f"Web cache backup path already exists: {backup}")
    had_active = _require_web_cache_directory_or_missing(cache_dir)
    if had_active:
        cache_dir.rename(backup)
    try:
        if _require_web_cache_directory_or_missing(cache_dir):
            raise FileExistsError(f"Web cache activation path already exists: {cache_dir}")
        if not _require_web_cache_directory_or_missing(stage):
            raise FileNotFoundError(f"Staged web cache directory does not exist: {stage}")
        stage.rename(cache_dir)
    except BaseException as activation_error:
        if had_active:
            try:
                if _require_web_cache_directory_or_missing(cache_dir):
                    raise FileExistsError(
                        f"Cannot restore the prior web cache over an existing path: {cache_dir}"
                    )
                if not _require_web_cache_directory_or_missing(backup):
                    raise FileNotFoundError(
                        f"Prior web cache directory is unavailable for restoration: {backup}"
                    )
                backup.rename(cache_dir)
            except BaseException as restoration_error:
                raise restoration_error from activation_error
        raise
    if had_active:
        _remove_web_cache_dir(backup)


def _serve_cached_offline(cache_dir: Path, source: str, unreachable: BaseException) -> WebCachePrefetchSummary:
    """The verified cached build, served while ``source`` cannot be reached."""
    reason = str(unreachable) or type(unreachable).__name__
    with _CACHE_LOCK:
        try:
            held = verify_web_ui_cache(cache_dir, expected_source_url=source)
        except (OSError, ValueError) as problem:
            cache = (
                WEB_APP_CACHE_UNVERIFIED.format(cache_dir=cache_dir, problem=problem)
                if cache_dir.is_dir()
                else WEB_APP_NOT_CACHED.format(cache_dir=cache_dir)
            )
            raise RuntimeError(WEB_APP_UNAVAILABLE.format(source=source, reason=reason, cache=cache)) from unreachable
    return WebCachePrefetchSummary(
        cache_dir=cache_dir,
        source_url=source,
        build_id=held.build_id,
        downloaded_files=0,
        downloaded_bytes=0,
        skipped_files=len(held.assets),
        unreachable=reason,
    )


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
    """Delete the selected cache generation and propagate any cleanup failure.

    ``cache_dir`` must name a directory dedicated to the web build, because the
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
    resolved = _require_cache_dir(cache_dir)
    with _CACHE_LOCK:
        _require_web_cache_directory_or_missing(resolved)
        _remove_web_cache_dir(resolved)
    return resolved


def ensure_web_ui_cached(
    *,
    cache_dir: str | Path | None = None,
    source_url: str = CELLUCID_WEB_URL,
    force: bool = True,
    show_progress: bool = True,
    timeout: float = 15.0,
) -> WebCachePrefetchSummary:
    """Establish the source build, or verify only when ``force=False``.

    ``force=True`` reads the source's inventory. When the source cannot be read,
    a cache whose every file verifies is served as it is (``unreachable`` says
    why; ``WEB_APP_OFFLINE_NOTICE`` is what a server prints), and with none the
    ``RuntimeError`` says what is missing and how to get it
    (``WEB_APP_UNAVAILABLE``). When the cache holds that very
    inventory and every file verifies, the cache is the build and nothing is
    downloaded; otherwise a new generation is staged -- each file the cache
    holds with the declared bytes copied from it, every other one downloaded
    (six at once) and verified -- and swapped in whole.

    ``cache_dir`` must name a directory dedicated to the web build, because
    ``force=True`` renames the whole existing directory aside and then removes
    it. The same directories ``clear_web_cache`` refuses are refused here,
    before any asset is fetched.
    """
    if type(force) is not bool:
        raise TypeError("force must be a boolean")
    if type(show_progress) is not bool:
        raise TypeError("show_progress must be a boolean")
    source = _require_source_url(source_url)
    resolved = _require_cache_dir(cache_dir)
    if not isinstance(timeout, int | float) or isinstance(timeout, bool) or timeout <= 0:
        raise ValueError("timeout must be a positive number")

    if not force:
        with _CACHE_LOCK:
            cached_inventory = verify_web_ui_cache(
                resolved,
                expected_source_url=source,
            )
            return WebCachePrefetchSummary(
                cache_dir=resolved,
                source_url=source,
                build_id=cached_inventory.build_id,
                downloaded_files=0,
                downloaded_bytes=0,
                skipped_files=len(cached_inventory.assets),
            )

    try:
        inventory_response = _require_fetched_response(
            _fetch_web_response(
                source_url=source,
                asset_path=WEB_ASSET_INVENTORY_FILENAME,
                timeout=timeout,
            ),
            label="Web asset inventory",
        )
    except (OSError, RuntimeError, ValueError) as unreachable:
        # The source cannot be read (offline, blocked, down): a cache whose
        # every file matches its inventory's SHA-256 is that build exactly,
        # so it is served; else the error says what is missing and how to get it.
        return _serve_cached_offline(resolved, source, unreachable)
    if inventory_response.content_type != "application/json; charset=utf-8":
        raise ValueError(
            "Web asset inventory response Content-Type must be "
            "'application/json; charset=utf-8'"
        )
    inventory = parse_web_asset_inventory(inventory_response.data)

    with _CACHE_LOCK:
        if _require_web_cache_directory_or_missing(resolved):
            # The source still publishes the generation this cache holds: the
            # cache is that exact generation once every file verifies.
            try:
                same = (resolved / WEB_ASSET_INVENTORY_FILENAME).read_bytes() == inventory_response.data
                held: WebAssetInventory | None = (
                    verify_web_ui_cache(resolved, expected_source_url=source) if same else None
                )
            except (OSError, ValueError):
                held = None
            if held is not None:
                return WebCachePrefetchSummary(
                    cache_dir=resolved,
                    source_url=source,
                    build_id=held.build_id,
                    downloaded_files=0,
                    downloaded_bytes=0,
                    skipped_files=len(held.assets),
                )
        stage, downloaded_bytes, downloaded_files = _establish_staged_generation(
            cache_dir=resolved,
            source_url=source,
            inventory=inventory,
            inventory_payload=inventory_response.data,
            timeout=timeout,
            show_progress=show_progress,
        )
        try:
            _require_web_cache_directory_or_missing(resolved)
            _activate_staged_generation(stage, resolved)
        except BaseException:
            if stage.exists() or stage.is_symlink():
                _remove_web_cache_dir(stage)
            raise

    return WebCachePrefetchSummary(
        cache_dir=resolved,
        source_url=source,
        build_id=inventory.build_id,
        downloaded_files=downloaded_files,
        downloaded_bytes=downloaded_bytes,
        skipped_files=len(inventory.assets) - downloaded_files,
    )
