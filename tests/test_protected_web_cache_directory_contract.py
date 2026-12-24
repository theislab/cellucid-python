"""Contract for the directories the web cache refuses to claim as ``cache_dir``.

``clear_web_cache`` removes the selected directory outright, with every file it
holds. A directory nobody set aside for the web app -- the filesystem root, the
current working directory, the home directory, or the directory holding every
home -- must therefore be refused before any path is looked at, fetched,
written or removed, whether it is named directly, through ``~``, or through a
symbolic link anywhere in the path; and no app is ever kept where clearing it
would take a person's own files.

The guard sits in ``_require_dedicated_cache_dir``, which
``_require_cache_dir`` -- the one function every entry point that takes a
``cache_dir`` passes through -- calls first. The refused set comes from
``_contracts._protected_directories``, where it is defined once.
"""

from __future__ import annotations

import os
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from pathlib import Path

import pytest
from _refusals import refused
from _web_site import WebSite, web_site

from cellucid import web_cache

USER_FILE_NAME = "USER_FILE.txt"
USER_FILE_TEXT = "work the user never set aside for a web cache\n"
BUILD_ID = "protected-cache-build"


@contextmanager
def _working_directory(directory: Path) -> Iterator[None]:
    previous = Path.cwd()
    os.chdir(directory)
    try:
        yield
    finally:
        os.chdir(previous)


def _populate(directory: Path) -> None:
    """Fill a directory with the user work a cache replacement destroys."""
    directory.mkdir(parents=True, exist_ok=True)
    (directory / USER_FILE_NAME).write_text(USER_FILE_TEXT, encoding="utf-8")
    nested = directory / "my_notes"
    nested.mkdir(exist_ok=True)
    (nested / "note.md").write_text("notes\n", encoding="utf-8")


def _tree(directory: Path) -> set[str]:
    return {path.relative_to(directory).as_posix() for path in directory.rglob("*")}


def _fake_home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Point ``~`` at a scratch directory so no real home is ever named."""
    home = tmp_path / "homes" / "someone"
    home.mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    monkeypatch.delenv("HOMEDRIVE", raising=False)
    monkeypatch.delenv("HOMEPATH", raising=False)
    return home


def _make_directory_symlink(link: Path, target: Path) -> None:
    try:
        link.symlink_to(target, target_is_directory=True)
    except (NotImplementedError, OSError) as error:
        pytest.skip(f"Directory symlinks are unavailable on this platform: {error}")


@pytest.fixture
def site(tmp_path_factory: pytest.TempPathFactory) -> Iterator[WebSite]:
    """The address of a web app; ``asked`` says what was asked of it."""
    with web_site(tmp_path_factory.mktemp("site")) as published:
        published.publish({"index.html": f"<title>{BUILD_ID}</title>"}, build_id=BUILD_ID, offline=[])
        yield published


def _clear(cache_dir: object, site: WebSite) -> object:
    return web_cache.clear_web_cache(cache_dir=cache_dir)  # type: ignore[arg-type]


def _start(cache_dir: object, site: WebSite) -> web_cache.WebBuild:
    return web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url=site.url, show_progress=False)  # type: ignore[arg-type]


Sink = Callable[[object, WebSite], object]

either_way = pytest.mark.parametrize(
    "sink",
    [_clear, _start],
    ids=["clear_web_cache", "ensure_web_ui_cached"],
)


# ---------------------------------------------------------------------------
# Refused targets
# ---------------------------------------------------------------------------


@either_way
def test_the_working_directory_named_by_absolute_path_is_refused(
    tmp_path: Path,
    sink: Sink,
    site: WebSite,
) -> None:
    """The reported data loss: ``cache_dir=os.getcwd()`` erased the user's files."""
    workdir = tmp_path / "workdir"
    _populate(workdir)
    before = _tree(workdir)

    with _working_directory(workdir), refused("argument-cache-dir"):
        sink(os.getcwd(), site)

    assert _tree(workdir) == before
    assert (workdir / USER_FILE_NAME).read_text(encoding="utf-8") == USER_FILE_TEXT
    assert site.asked == []


@either_way
def test_the_home_directory_named_by_tilde_is_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    sink: Sink,
    site: WebSite,
) -> None:
    """``~`` has a non-empty leaf, so a guard of the root alone lets it through."""
    home = _fake_home(tmp_path, monkeypatch)
    _populate(home)
    before = _tree(home)
    workdir = tmp_path / "workdir"
    workdir.mkdir()

    with _working_directory(workdir), refused("argument-cache-dir"):
        sink("~", site)

    assert _tree(home) == before
    assert (home / USER_FILE_NAME).read_text(encoding="utf-8") == USER_FILE_TEXT
    assert site.asked == []


@either_way
def test_the_home_directory_named_by_absolute_path_is_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    sink: Sink,
    site: WebSite,
) -> None:
    home = _fake_home(tmp_path, monkeypatch)
    _populate(home)
    before = _tree(home)
    workdir = tmp_path / "workdir"
    workdir.mkdir()

    with _working_directory(workdir), refused("argument-cache-dir"):
        sink(home, site)

    assert _tree(home) == before
    assert site.asked == []


@either_way
def test_the_directory_that_holds_every_home_is_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    sink: Sink,
    site: WebSite,
) -> None:
    """Replacing ``/Users`` or ``/home`` would remove every user's home."""
    home = _fake_home(tmp_path, monkeypatch)
    home_parent = home.parent
    _populate(home_parent / "another_user")
    before = _tree(home_parent)
    workdir = tmp_path / "workdir"
    workdir.mkdir()

    with _working_directory(workdir), refused("argument-cache-dir"):
        sink(home_parent, site)

    assert _tree(home_parent) == before
    assert site.asked == []


@either_way
def test_the_filesystem_root_is_refused(
    tmp_path: Path,
    sink: Sink,
    site: WebSite,
) -> None:
    workdir = tmp_path / "workdir"
    workdir.mkdir()

    with _working_directory(workdir), refused("argument-cache-dir"):
        sink(Path(Path.cwd().anchor), site)

    assert site.asked == []


@either_way
@pytest.mark.parametrize("relative", [".", "./", "..", "../"])
def test_relative_names_for_a_protected_directory_are_refused(
    tmp_path: Path,
    relative: str,
    sink: Sink,
    site: WebSite,
) -> None:
    """``.`` is the working directory and ``..`` is the directory holding it."""
    parent = tmp_path / "parent"
    workdir = parent / "workdir"
    _populate(workdir)
    _populate(parent)
    before_parent = _tree(parent)

    with _working_directory(workdir), refused("argument-cache-dir"):
        sink(relative, site)

    assert _tree(parent) == before_parent
    assert site.asked == []


@either_way
def test_a_symbolic_link_to_the_home_directory_is_refused_as_the_home_directory(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    sink: Sink,
    site: WebSite,
) -> None:
    """A protected directory reached through an alias is the same directory.

    The leaf-symlink guard already refused this shape, but for the wrong
    reason. The refusal must name the protected directory, so a caller who
    dereferences the link themselves does not simply retry and lose the data.
    """
    home = _fake_home(tmp_path, monkeypatch)
    _populate(home)
    before = _tree(home)
    workdir = tmp_path / "workdir"
    workdir.mkdir()
    link = workdir / "home_link"
    _make_directory_symlink(link, home)

    with _working_directory(workdir), refused("argument-cache-dir") as error:
        sink(link, site)

    assert str(home.resolve()) in str(error.value)
    assert link.is_symlink()
    assert _tree(home) == before
    assert (home / USER_FILE_NAME).read_text(encoding="utf-8") == USER_FILE_TEXT
    assert site.asked == []


@either_way
def test_a_symbolic_link_in_the_parent_chain_is_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    sink: Sink,
    site: WebSite,
) -> None:
    """The abspath-versus-resolve hole: a check of the leaf alone misses a link above it.

    ``<alias>/<user>`` has a real directory as its leaf, so the symbolic-link
    guard passes it, and a lexical absolute path never compares equal to the
    home directory it actually names.
    """
    home = _fake_home(tmp_path, monkeypatch)
    _populate(home)
    before = _tree(home)
    workdir = tmp_path / "workdir"
    workdir.mkdir()
    alias = workdir / "homes_alias"
    _make_directory_symlink(alias, home.parent)
    through_alias = alias / home.name
    assert not through_alias.is_symlink()

    with _working_directory(workdir), refused("argument-cache-dir"):
        sink(through_alias, site)

    assert _tree(home) == before
    assert (home / USER_FILE_NAME).read_text(encoding="utf-8") == USER_FILE_TEXT
    assert site.asked == []


def test_every_cache_dir_entry_point_refuses_the_same_directory(
    tmp_path: Path,
    site: WebSite,
) -> None:
    """One guard in ``_require_cache_dir`` covers every route to the sinks."""
    workdir = tmp_path / "workdir"
    _populate(workdir)
    before = _tree(workdir)

    with _working_directory(workdir):
        selected = os.getcwd()
        for call in (
            lambda: web_cache.clear_web_cache(cache_dir=selected),
            lambda: web_cache.ensure_web_ui_cached(cache_dir=selected, source_url=site.url, show_progress=False),
            lambda: web_cache.ensure_web_ui_cached(cache_dir=selected, source_url=site.url, force=False, show_progress=False),
        ):
            with refused("argument-cache-dir"):
                call()

    assert _tree(workdir) == before
    assert site.asked == []


# ---------------------------------------------------------------------------
# The refusal itself
# ---------------------------------------------------------------------------


def test_refusal_names_the_argument_the_offending_path_and_the_fix(
    tmp_path: Path,
) -> None:
    workdir = tmp_path / "workdir"
    workdir.mkdir()

    with _working_directory(workdir), refused("argument-cache-dir") as error:
        web_cache.clear_web_cache(cache_dir=os.getcwd())

    message = str(error.value)
    assert message.startswith("cache_dir must name a dedicated web cache directory, not ")
    assert str(workdir.resolve()) in message
    assert "removes the whole directory" in message
    assert "./cellucid-web-cache" in message


@either_way
def test_refusal_creates_and_removes_nothing_beside_the_refused_directory(
    tmp_path: Path,
    sink: Sink,
    site: WebSite,
) -> None:
    """Nothing is written before the guard."""
    parent = tmp_path / "parent"
    workdir = parent / "workdir"
    _populate(workdir)
    _populate(parent / "sibling")
    before_parent = _tree(parent)
    before_workdir = _tree(workdir)

    with _working_directory(workdir), refused("argument-cache-dir"):
        sink(os.getcwd(), site)

    assert _tree(parent) == before_parent
    assert _tree(workdir) == before_workdir
    assert site.asked == []


def test_a_cache_dir_that_is_not_a_path_is_reported_as_such(tmp_path: Path) -> None:
    workdir = tmp_path / "workdir"
    workdir.mkdir()

    with _working_directory(workdir), refused("argument-path"):
        web_cache.clear_web_cache(cache_dir=1)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------
# Accepted targets
# ---------------------------------------------------------------------------


def test_a_dedicated_cache_directory_still_keeps_the_app_and_is_cleared(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    site: WebSite,
) -> None:
    """The guard must not cost the ordinary cache lifecycle."""
    home = _fake_home(tmp_path, monkeypatch)
    workdir = tmp_path / "workdir"
    workdir.mkdir()

    with _working_directory(workdir):
        for selected in (
            workdir / "cellucid-web-cache",
            "./relative-cache",
            "~/tilde-cache",
        ):
            assert _start(selected, site).downloaded_files == 3
            kept = web_cache.ensure_web_ui_cached(cache_dir=selected, source_url=site.url, force=False)
            page = kept.file("index.html")
            assert page is not None and BUILD_ID.encode() in page.plain()

            cleared = web_cache.clear_web_cache(cache_dir=selected)
            assert not cleared.exists()

    assert (workdir / "relative-cache").exists() is False
    assert home.is_dir()


def test_cache_dir_none_still_resolves_to_the_default_location(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    site: WebSite,
) -> None:
    """Omitting ``cache_dir`` must still select this user's default."""
    workdir = tmp_path / "workdir"
    workdir.mkdir()

    with _working_directory(workdir):
        # The real default is only resolved, never removed, by this assertion.
        assert web_cache._require_cache_dir(None) == Path(
            os.path.abspath(web_cache._web_cache_dir())
        )

        default = tmp_path / "default-cache"
        monkeypatch.setattr(web_cache, "_web_cache_dir", lambda: default)
        assert web_cache.get_web_cache_dir() == default

        assert _start(None, site).cache_dir == default
        assert (default / "build.json").is_file()

        assert web_cache.clear_web_cache() == default
        assert not default.exists()


def test_the_default_web_cache_is_each_users_own(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Every user of a machine has their own cache, as in R (``R_user_dir``).

    One shared name in the system temporary folder made a second user of a
    shared Linux host unable to start any viewer: the first user's private
    copy could not be replaced.
    """
    from cellucid import _server_base

    home = tmp_path / "home"
    monkeypatch.setattr(Path, "home", staticmethod(lambda: home))
    monkeypatch.setattr(_server_base.sys, "platform", "linux")
    monkeypatch.delenv("XDG_CACHE_HOME", raising=False)
    assert _server_base._web_cache_dir() == home / ".cache" / "cellucid" / "web"
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "xdg"))
    assert _server_base._web_cache_dir() == tmp_path / "xdg" / "cellucid" / "web"
    monkeypatch.setenv("XDG_CACHE_HOME", "relative/cache")
    assert _server_base._web_cache_dir() == home / ".cache" / "cellucid" / "web", "a relative XDG path is ignored"
    monkeypatch.setattr(_server_base.sys, "platform", "darwin")
    assert _server_base._web_cache_dir() == home / "Library" / "Caches" / "cellucid" / "web"
    monkeypatch.setattr(_server_base.sys, "platform", "win32")
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
    assert _server_base._web_cache_dir() == tmp_path / "local" / "cellucid" / "web"
    monkeypatch.delenv("LOCALAPPDATA")
    assert _server_base._web_cache_dir() == home / "AppData" / "Local" / "cellucid" / "web"
