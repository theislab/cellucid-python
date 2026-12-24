from __future__ import annotations

import stat
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import pytest
from _refusals import refused

from cellucid import WebCacheError


def _make_directory_symlink(link: Path, target: Path) -> None:
    try:
        link.symlink_to(target, target_is_directory=True)
    except (NotImplementedError, OSError) as error:
        pytest.skip(f"Directory symlinks are unavailable on this platform: {error}")


def _snapshot(directory: Path) -> dict[str, bytes]:
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in directory.rglob("*")
        if path.is_file()
    }


@pytest.mark.parametrize("operation", ["clear", "force_refresh"])
@pytest.mark.parametrize("selection_mode", ["explicit", "default"])
@pytest.mark.parametrize(
    ("target_kind", "exception_type", "code"),
    [
        ("directory_symlink", WebCacheError, "web-cache-link"),
        ("broken_symlink", WebCacheError, "web-cache-link"),
        ("file", NotADirectoryError, None),
    ],
)
def test_web_cache_mutations_reject_unsafe_selected_path_before_any_action(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    operation: str,
    selection_mode: str,
    target_kind: str,
    exception_type: type[Exception],
    code: str | None,
) -> None:
    from cellucid import web_cache

    selected = tmp_path / "selected-cache"
    target: Path | None = None
    expected_target_files: dict[str, bytes] | None = None
    expected_file_bytes: bytes | None = None

    if target_kind == "directory_symlink":
        target = tmp_path / "valuable-data"
        (target / "nested").mkdir(parents=True)
        (target / "keep.bin").write_bytes(b"\x00valuable\xff")
        (target / "nested" / "exact.txt").write_bytes(b"must survive exactly")
        expected_target_files = _snapshot(target)
        _make_directory_symlink(selected, target)
    elif target_kind == "broken_symlink":
        target = tmp_path / "missing-target"
        _make_directory_symlink(selected, target)
        assert not target.exists()
    elif target_kind == "file":
        expected_file_bytes = b"\x00this is not a cache directory\xff"
        selected.write_bytes(expected_file_bytes)
    else:
        raise AssertionError(f"Unhandled target kind: {target_kind}")

    if selection_mode == "default":
        monkeypatch.setattr(web_cache, "_web_cache_dir", lambda: selected)
        cache_arguments: dict[str, Path] = {}
    else:
        cache_arguments = {"cache_dir": selected}

    asked = mock.Mock(side_effect=AssertionError("network must not be called"))
    monkeypatch.setattr(web_cache, "_Source", asked)

    with pytest.raises(exception_type) as error:
        if operation == "clear":
            web_cache.clear_web_cache(**cache_arguments)
        else:
            web_cache.ensure_web_ui_cached(
                **cache_arguments,
                source_url="https://viewer.example",
                force=True,
                show_progress=False,
            )

    assert getattr(error.value, "code", None) == code
    assert str(selected) in str(error.value)
    asked.assert_not_called()

    if target_kind == "directory_symlink":
        assert selected.is_symlink()
        assert target is not None
        assert expected_target_files is not None
        assert _snapshot(target) == expected_target_files
    elif target_kind == "broken_symlink":
        assert selected.is_symlink()
        assert target is not None
        assert not target.exists()
    else:
        assert selected.is_file()
        assert expected_file_bytes is not None
        assert selected.read_bytes() == expected_file_bytes


def test_windows_reparse_point_is_rejected_as_filesystem_indirection(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    from cellucid._server_base import _require_web_cache_directory_or_missing

    selected = tmp_path / "selected-cache"
    metadata = SimpleNamespace(
        st_mode=stat.S_IFDIR,
        st_file_attributes=stat.FILE_ATTRIBUTE_REPARSE_POINT,
    )
    monkeypatch.setattr(Path, "lstat", lambda _path: metadata)

    with refused("web-cache-link"):
        _require_web_cache_directory_or_missing(selected)


def test_clear_web_cache_preserves_lexical_path_through_symlinked_parent(
    tmp_path: Path,
) -> None:
    from cellucid.web_cache import clear_web_cache

    real_parent = tmp_path / "real-parent"
    real_parent.mkdir()
    parent_alias = tmp_path / "parent-alias"
    _make_directory_symlink(parent_alias, real_parent)
    selected = parent_alias / "selected-cache"
    selected.mkdir()
    (selected / "cache.bin").write_bytes(b"selected cache bytes")

    cleared = clear_web_cache(cache_dir=selected)

    assert cleared == selected
    assert parent_alias.is_symlink()
    assert not (real_parent / "selected-cache").exists()
