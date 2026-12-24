"""
A file replaced whole (:func:`replaced_whole`): what is written goes beside it
and takes its place in one step, so a write that fails or is cut (a full disk,
a killed process) leaves what was there. Or a new file, which never takes
another's place (:func:`placed`). For everybody else it stays the file it was: a
symbolic link to it still leads to it, and who may read it still may. What the
disk refuses is a :class:`WriteError`, of a store (``prepare_data/_store.py``)
as of a file.
"""

from __future__ import annotations

import errno
import itertools
import os
import stat
import sys
import threading
from collections.abc import Iterator
from contextlib import contextmanager, suppress
from pathlib import Path

from ._owners import owner_gone, owner_tag
from ._refusal import CodedOSError

__all__ = ["NO_ROOM", "WriteError", "ending_of", "keep_access", "make_folder", "may_write_in", "moved", "placed", "replaced_whole", "write_refusals"]

#: What a file system says when it has no room for a file.
NO_ROOM = frozenset({errno.ENOSPC, errno.EDQUOT, errno.EFBIG})
#: What it says when this process may not write there.
_NOT_ALLOWED = frozenset({errno.EACCES, errno.EPERM, errno.EROFS})

#: File endings of more than one part.
_LONG_ENDINGS = (".zarr.zip",)


class WriteError(CodedOSError):
    """A file or a store could not be written; what was there before still is.
    An ``OSError`` with the operating system's ``errno``. ``code`` names what
    failed, as cellucid-r's ``cellucid_write_error`` names it:

    - ``"write-cut"``: the disk, a quota on it or the temporary folder has no
      room for all of it;
    - ``"write-not-allowed"``: this process may not write the file, or in its
      folder;
    - ``"write-link-loop"``: the path is a symbolic link that leads back to
      itself;
    - ``"write-not-moved"``: it is written, and could not take its place."""


def may_write_in(folder: Path) -> bool:
    """Whether this process may make a file in ``folder``. Windows is asked by
    making one: ``os.access`` reads a folder's read-only mark there, which
    stops nobody, and not who may write in it."""
    if sys.platform != "win32":
        return os.access(folder, os.W_OK | os.X_OK)
    tried = folder / f".{owner_tag()}.{threading.get_ident()}.partial"
    try:
        tried.open("x").close()
        tried.unlink()
    except OSError as error:
        return error.errno in NO_ROOM
    return True


@contextmanager
def write_refusals(path: Path, folder: Path) -> Iterator[None]:
    """Say what the disk refuses to the block, which writes what ``path`` is
    to hold in ``folder``, as a :class:`WriteError` of ``path``."""
    try:
        yield
    except WriteError:
        raise
    except OSError as error:
        if error.errno in NO_ROOM:
            raise WriteError(
                "write-cut", error.errno, f"Could not write {path} whole: {error.strerror}. Free some space, or write it elsewhere."
            ) from error
        if error.errno in _NOT_ALLOWED and not may_write_in(folder):
            raise WriteError("write-not-allowed", error.errno, f"You may not write in {folder}, so {path} was not written.") from error
        raise


def ending_of(name: str) -> str:
    """A file name's ending, its dot included (``".csv"``, ``".zarr.zip"``);
    ``""`` when it has none."""
    return next((name[-len(each):] for each in _LONG_ENDINGS if name.lower().endswith(each) and len(name) > len(each)), Path(name).suffix)


def make_folder(folder: Path) -> None:
    """Make ``folder`` and those above it, where they are not there; refused
    when this process may not write in it."""
    with write_refusals(folder, folder.parent):
        folder.mkdir(parents=True, exist_ok=True)
    if not may_write_in(folder):
        raise WriteError("write-not-allowed", errno.EACCES, f"You may not write in {folder}.")


@contextmanager
def moved(path: Path) -> Iterator[None]:
    """The block gives what was written for ``path`` its place."""
    try:
        yield
    except OSError as error:
        raise WriteError("write-not-moved", error.errno, f"Could not move what was written to {path}: {error.strerror}.") from error


def keep_access(old: Path, new: Path) -> None:
    """Give the file ``new``, about to take the place of ``old``, its
    permissions and its group; nothing when no ``old`` is there. In a group
    this process may not give it (another person's file), the group ``new``
    has gets what everybody has: it was not the one meant."""
    try:
        was = old.stat()
    except FileNotFoundError:
        return
    mode = stat.S_IMODE(was.st_mode) & 0o777
    if hasattr(os, "chown") and new.stat().st_gid != was.st_gid:
        try:
            os.chown(new, -1, was.st_gid)
        except OSError:
            mode = (mode & 0o707) | ((mode & 0o007) << 3)
    # A file system without permissions of its own (a USB stick's) gives every file the same, and refuses to set them.
    if stat.S_IMODE(new.stat().st_mode) & 0o777 != mode:
        new.chmod(mode)


def placed(arrived: Path, name: str) -> Path:
    """Give the file ``arrived`` its ``name`` in its folder, or the name with
    the first number that is free: ``x (2).csv``."""
    ending = ending_of(name)
    stem = name[: len(name) - len(ending)]
    for number in itertools.count(1):
        place = arrived.parent / (name if number == 1 else f"{stem} ({number}){ending}")
        with moved(place):
            try:
                # The name is taken first, by an empty file of this process's own.
                place.open("x").close()
            except FileExistsError:
                continue
            # Read by whom a file made here is: a browser keeps its own from others.
            keep_access(place, arrived)
            os.replace(arrived, place)
        return place
    raise AssertionError("unreachable")


@contextmanager
def replaced_whole(path: Path) -> Iterator[Path]:
    """Where to write what ``path`` is to hold: a file beside it, moved over
    it once the block ends, or removed when the block raises. Where ``path``
    is a symbolic link, the file it leads to is the one written (made when it
    is not there), and the link stays. A file this process may not write is
    refused, as writing into it would be, though its folder would allow
    another in its place. One left by a process known to have ended (killed as
    it wrote) goes first."""
    file = Path(os.path.realpath(path))
    if file.is_symlink():
        raise WriteError("write-link-loop", errno.ELOOP, f"{path} is a symbolic link that leads back to itself.")
    if file.exists() and not os.access(file, os.W_OK):
        raise WriteError("write-not-allowed", errno.EACCES, f"You may not write {path}.")
    start, end = f".{file.name}.", ".partial"
    for left in file.parent.iterdir():
        if left.name.startswith(start) and left.name.endswith(end) and owner_gone(left.name[len(start):-len(end)]):
            with suppress(OSError):
                left.unlink()
    partial = file.with_name(f"{start}{owner_tag()}{end}")
    try:
        with write_refusals(path, file.parent):
            yield partial
        with moved(path):
            keep_access(file, partial)
            os.replace(partial, file)
    except BaseException:
        with suppress(OSError):
            partial.unlink()
        raise
