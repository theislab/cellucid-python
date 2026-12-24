"""
Where the file one action of the viewer writes goes on this computer: its
``save_to`` (:meth:`cellucid.jupyter.AnnDataViewer.act`).

``save_to`` names the file, or a folder for it. A file named takes the place
of one already there, whole or not at all. Its folders are made before the
viewer is asked, so a place nobody may write in is told before the work. Into a
folder (one that is there, or a path that ends in a slash) the file goes under
the name the viewer gives it, numbered where that name is taken.
"""

from __future__ import annotations

import os
from collections.abc import Iterable
from pathlib import Path
from typing import BinaryIO

from ._contracts import ArgumentError
from ._owners import owner_tag
from ._whole_file import ending_of, make_folder, placed, replaced_whole, write_refusals

__all__ = ["SavedFile"]


def _write(out: BinaryIO, parts: Iterable[bytes | memoryview]) -> None:
    for part in parts:
        out.write(part)


class SavedFile:
    """The file one action writes, on its way to where ``save_to`` says."""

    __slots__ = ("_in_folder", "_path", "failure", "saved")

    def __init__(self, save_to: str | os.PathLike[str]) -> None:
        text = os.fspath(save_to) if isinstance(save_to, str | os.PathLike) else None
        if not isinstance(text, str) or not text.strip():
            raise ArgumentError("argument-path", f"save_to is the path of a file or of a folder, not {save_to!r}")
        # Held to where this process works now, wherever it works when the file arrives.
        self._path = Path(os.path.abspath(Path(text).expanduser()))
        self._in_folder = text.endswith(("/", os.sep)) or self._path.is_dir()
        folder = self._path if self._in_folder else self._path.parent
        there = next(each for each in (folder, *folder.parents) if os.path.lexists(each))
        if not there.is_dir():
            raise ArgumentError("argument-path", f"save_to is in {there}, which is a file and no folder")
        #: The file, once it is written.
        self.saved: Path | None = None
        #: Why it was not, once that is known.
        self.failure: Exception | None = None

    @property
    def ending(self) -> str:
        """The ending the person gave the file (``".svg"``), or ``""``."""
        return "" if self._in_folder else ending_of(self._path.name)

    def make_its_folder(self) -> None:
        """Make the folder the file goes in; refused where this process may not write."""
        make_folder(self._path if self._in_folder else self._path.parent)

    def write(self, name: str, parts: Iterable[bytes | memoryview]) -> None:
        """Write the file the viewer calls ``name``, its bytes as they arrive."""
        if self._in_folder:
            folder = self._path
            arriving = folder / f".{name}.{owner_tag()}.partial"
            try:
                with write_refusals(folder / name, folder), arriving.open("wb") as out:
                    _write(out, parts)
                self.saved = placed(arriving, name)
            finally:
                arriving.unlink(missing_ok=True)
            return
        path = self._named_for(name)
        with replaced_whole(path) as partial, partial.open("wb") as out:
            _write(out, parts)
        self.saved = path

    def _named_for(self, name: str) -> Path:
        """The path given, with the ending of the file ``name`` where it has
        none; one with another ending is refused, since what opens the file
        would take it for what it is not."""
        ending = ending_of(name)
        if self._path.name.lower().endswith(ending.lower()):
            return self._path
        if self.ending == "":
            return self._path.with_name(self._path.name + ending)
        raise ArgumentError(
            "argument-save-to-ending",
            f"save_to names the file {self._path.name}, and the viewer wrote {name}: end the path in {ending}, or name a folder.",
        )
