"""The files Python still maps, found on any operating system.

Windows removes no file that is memory-mapped, and lets no other program
replace one: a served store must let every mapping go before it removes its
scratch folder, and let its source file go when it closes. Other systems
remove a mapped file without complaint, so a test asserts there is no
mapping left, which fails on every system where Windows would fail.

Each ``np.memmap`` is noted, weakly, as it is made. Asking the garbage
collector for every object would hold every object while it is looked through:
a store another thread drops meanwhile would stay alive, and a tuple another
thread is building would fail (CPython resizes none that something else holds).
"""

from __future__ import annotations

import threading
import weakref
from pathlib import Path

import numpy as np

_made: weakref.WeakValueDictionary[int, np.memmap] = weakref.WeakValueDictionary()
_finalize = np.memmap.__array_finalize__


def _noted(self: np.memmap, source: object) -> None:
    """Every array of the class passes here: one that maps a file, and each view of it."""
    _finalize(self, source)
    _made[id(self)] = self


np.memmap.__array_finalize__ = _noted  # type: ignore[method-assign]

#: One look at a time: a look holds each array while it reads its file's name.
_looking = threading.RLock()


def mapped_files(under: Path) -> list[Path]:
    """The files under ``under`` (a folder, or one file) that a live ``np.memmap`` maps.

    No collection is run first: an array left in a reference cycle is still
    mapped until a collection happens to run, which is not a release.
    """
    root = under.resolve()
    found = set()
    with _looking:
        for made in _made.valuerefs():
            value = made()
            name = None if value is None else value.filename
            del value
            if name is not None:
                path = Path(name).resolve()
                if path == root or path.is_relative_to(root):
                    found.add(path)
    return sorted(found)
