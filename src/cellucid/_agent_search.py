"""
A file a person names without saying where it is ("pbmc.h5ad", or only
"pbmc"), looked for in the folders they let Cellucid use, and in those people
keep their files in (:mod:`cellucid._agent_files`).

The nearest come first: what lies in the folders themselves, then a level
deeper at a time. What a dataset is made of (the inside of a Zarr store) is not
looked at, nor what is hidden, nor where a link to a folder leads. A name is
compared without case, as a person writes it, and may leave the ending out:
"pbmc" is ``PBMC.h5ad`` where nothing is called just so.

The answer holds what is called so and nothing else: what more is in a
person's folders is not for an agent to read.
"""

from __future__ import annotations

import os
import time
import unicodedata
from collections import deque
from collections.abc import Iterable
from pathlib import Path
from typing import NamedTuple

from ._agent_files import is_link
from ._anndata_files import (
    cellucid_file_of_name,
    folder_format_of_paths,
    input_formats,
    name_without_ending,
)

#: How long a name is looked for. A person waits meanwhile; the file's whole path needs no search.
SEARCH_SECONDS = 10.0


class Found(NamedTuple):
    """What is called so, the nearest first, whether every folder was looked through in time, and how many were."""

    places: list[Path]
    everywhere: bool
    looked: int


def _plain(name: str) -> str:
    """A name as it is compared. A Mac's older disks keep an accent apart from its letter."""
    return unicodedata.normalize("NFC", name).casefold()


def _is_dataset_folder(path: Path) -> bool:
    """Whether a folder is a dataset by its name or by what lies in it, not deeper."""
    if name_without_ending(path.name, folder=True) is not None:
        return True
    try:
        return folder_format_of_paths([f"{path.name}/{name}" for name in os.listdir(path)]) is not None
    except OSError:
        return False


def _stem(name: str, *, folder: bool, session: bool) -> str | None:
    """What is left of a name without the ending of what is looked for, or None where it ends otherwise."""
    if not session:
        return name_without_ending(name, folder=folder)
    own = cellucid_file_of_name(name)
    return None if folder or own is None or own["id"] != "session" else Path(name).stem


def look_for(
    name: str, folders: Iterable[Path], *, flat: Iterable[Path] = (), session: bool = False, seconds: float = SEARCH_SECONDS
) -> Found:
    """What ``name`` may mean in ``folders``: every dataset of that name (or,
    of a path's end such as ``study/pbmc.h5ad``, in a folder called so), else
    every one whose name without its ending is that. Of the folders ``flat``
    only what lies in them is looked at. ``session`` looks for a saved session
    instead."""
    *above, last = map(_plain, Path(name).parts)
    inside_a_store = frozenset(input_formats()["folderMarkers"]["zarr"])
    until = time.monotonic() + seconds
    exact: list[Path] = []
    without_ending: list[Path] = []
    not_deeper = {*flat}
    waiting, seen, looked = deque([*folders, *not_deeper]), set(), 0
    while waiting:
        if time.monotonic() > until:
            break
        folder = waiting.popleft()
        if folder in seen:
            continue
        seen.add(folder)
        try:
            with os.scandir(folder) as listed:
                entries = sorted(listed, key=lambda entry: entry.name)
        except OSError:  # gone meanwhile, or not the person's to read
            continue
        looked += 1
        if not inside_a_store.isdisjoint(entry.name for entry in entries):
            continue
        here = [*map(_plain, folder.parts[len(folder.parts) - len(above) :])] == above
        for entry in entries:
            if entry.name.startswith("."):
                continue
            path, is_folder = Path(entry.path), entry.is_dir()
            if here and _plain(entry.name) == last and (not is_folder or (not session and _is_dataset_folder(path))):
                exact.append(path)
            elif here and (stem := _stem(entry.name, folder=is_folder, session=session)) is not None and _plain(stem) == last:
                without_ending.append(path)
            if is_folder and folder not in not_deeper and not is_link(entry) and name_without_ending(entry.name, folder=True) is None:
                waiting.append(path)
    return Found(exact or without_ending, not waiting, looked)
