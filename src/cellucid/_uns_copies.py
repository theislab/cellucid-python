"""Copies of an AnnData or MuData, and of its ``uns``, on every numpy the package accepts.

anndata reads strings of a Zarr store as numpy's ``StringDType``, and copies
``uns`` with ``copy.deepcopy``: in ``AnnData.copy()``, and in the copy a view
becomes when something is written to it. Before numpy 2.2.5, ``deepcopy`` of
such an array ends the process (a segmentation fault), where the array's own
``copy()`` holds. So whatever here copies an ``uns``, or writes to or copies a
view, does it through this module.
"""

from __future__ import annotations

import copy
from collections.abc import Iterator, Mapping
from typing import Any

import numpy as np

from ._anndata_files import is_mudata


class _Strings(np.ndarray):
    """An array of ``StringDType`` that ``deepcopy`` copies as the array copies itself."""

    def __deepcopy__(self, memo: dict[int, Any] | None, /) -> Any:
        return np.array(self)


def _copyable(value: Any) -> Any:
    """``value`` with its arrays of ``StringDType`` as :class:`_Strings` (the same memory), at any depth of an ``uns``."""
    if isinstance(value, Mapping):
        return {key: _copyable(held) for key, held in value.items()}
    if type(value) in (list, tuple):
        return type(value)(_copyable(held) for held in value)
    if isinstance(value, np.ndarray) and value.dtype.kind == "T":
        return value.view(_Strings)
    return value


def copied_uns(uns: Mapping[str, Any]) -> dict[str, Any]:
    """A deep copy of an ``uns``, or of a mapping in one."""
    copied: dict[str, Any] = copy.deepcopy(_copyable(uns))
    return copied


def _holders(data: Any) -> Iterator[Any]:
    """``data``, then its modalities if it is a MuData, as it holds them by then: what has an ``uns``."""
    yield data
    if is_mudata(data):
        yield from list(data.mod.values())


def _ready_to_copy(view: Any) -> Any:
    """``view``, whose ``uns`` anndata and mudata can copy.

    A view holds an ``uns`` of its own, except that the copy of a MuData's view
    copies the one of the MuData it is of: it gets a stand-in for that. The
    object it is a view of stays as it is.
    """
    for owner in _holders(view):
        if owner.is_view:
            owner._uns = _copyable(owner._uns)
            if is_mudata(owner):
                owner._mudata_ref = copy.copy(owner._mudata_ref)
                owner._mudata_ref._uns = owner._uns
    return view


def copied_rows(data: Any, rows: np.ndarray) -> Any:
    """A new in-memory object of ``data``'s ``rows``, in that order (a backed AnnData read into memory)."""
    view = _ready_to_copy(data[rows])
    return view.to_memory() if getattr(data, "isbacked", False) else view.copy()


def reordered(data: Any, order: np.ndarray) -> Any:
    """:func:`copied_rows` of every row, in another ``order``: the same object
    but for that. No cell is left out, so a category no cell holds stays, and
    its color, which a copy of some rows drops as anndata's
    ``remove_unused_categories`` says."""
    import anndata

    with anndata.settings.override(remove_unused_categories=False):
        return copied_rows(data, order)


def own_what_is_a_view(data: Any) -> None:
    """Make ``data``, and each modality of it, an object of its own where it is a view, as the first write to it would."""
    for owner in _holders(data):
        if owner.is_view:
            # The one write that both libraries take as it is: the frame it holds already.
            _ready_to_copy(owner).obs = owner.obs.copy()
