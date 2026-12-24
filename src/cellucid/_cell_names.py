"""Whose rows a pandas input holds: those its index names, never those at its places.

A Series or a DataFrame someone computed often lists the cells in another
order than the dataset (a sort, a merge, a part of them), so each function that
takes values or cells reads one by the names of its index, or refuses it: a
push, the cells of an action, a subsample's groups, the inputs of a drift and
of ``prepare()``. An array, a list, and an index that is only pandas' count of
the rows name nothing: one value a cell, in order. cellucid-r reads the names
of a vector and the row names of a matrix by the same rule.
"""

from __future__ import annotations

from collections.abc import Mapping

import pandas as pd

from ._contracts import ArgumentError
from .data_mapping import _make_index_unique


def index_names(index: pd.Index) -> pd.Index | None:
    """The names an index gives; None for the numbers ``0 .. n-1``, which
    pandas gives rows nobody named."""
    counted = pd.api.types.is_integer_dtype(index.dtype) and index.equals(pd.RangeIndex(len(index)))
    return None if counted else index


def row_names(value: object) -> pd.Index | None:
    """The names a Series or a DataFrame gives its rows; None for anything
    else, and where its index names none (:func:`index_names`)."""
    return index_names(value.index) if isinstance(value, pd.Series | pd.DataFrame) else None


def unique_cell_names(names: pd.Index) -> pd.Index:
    """Cell names as ``prepare()`` writes them: a repeated one numbered
    (:func:`.data_mapping.make_unique_names`), so an object that repeats a name
    and the file written from it name their cells alike."""
    return names if names.is_unique else pd.Index(_make_index_unique(names.tolist(), "-"), dtype=object)


def axis_names(value: object, axis: int = 0) -> pd.Index | None:
    """The names a pandas input gives its rows (``axis`` 0) or its columns (1),
    an index its own; None for an array, or for ``0 .. n-1``, the names pandas
    and anndata give rows that have none."""
    if isinstance(value, pd.Index):
        index = value
    elif isinstance(value, pd.DataFrame | pd.Series):
        index = value.axes[axis]
    else:
        return None
    last = len(index) - 1
    if last < 0 or (str(index[0]) == "0" and str(index[last]) == str(last) and all(str(name) == str(at) for at, name in enumerate(index))):
        return None
    return index


def first_difference(names: pd.Index, reference: pd.Index) -> int | None:
    """The first place two indexes of one length differ, their names compared as text; None where none does."""
    if names.equals(reference):
        return None
    return next((at for at, (one, other) in enumerate(zip(names, reference, strict=True)) if str(one) != str(other)), None)


def require_same_cells(given: Mapping[str, pd.Index]) -> None:
    """Refuse inputs that name other cells, or the same in another order.

    ``given`` are the names each input gives its cells, by what a refusal calls
    the input. The first says what the others must be."""
    if not given:
        return
    first, reference = next(iter(given.items()))
    for source, names in given.items():
        at = first_difference(names, reference)
        if at is not None:
            raise ArgumentError(
                "argument-cell-names-disagree",
                f"The row names of {source} and {first} disagree at row {at:,} ({str(names[at])!r} and {str(reference[at])!r}). "
                "Every input must list the same cells in the same order: put the rows of one in the other's order by name (.loc[...]), "
                "or, where the order is the same already, give both the same names (or pass an array's values alone, .to_numpy())."
            )
