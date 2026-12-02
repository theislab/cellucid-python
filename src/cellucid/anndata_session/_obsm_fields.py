"""
The name rule of an obsm column field: one column of one ``obsm`` element
offered as a field of the cells, named by its element's key and the column,
``<key>[<column>]``.

- Column ``i`` of an array is ``<key>[i]``, counted from 0 without leading
  zeros, as NumPy indexes (``adata.obsm['X_pca'][:, 3]``) and as the viewer
  spells its layouts (``X_pca[0,1]``); a one-dimensional array is one column,
  ``<key>[0]``.
- A data frame's column is ``<key>[<name>]``, by its name, as pandas indexes
  (``adata.obsm['palantir_fate_probabilities']['Beta']``).
- A key of that form held by an ``obs`` column is that column: the obsm
  column is not offered under it.
- A field key names an obsm column when exactly one way of splitting it at a
  ``[`` before its final ``]`` names one; a name two columns would share is
  offered for neither. No order of the ``obsm`` keys is consulted, so the
  three languages agree without knowing how a reader orders ``obsm``.

The web app (``data/obsm-column-fields.js``) and cellucid-r
(``R/obsm-fields.R``) hold the same rule; ``obsm_column_fields.json`` (the
web app's ``tests/fixtures/obsm-column-fields.json``) is the cases the three
run. An apply uses it where it checks or reads a field: a field a step uses
is held when the object's ``obs`` has it or when it names a column of the
object's ``obsm``; a continuous copy of such a field reads that column.

An entry is what the rule knows of one ``obsm`` element: ``{"key", "kind":
"array", "width"}`` or ``{"key", "kind": "frame", "columns"}``.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse

#: A column of an array named as a field: a whole number from 0, no leading zeros.
_ARRAY_COLUMN = re.compile(r"(?:0|[1-9][0-9]*)")


def obsm_column_key(key: str, column: int | str) -> str:
    """The field key of one column of an ``obsm`` element (a modality's key as ``<m>:<key>``)."""
    return f"{key}[{column}]"


def _require_entry(entry: Any, index: int) -> Mapping[str, Any]:
    if not isinstance(entry, Mapping) or not isinstance(entry.get("key"), str) or entry["key"] == "":
        raise TypeError(f"obsm entry {index} names its key, a non-empty string.")
    kind = entry.get("kind")
    if kind == "array":
        width = entry.get("width")
        if isinstance(width, bool) or not isinstance(width, int) or width < 0:
            raise TypeError(f"obsm['{entry['key']}'] has a width of whole columns, not {width!r}.")
        return entry
    if kind == "frame":
        columns = entry.get("columns")
        if not isinstance(columns, Sequence) or isinstance(columns, str) or not all(isinstance(column, str) for column in columns):
            raise TypeError(f"obsm['{entry['key']}'] lists its columns by name.")
        return entry
    raise TypeError(f"obsm['{entry['key']}'] is an array or a frame, not {kind!r}.")


def _columns_of(entries: Sequence[Mapping[str, Any]]) -> Iterator[tuple[str, int | str]]:
    """Each column of the entries, in their order and each element's columns in order."""
    for index, raw in enumerate(entries):
        entry = _require_entry(raw, index)
        if entry["kind"] == "array":
            for position in range(entry["width"]):
                yield entry["key"], position
        else:
            for name in entry["columns"]:
                yield entry["key"], name


def obsm_column_fields(entries: Sequence[Mapping[str, Any]], obs_keys: Iterable[str]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """The obsm column fields of the entries (``{key, obsm, column}``), in
    their order and each element's columns in order, and the columns not
    offered, each in its place with why (``reason``): ``"obs"``, an ``obs``
    column holds the name; ``"ambiguous"``, a column of another element has
    it too (each of them is listed so)."""
    obs = set(obs_keys)
    made: dict[str, int] = {}
    for key, column in _columns_of(entries):
        name = obsm_column_key(key, column)
        made[name] = made.get(name, 0) + 1
    fields: list[dict[str, Any]] = []
    unlisted: list[dict[str, Any]] = []
    for key, column in _columns_of(entries):
        name = obsm_column_key(key, column)
        if made[name] > 1:
            unlisted.append({"key": name, "obsm": key, "column": column, "reason": "ambiguous"})
        elif name in obs:
            unlisted.append({"key": name, "obsm": key, "column": column, "reason": "obs"})
        else:
            fields.append({"key": name, "obsm": key, "column": column})
    return fields, unlisted


def parse_obsm_column_key(field_key: Any, entries: Sequence[Mapping[str, Any]]) -> tuple[str, int | str] | None:
    """The obsm column a field key names among the entries, by the rule:
    ``(key, column)`` for the one split of it at a ``[`` before its final
    ``]`` whose key is an entry and whose column is one of that entry's;
    None when none is, or more than one. Whether ``obs`` holds the key is
    the caller's to ask first."""
    if not isinstance(field_key, str) or not field_key.endswith("]"):
        return None
    by_key = {entry["key"]: entry for entry in (_require_entry(raw, index) for index, raw in enumerate(entries))}
    found: tuple[str, int | str] | None = None
    at = field_key.find("[", 1)
    while at != -1 and at < len(field_key) - 1:
        entry = by_key.get(field_key[:at])
        if entry is not None:
            text = field_key[at + 1:-1]
            column: int | str | None = None
            if entry["kind"] == "array":
                if _ARRAY_COLUMN.fullmatch(text) and int(text) < entry["width"]:
                    column = int(text)
            elif text in entry["columns"]:
                column = text
            if column is not None:
                if found is not None:
                    return None
                found = (entry["key"], column)
        at = field_key.find("[", at + 1)
    return found


def unlisted_obsm_column_words(item: Mapping[str, Any]) -> str:
    """Why a column is not offered as a field, in one sentence."""
    column = item["column"]
    which = f"column {column}" if isinstance(column, int) else f"column '{column}'"
    if item["reason"] == "obs":
        return f"obsm['{item['obsm']}'] {which} is not listed: obs holds a column named {item['key']}."
    return f"obsm['{item['obsm']}'] {which} is not listed: {item['key']} names a column of another obsm element too."


def obsm_entries_of(obsm: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The entries of an object's ``obsm`` (an AnnData's, a MuData's, the
    view of a MuData the session was saved on, whose modality arrays are
    ``<m>:<key>``): a numeric array's width (1 for a vector; a sparse one's
    too), a data frame's columns by their names as text. An array of other
    values (text, a MuData's boolean masks of what each modality measured)
    has no column the viewer offers, and is no entry."""
    entries: list[dict[str, Any]] = []
    for key in obsm:
        value = obsm[key]
        if isinstance(value, pd.DataFrame):
            entries.append({"key": str(key), "kind": "frame", "columns": [str(column) for column in value.columns]})
            continue
        shape: tuple[int, ...] = tuple(getattr(value, "shape", ()))
        if getattr(getattr(value, "dtype", None), "kind", None) not in ("i", "u", "f") or len(shape) not in (1, 2):
            continue
        entries.append({"key": str(key), "kind": "array", "width": 1 if len(shape) == 1 else int(shape[1])})
    return entries


def obsm_column_type(obsm: Mapping[str, Any], named: tuple[str, int | str]) -> Any:
    """The type one obsm column is stored in: a data frame column's, an
    array's (a MuData modality's array placed among the cells: its own,
    ``stored_dtype``)."""
    key, column = named
    value = obsm[key]
    if isinstance(value, pd.DataFrame):
        return value[next(name for name in value.columns if str(name) == column)].dtype
    return getattr(value, "stored_dtype", value.dtype)


def obsm_column_values(obsm: Mapping[str, Any], named: tuple[str, int | str]) -> Any:
    """One obsm column's values over every row, as the viewer reads them:
    ``named`` from :func:`parse_obsm_column_key` over the same ``obsm``. A
    sparse array's column is read dense."""
    key, column = named
    value = obsm[key]
    if isinstance(value, pd.DataFrame):
        return value[next(name for name in value.columns if str(name) == column)].to_numpy()
    position = int(column)
    if sparse.issparse(value):
        return np.asarray(value[:, [position]].toarray()).ravel()
    array = np.asarray(value)
    return array if array.ndim == 1 else array[:, position]
