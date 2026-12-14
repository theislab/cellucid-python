"""
scanpy's records that name an ``obs`` column, and what follows a column an
apply renames: the one rule the web app, this package and cellucid-r hold
(``computed_structures.json`` ``groupings``, the web app's
``data/anndata/structure-homes.js`` ``GROUPINGS``).

A kind of record names the column in some of its members (``names``: a
Marker genes record's ``params.groupby``, a dendrogram's ``groupby``,
PAGA's ``groups``, an embedding density's ``covariate``, the doublet
scores' ``batched_by``), each a text or a list of one text, and scanpy may
key it by the column (``key``: ``dendrogram_<column>``, ``<column>_sizes``).
A root ``uns`` record is of the first kind whose ``names`` and ``holds`` it
holds all; one under a key a kind keys by the column is of that kind.

When an apply renames a column, every such record names it by its new name,
in the form it was, and one keyed by the column moves to the key of its new
name, replacing what the object held there (as a renamed column's colors
do: ``_columns.write_columns``). A record of any other structure is left as
it is: nothing in it is taken for a column's name.
"""

from __future__ import annotations

from collections.abc import Mapping, MutableMapping
from typing import Any

import numpy as np

from ._computed import computed_structures

#: Where a kind's key puts the column's name.
GROUPING_COLUMN = "<column>"


def groupings() -> dict[str, dict[str, Any]]:
    """The kinds of scanpy record that name a column, by id: each ``title``
    (the words the renamed column's note names it by), ``calls``, ``key``
    (or None), ``names`` and ``holds`` (paths below the record)."""
    table: dict[str, dict[str, Any]] = computed_structures()["groupings"]
    return table


def renamed_column_note() -> str:
    """What goes with a column an apply renames, the note of its
    ``column-renamed`` row: its colors, and the kinds of :func:`groupings`
    by their titles, each once in the table's order (the web app's
    ``renamedColumnNote``, cellucid-r's ``.renamed_column_note()``)."""
    titles = list(dict.fromkeys(str(row["title"]) for row in groupings().values()))
    return (
        f"Its colors and scanpy's records that name it ({', '.join(titles)}) name it anew; "
        "uns records of other structures are left as they are."
    )


#: The renamed column's note (:func:`renamed_column_note`), made once from the shared table.
RENAMED_COLUMN_NOTE = renamed_column_note()


def column_names_after(columns: list[str], rename: Mapping[str, str], earlier: list[dict[str, Any]]) -> dict[str, str]:
    """Each name a record may give an ``obs`` column by that names another
    column once this apply is made, to that column's name there (the web
    app's ``columnNamesAfter``): a column this apply renames, to its new
    name; a name an earlier apply renamed (``Provenance.renamed``, followed
    through every later one) that the object does not hold, to the name its
    column has now, as this apply leaves it (a record written now names a
    column by the session's key, which an earlier apply of another step may
    have renamed).

    ``columns``: the object's ``obs`` columns, the computed ones the apply
    writes among them; ``earlier``: every earlier apply's renames, oldest
    first."""
    held = set(columns)
    now: dict[str, str] = {}
    for entry in earlier:
        if entry["kind"] != "column":
            continue
        for name, current in list(now.items()):
            if current == entry["from"]:
                now[name] = entry["to"]
        now[entry["from"]] = entry["to"]
    names = dict(rename)
    for name, current in now.items():
        if name not in held and current in held:
            names[name] = rename.get(current, current)
    return names


def moved_grouping_key(key: str, names: Mapping[str, str]) -> str | None:
    """The key a record under ``key`` moves to once the columns ``names``
    renames are renamed (a kind scanpy keys by its column, of a column
    renamed), or None when it stays."""
    for row in groupings().values():
        pattern = row["key"]
        if pattern is None:
            continue
        before, after = pattern.split(GROUPING_COLUMN)
        if len(key) <= len(before) + len(after) or not key.startswith(before) or not key.endswith(after):
            continue
        to = names.get(key[len(before): len(key) - len(after)])
        if to is not None:
            return f"{before}{to}{after}"
    return None


def _member(record: Any, path: list[str]) -> Any:
    """The member of ``record`` at ``path``, or None."""
    value = record
    for member in path:
        if not isinstance(value, Mapping) or member not in value:
            return None
        value = value[member]
    return value


def grouping_of(record: Any) -> dict[str, Any] | None:
    """The kind of record ``record`` is that names a column by a member,
    told by the members it holds, or None."""
    if not isinstance(record, Mapping):
        return None
    for row in groupings().values():
        if row["names"] and all(_member(record, path) is not None for path in [*row["names"], *row["holds"]]):
            return row
    return None


def grouping_name(value: Any) -> str | None:
    """A column's name as a member holds it: a text, or a list of one text
    (as scanpy keeps a dendrogram's ``groupby``); None for anything else."""
    if isinstance(value, str):
        return value
    if isinstance(value, (list, tuple, np.ndarray)) and len(value) == 1 and isinstance(value[0], str):
        return value[0]
    return None


def _named(value: Any, to: str) -> Any:
    """``to`` in the form ``value`` holds a name: a text, or a list of one."""
    if isinstance(value, str):
        return to
    if isinstance(value, np.ndarray):
        return np.array([to], dtype=object if value.dtype.kind == "O" else None)
    return type(value)([to])


def renamed_grouping(record: Any, names: Mapping[str, str]) -> Any:
    """``record`` with each member of its kind that names a column ``names``
    renames naming the new one, in its form; ``record`` itself when it
    names none (every record is copied on the way to a member changed)."""
    row = grouping_of(record) if names else None
    if row is None:
        return record
    out = record
    for path in row["names"]:
        value = _member(out, path)
        name = grouping_name(value)
        to = None if name is None else names.get(name)
        if to is None:
            continue
        out = _with_member(out, path, _named(value, to))
    return out


def _with_member(record: Mapping[str, Any], path: list[str], value: Any) -> dict[str, Any]:
    first, *rest = path
    out = dict(record)
    out[first] = value if not rest else _with_member(record[first], rest, value)
    return out


def rename_groupings(uns: MutableMapping[str, Any], names: Mapping[str, str]) -> None:
    """Name each column ``names`` renames by its new name in every root
    ``uns`` record of scanpy's that names it, and move each keyed by such a
    column to the key of the new name, replacing what was there; every other
    record, ``uns['cellucid']`` among them, as it is."""
    if not names:
        return
    moved: dict[str, str] = {}
    for key in list(uns):
        to = None if key == "cellucid" else moved_grouping_key(str(key), names)
        if to is not None:
            moved[str(key)] = to
    held = {key: uns.pop(key) for key in moved}
    for key in list(uns):
        if key == "cellucid":
            continue
        renamed = renamed_grouping(uns[key], names)
        if renamed is not uns[key]:
            uns[key] = renamed
    for key, to in moved.items():
        uns[to] = renamed_grouping(held[key], names)
