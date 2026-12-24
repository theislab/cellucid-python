"""
The names a step gives the columns of its computed tables.

A table of the cells a computation made (an ``obsm`` data frame) offers each
of its columns as a field, ``X_cnmf[Program 1]`` (:mod:`._obsm_fields`), and a
person may name one that is numbered: ``X_cnmf[Interferon]``, among the
``field-overlays`` value's ``renamedFields``. No ``obs`` column has that name:
the rename is of the table's column, and of the same column of every table its
result keeps (a program's scores of the genes in ``varm['cnmf_scores']`` beside its
usages in ``obsm['X_cnmf']``), by its place.

A table the apply writes has the names of the step. One the object holds of
the same result keeps the ones it has (a person may have named a column there)
but for those the step says, and for one an earlier apply on the step's line
gave that the person took back since (:mod:`._names`). A name no file holds as
a column's is written as one it does. The web app's copy
(``app/history/exports/anndata-copy.js`` ``planTableColumns``) and cellucid-r
(``R/session-tables.R``) plan the same rows; ``computed_column_names.json``
holds the three to them.
"""

from __future__ import annotations

from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import pandas as pd

from ._computed import (
    FRAME_INDEX,
    DecidedResult,
    _Decided,
    _Place,
    _place,
    _writer_of,
    element_name,
    element_of_name,
    element_words,
    page_ref,
)
from ._groupings import CategoryNames, groups_key
from ._labels import _row
from ._names import PlannedName, SessionNames, plan_names, read_names
from ._obsm_fields import obsm_column_key


@dataclass
class NamedTable:
    """A computed table of the cells: the name the viewer shows it by
    (``key``), the ``columns`` its run gave it, the element (``entry``), every
    element of its result with the same columns, itself among them
    (``together``), the id of that result (``result``), and what the step calls its columns (``asked``: the key of
    the field, the key it is shown under, the column's place)."""

    key: str
    columns: list[str]
    entry: _Decided
    together: list[_Decided]
    result: str
    asked: list[tuple[str, str, int]] = field(default_factory=list)


@dataclass(frozen=True)
class TableColumns:
    """What an apply calls the columns of the computed tables: the plan's
    ``rows``, what it calls otherwise as its record keeps it (``renamed``), the
    names each element's columns have after it (``columns``, by the element's
    name; only where they are not those it is written with or has), by the
    result a table is of, each column's name at the run to its name after it
    (``names``), and what the object's own records that name the columns of a
    table it holds are to call them, where one is named anew (``held``, as
    :class:`._groupings.GroupingNames` has it)."""

    rows: list[dict[str, Any]]
    renamed: list[dict[str, Any]]
    columns: dict[str, list[str]]
    names: dict[str, dict[str, str]]
    held: dict[str, CategoryNames]


def named_table_column_note(elements: Sequence[Mapping[str, Any]], name: str, held: str) -> str:
    """Of a column named: the tables it is in, and the name it has there where no file holds the one given."""
    where = " and ".join(_words(element) for element in elements)
    return f"Named so in {where}." if name == held else f'Named "{held}" in {where}: no file holds "{name}" as a column\'s name.'


def taken_table_column_note(element: Mapping[str, Any], name: str) -> str:
    return f'{_words(element)} already has a column "{name}" that Cellucid did not name so; it is never renamed.'


def other_table_columns_note(element: Mapping[str, Any]) -> str:
    return f"{_words(element)} has other columns than Cellucid wrote, so none is named."


def unapplied_table_note(element: Mapping[str, Any]) -> str:
    return f"The session's {_words(element)} is not applied, so neither is what it calls its columns."


def _words(element: Mapping[str, Any]) -> str:
    return element_words(element["slot"], element["key"], element.get("modality"))


def _run_columns(entry: _Decided) -> list[str] | None:
    """The columns the run gave a data frame of the cells or of the genes; None for any other element."""
    columns = (entry.element.get("about") or {}).get("columns")
    if _writer_of(entry.element["structure"]) != "frame" or not isinstance(columns, list):
        return None
    return [str(column) for column in columns]


def _held_columns(entry: _Decided) -> list[str] | None:
    """The columns of the data frame the object holds an element as; None where it is none (a person made another of it)."""
    assert entry.place is not None
    held = entry.place.holder[entry.held_key or entry.element["key"]]
    return [str(column) for column in held.columns] if isinstance(held, pd.DataFrame) else None


def named_tables(overlays: Mapping[str, Any], decided: Sequence[DecidedResult], obs_columns: Collection[str]) -> list[NamedTable]:
    """The step's computed tables of the cells, each with what the
    ``field-overlays`` value calls its columns. A key an ``obs`` column of the
    object has is that column's."""
    tables: list[NamedTable] = []
    for each in decided:
        if each.result is None:
            continue
        framed = [(entry, columns) for entry in each.entries if (columns := _run_columns(entry)) is not None]
        for entry, columns in framed:
            if entry.element["slot"] != "obsm":
                continue
            key = page_ref("obsm", entry.element["key"], entry.element.get("modality"))[1]
            tables.append(NamedTable(key=key, columns=columns, entry=entry, together=[other for other, names in framed if names == columns],
                                     result=str(each.result["id"])))
    at = {obsm_column_key(table.key, column): (table, place) for table in tables for place, column in enumerate(table.columns)}
    entries = overlays.get("renamedFields")
    for renamed in entries if isinstance(entries, list) else []:
        if not isinstance(renamed, Mapping) or renamed.get("source") != "obs" or not isinstance(renamed.get("name"), str):
            continue
        named = renamed.get("key")
        if not isinstance(named, str) or named in obs_columns or named not in at:
            continue
        table, place = at[named]
        # Given as the column's name alone, or as the field's key whole.
        name = renamed["name"]
        whole = name if name.startswith(f"{table.key}[") and name.endswith("]") else obsm_column_key(table.key, name)
        table.asked.append((named, whole, place))
    return tables


def plan_table_columns(tables: Sequence[NamedTable], *, session: SessionNames) -> TableColumns:
    """The names of the step for the columns of its computed tables, as rows,
    and what the tables' columns are called once the apply is made."""
    from ..prepare_data._inputs import portable_names

    out = TableColumns(rows=[], renamed=[], columns={}, names={}, held={})
    for table in tables:
        _plan_table(table, session, out, portable_names)
    return out


def _plan_table(table: NamedTable, session: SessionNames, out: TableColumns, portable_names: Any) -> None:
    """One table of :func:`plan_table_columns`, added to ``out``."""
    element, status = table.entry.element, table.entry.status

    def name_of(shown: str) -> str:
        return shown[len(table.key) + 1:-1]

    def refuse(note: str) -> None:
        for key, shown, _place_of in table.asked:
            out.rows.append(_row("column-renamed", shown, "not-applied", **{"from": [key], "note": note}))

    if status not in ("write", "replace", "unchanged"):
        refuse(unapplied_table_note(element))
        return
    already = status == "unchanged"
    held = _held_columns(table.entry) if already else table.columns
    if held is None or len(held) != len(table.columns):
        refuse(other_table_columns_note(element))
        return
    # The step's names as a file holds them, no two alike, and none the index's.
    said = {place: name_of(shown) for _, shown, place in table.asked}
    portable = portable_names([FRAME_INDEX, *(said.get(place, column) for place, column in enumerate(table.columns))])[1:]
    now = [obsm_column_key(table.key, name) for name in held]
    # The history calls each column what its run did, whatever the object calls it.
    read = replace(
        read_names(now, session.applied if already else [], history=session.history, names=[]),
        likely=[{obsm_column_key(table.key, column): place for place, column in enumerate(table.columns)}],
    )
    plan = plan_names(
        now, read, [(key, obsm_column_key(table.key, portable[place])) for key, _, place in table.asked],
        merges=False, on_line=lambda apply, _place_of: session.line(apply),
    )
    present = [other for other in table.together if other.status in ("write", "replace", "unchanged")]
    elements = [other.element for other in present]

    def add(planned: PlannedName, was: str, shown: str) -> None:
        assert planned.place is not None
        name = planned.name
        if planned.status == "write":
            out.renamed.append({"kind": "column", "column": None, "from": now[planned.place], "to": name})
            note: str | None = named_table_column_note(elements, name_of(shown), name_of(name))
            out.rows.append(_row("column-renamed", shown, "write", **{"from": [now[planned.place]], "note": note}))
        elif planned.status in ("unchanged", "taken"):
            note = taken_table_column_note(element, name_of(name)) if planned.status == "taken" else None
            out.rows.append(_row("column-renamed", shown, "not-applied" if planned.status == "taken" else "unchanged", **{"from": [was], "note": note}))

    for planned, (key, shown, _place_of) in zip(plan.entries, table.asked, strict=True):
        add(planned, key, shown)
    for planned in plan.back:
        assert planned.place is not None
        add(planned, now[planned.place], planned.name)
    after = [name_of(name) for name in plan.after]
    out.names[table.result] = dict(zip(table.columns, after, strict=True))
    if already and after != held:
        out.held[groups_key("obsm", table.key)] = CategoryNames(lists=[held], after=after)
    for other in present:
        names = _held_columns(other) if other.status == "unchanged" else table.columns
        if names is not None and len(names) == len(after) and names != after:
            out.columns[element_name(other.element["slot"], other.element["key"], other.element.get("modality"))] = after


def name_table_columns(adata: Any, columns: Mapping[str, Sequence[str]]) -> None:
    """Name the columns of each data frame of ``columns`` (by its element's name) so, in their order."""
    for name, names in columns.items():
        ref = element_of_name(name)
        assert ref is not None
        place = _place(adata, *ref)
        assert isinstance(place, _Place)
        frame = place.holder[ref[1]].copy(deep=False)
        frame.columns = pd.Index(list(names), dtype=object)
        place.holder[ref[1]] = frame
