"""
Planning a session's labels: renamed obs columns and renamed categories.

The ``field-overlays`` value at a step names fields and categories as the
dataset does (``registries/rename-registry.js`` ``toEntries``):

- ``renamedFields`` ``[{source, key, name, of?}]``: an obs column (``source``
  ``"obs"``) is renamed to ``name``, keeping its place (a ``column-renamed``
  row; a column of a MuData's modality, ``rna:leiden``, stays that
  modality's: ``rna:<name>``); a gene's display name (``"var"``) is recorded,
  never applied to data; the key of a computed table's column
  (``X_cnmf[Program 1]``, with ``of``) is :mod:`._table_columns`' to plan;
- ``renamedCategories`` ``[{source, field, category, name, of?}]`` (``of``: of
  which numbered groups, :data:`._schema.GROUPS_KEYS`): in the obs
  column ``field``, the category ``category`` (a label, as JavaScript tells
  labels apart: ``1`` is not ``"1"``) reads ``name`` (a
  ``categories-renamed`` row, or ``categories-merged`` when ``name`` is a
  category the column has, or another rename of the column takes it too). A
  categorical column's categories are renamed in place; a text column has its
  values renamed;
- ``categoryOrders`` ``[{source, field, categories, of?}]`` (there once an order
  was given), and the ``order`` of one of the person's own ``userFields``: the
  order the viewer lists a field's categories in, recorded and never applied
  to data (a ``categories-ordered`` row, the categories in ``from``): a
  column's colors and records are read by its categories' own order;
- ``deletedFields`` ``[{source, key, purged}]``: recorded, never applied to
  data (a ``field-deleted`` row; the column stays).

Each becomes one row of the plan, applied (``write``), already applied
(``unchanged``: the object calls it so), or not applied with the reason
(``not-applied``): a column or category the object does not have, a new name
the object already uses. An object earlier applies renamed columns and
categories of may call either by another name than the session: how the
session's names read there, and which names an earlier apply gave are taken
back, is one rule (:mod:`._names`). A name taken back has a row of its own,
after those of the step's renames.
"""

from __future__ import annotations

from collections.abc import Callable, Collection
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from .._exact_integers import as_exact_text, holds_unsafe_integers
from .._history_rules import category_label_text
from ._columns import ShownColumns
from ._groupings import RENAMED_COLUMN_NOTE
from ._names import (
    NamesRead,
    PlannedName,
    PlannedNames,
    SessionNames,
    categories_together_note,
    plan_names,
    several_categories_note,
    taken_category_note,
    unheld_key_note,
)
from ._primitives import (
    RoundTripError,
    _category_identity,
    _require_bool,
    _require_category_primitive,
    _require_exact_keys,
    _require_field_key,
    _require_list,
    _require_new_field_key,
    _require_source,
)
from ._records import _ColumnPlan
from ._schema import (
    CATEGORY_ORDER_KEYS,
    DELETED_FIELD_KEYS,
    GROUPS_KEYS,
    RENAMED_CATEGORY_KEYS,
    RENAMED_FIELD_KEYS,
)


def _check_entries(overlays: dict[str, Any]) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    """The renames and deletions of a field-overlays value, checked."""
    renamed_fields: list[dict[str, Any]] = []
    seen_fields: set[tuple[str, str]] = set()
    for position, raw in enumerate(_require_list(overlays["renamedFields"], label="field-overlays value renamedFields")):
        label = f"field-overlays value renamedFields[{position}]"
        entry = _require_exact_keys(raw, RENAMED_FIELD_KEYS, optional=GROUPS_KEYS, label=label)
        source = _require_source(entry["source"], label=f"{label}.source")
        key = _require_field_key(entry["key"], label=f"{label}.key")
        name = _require_new_field_key(entry["name"], label=f"{label}.name")
        if (source, key) in seen_fields:
            raise RoundTripError("apply-value-twice", f"This session's field-overlays value renames the {source} field {key!r} twice.")
        seen_fields.add((source, key))
        renamed_fields.append({"source": source, "key": key, "name": name})
    renamed_categories: list[dict[str, Any]] = []
    seen_categories: set[tuple[str, str, tuple[str, Any]]] = set()
    for position, raw in enumerate(
        _require_list(overlays["renamedCategories"], label="field-overlays value renamedCategories")
    ):
        label = f"field-overlays value renamedCategories[{position}]"
        entry = _require_exact_keys(raw, RENAMED_CATEGORY_KEYS, optional=GROUPS_KEYS, label=label)
        source = _require_source(entry["source"], label=f"{label}.source")
        field = _require_field_key(entry["field"], label=f"{label}.field")
        category = _require_category_primitive(entry["category"], label=f"{label}.category")
        new_label = _require_category_primitive(entry["name"], label=f"{label}.name")
        identity = (source, field, _category_identity(category))
        if identity in seen_categories:
            raise RoundTripError(
                "apply-value-twice",
                f"This session's field-overlays value renames the category {category!r} of {field!r} twice."
            )
        seen_categories.add(identity)
        renamed_categories.append({"source": source, "field": field, "category": category, "name": new_label})
    deleted_fields: list[dict[str, Any]] = []
    for position, raw in enumerate(_require_list(overlays["deletedFields"], label="field-overlays value deletedFields")):
        label = f"field-overlays value deletedFields[{position}]"
        entry = _require_exact_keys(raw, DELETED_FIELD_KEYS, label=label)
        deleted_fields.append({
            "source": _require_source(entry["source"], label=f"{label}.source"),
            "key": _require_field_key(entry["key"], label=f"{label}.key"),
            "purged": _require_bool(entry["purged"], label=f"{label}.purged"),
        })
    return renamed_fields, renamed_categories, deleted_fields


def _check_orders(overlays: dict[str, Any]) -> list[tuple[str, list[Any]]]:
    """Each field whose categories were given an order, with them in it: the dataset's fields, then the person's own."""
    orders: list[tuple[str, list[Any]]] = []
    seen: set[tuple[str, str]] = set()
    given = _require_list(overlays.get("categoryOrders", []), label="field-overlays value categoryOrders")
    for position, raw in enumerate(given):
        label = f"field-overlays value categoryOrders[{position}]"
        entry = _require_exact_keys(raw, CATEGORY_ORDER_KEYS, optional=GROUPS_KEYS, label=label)
        source = _require_source(entry["source"], label=f"{label}.source")
        field = _require_field_key(entry["field"], label=f"{label}.field")
        if (source, field) in seen:
            raise RoundTripError("apply-value-twice", f"This session's field-overlays value orders the categories of {field!r} twice.")
        seen.add((source, field))
        orders.append((field, _ordered_labels(entry["categories"], label=f"{label}.categories")))
    for position, raw in enumerate(_require_list(overlays["userFields"], label="field-overlays value userFields")):
        if isinstance(raw, dict) and "order" in raw and raw.get("deleted") is False:
            label = f"field-overlays value userFields[{position}]"
            orders.append((_require_field_key(raw.get("key"), label=f"{label}.key"), _ordered_labels(raw["order"], label=f"{label}.order")))
    return orders


def _ordered_labels(value: Any, *, label: str) -> list[Any]:
    """An order's categories, checked: each once."""
    labels = [_require_category_primitive(each, label=f"{label}[{at}]") for at, each in enumerate(_require_list(value, label=label))]
    if len({_category_identity(each) for each in labels}) != len(labels):
        raise RoundTripError("apply-value-twice", f"This session's {label} lists a category twice.")
    return labels


#: Why a label is not applied, in the words Python and R both use.
GENE_NAME_NOTE = "A gene's display name is recorded, never applied to the object."
GENE_CATEGORY_NOTE = "A gene has no categories."
ORDER_NOTE = "The order categories are listed in is recorded, never applied to the object: its colors and records are read by its own."
DELETION_NOTE = "A deletion is recorded, never applied to the object: the column stays."


def absent_column_note(column: str) -> str:
    return f'The object has no obs column "{column}".'


def taken_column_note(column: str) -> str:
    return f'The object already has an obs column "{column}" that Cellucid did not write; it is never replaced.'


def numbers_note(column: str) -> str:
    return f'The obs column "{column}" holds numbers, not categories.'


def no_category_note(column: str, category: Any) -> str:
    return f'The obs column "{column}" has no category "{label_text(category)}".'


def label_text(value: Any) -> str:
    """A category label's text, which names it: a rename, a merge or a recolor
    names the category whose label reads the same, whatever type the column
    holds it as (``1``, ``1.5``, ``true``; ``_history_rules.category_label_text``)."""
    return category_label_text(value)


def _missing(value: Any) -> bool:
    """Whether a value of a column is missing (None, NaN, pandas' NA): no category."""
    return value is None or bool(pd.isna(value))


def _renamed_categorical(column: pd.Series, renames: list[tuple[Any, Any]]) -> tuple[pd.Series, tuple[int, ...]]:
    """A categorical column with categories renamed (merged where two read
    alike, in the place of the first), and for each category after the place
    of the first category before it was made from (its colors follow it).
    Its categories are text: a category is named by its label's text."""
    texts = [label_text(value) for value in column.cat.categories]
    labels = list(texts)
    for category, name in renames:
        text = label_text(category)
        for index, value in enumerate(texts):
            if value == text:
                labels[index] = label_text(name)
    merged: list[str] = []
    first: list[int] = []
    position: dict[str, int] = {}
    remap = np.empty(len(labels) + 1, dtype=np.int64)
    remap[-1] = -1
    for index, label in enumerate(labels):
        if label not in position:
            position[label] = len(merged)
            merged.append(label)
            first.append(index)
        remap[index] = position[label]
    codes = remap[column.cat.codes.to_numpy().astype(np.int64)]
    values = pd.Categorical.from_codes(codes, categories=pd.Index(merged, dtype=object), ordered=bool(column.cat.ordered))
    return pd.Series(values, index=column.index), tuple(first)


def _renamed_text(column: pd.Series, renames: list[tuple[Any, Any]]) -> pd.Series:
    """A text column with the values each rename names (by their label's text)
    replaced by the new label's text."""
    out = column.copy()
    texts = [None if _missing(value) else label_text(value) for value in column.to_numpy(dtype=object)]
    for category, name in renames:
        text = label_text(category)
        hits = np.fromiter((value == text for value in texts), dtype=bool, count=len(texts))
        out[hits] = label_text(name)
    return out


def _shown_column(column: pd.Series) -> pd.Series:
    """A column as the viewer reads its labels: a boolean one's values are
    its categories (``false``, ``true``), and an integer one holding
    identifiers past 2^53 is their exact decimal text (``_exact_integers``);
    any other column as it is. A label renamed in either is written as text."""
    if column.dtype.kind == "b" or isinstance(column.dtype, pd.BooleanDtype):
        return column.astype(object).where(column.notna(), None)
    if holds_unsafe_integers(column):
        return as_exact_text(column)
    return column


def _labels_of(column: pd.Series) -> list[Any] | None:
    """A column's categories (a categorical's, a text or boolean column's values,
    identifiers past 2^53 as text: ``_shown_column``), or None for numbers."""
    column = _shown_column(column)
    if isinstance(column.dtype, pd.CategoricalDtype):
        return list(column.cat.categories)
    if column.dtype.kind in "OSU" or pd.api.types.is_string_dtype(column.dtype):
        return list(pd.unique(column.dropna()))
    return None


def _count(column: pd.Series, category: Any) -> int:
    text = label_text(category)
    values = _shown_column(column).to_numpy(dtype=object)
    return int(sum(1 for value in values if not _missing(value) and label_text(value) == text))


@dataclass(frozen=True)
class _Labels:
    """The labels of a step as they apply to one object's ``obs``: the plan's
    rows (in their order), the columns renamed (old name to new), the
    categorical or text columns rebuilt with renamed categories (by their
    name before any rename), what the categories of each are called after, by
    their places before (none where two become one), and the renames an apply
    records."""

    rows: list[dict[str, Any]]
    rename: dict[str, str]
    replaced: list[_ColumnPlan]
    relabeled: dict[str, list[str]]
    renamed: list[dict[str, Any]]


def _row(kind: str, name: str, status: str, **extra: Any) -> dict[str, Any]:
    return {"kind": kind, "domain": "field-overlays", "name": name, "column": None, "from": [], "cells": None,
            "status": status, "note": None, **extra}


@dataclass(frozen=True)
class _Relabeling:
    """The categories of one column of the object (``before``, its name
    there; ``after``, once the columns are renamed; ``beside``, the
    modality's own of a copy in the global ``obs``) and what the step makes of
    them: ``now``, their labels' texts; ``entries``, the step's renames of
    them; ``read``, how its names read among them; ``plan``."""

    before: str
    after: str
    column: pd.Series
    beside: pd.Series | None
    now: list[str]
    entries: list[dict[str, Any]]
    read: NamesRead
    plan: PlannedNames


def _relabeled(of: _Relabeling) -> tuple[_ColumnPlan, list[str]]:
    """The column with its categories as the plan leaves them, and what each
    of them is called after, by their places before (none where two become
    one)."""
    called = dict(zip(of.now, of.plan.after, strict=True))
    renames = [(name, to) for name, to in called.items() if to != name]
    beside = None if of.beside is None else _relabeled_column(of.beside, renames)[0]
    names_after = [called[text] for text in map(label_text, _labels_of(of.column) or [])]
    after = names_after if len(set(names_after)) == len(names_after) else []
    values, sources = _relabeled_column(of.column, renames)
    return _ColumnPlan(name=of.before, values=values, metadata={}, sources=sources, beside=beside), after


def _relabeled_column(column: pd.Series, renames: list[tuple[Any, Any]]) -> tuple[pd.Series, tuple[int, ...] | None]:
    """A column with categories renamed, and a categorical one's ``sources`` (:class:`._records._ColumnPlan`)."""
    if isinstance(column.dtype, pd.CategoricalDtype):
        return _renamed_categorical(column, renames)
    values = _renamed_text(_shown_column(column), renames)
    if column.dtype.kind == "b" or isinstance(column.dtype, pd.BooleanDtype):
        # A boolean column with a label renamed is text: the others as the viewer names them.
        values = values.map(lambda value: label_text(value) if isinstance(value, bool | np.bool_) else value)
    return values, None


def _category_row(of: _Relabeling, planned: PlannedName, category: str, *, shared: bool, uns: Callable[[str], Collection[str]]) -> dict[str, Any] | None:
    """The row of a planned category name, the history's own name of it
    ``category``; None where another says the same. ``shared``: another
    rename of the step takes the name too; ``uns``: as :func:`_plan_labels`'."""
    status, name, place = planned.status, planned.name, planned.place
    if status == "write":
        merged = name in of.plan.joined
    else:
        merged = shared or (
            status == "unchanged" and place is not None
            and (name in of.plan.joined or any(len(names) > 1 for names in of.read.called(place)))
        )
    kind = "categories-merged" if merged else "categories-renamed"
    if status == "write" and place is not None:
        from ..prepare_data._inputs import portable_names

        # As a record of scanpy's that keeps a group's name as a key is named after it (:mod:`._groupings`).
        key = name if of.plan.joined else portable_names(of.plan.after)[place]
        return _row(kind, name, "write", **{
            "column": of.after, "from": [of.now[place]], "cells": _count(of.column, of.now[place]),
            "note": None if key == name else unheld_key_note(name, key, uns(of.before)),
        })
    if status == "unchanged":
        return _row(kind, name, "unchanged", **{"column": of.after, "from": [category]})
    if status == "said":
        return None
    note = {
        "absent": lambda: no_category_note(of.after, category),
        "several": lambda: several_categories_note(of.after, category, [of.now[at] for at in planned.among]),
        "together": lambda: categories_together_note(of.after, planned.held),
        "taken": lambda: taken_category_note(of.after, category, name),
    }[status]()
    return _row(kind, name, "not-applied", **{"column": of.after, "from": [category], "note": note})


def _plan_labels(
    value: dict[str, Any], obs: ShownColumns, *, session: SessionNames, uns: Callable[[str], Collection[str]], of_tables: Collection[str] = (),
) -> _Labels:
    """The renames and deletions of a field-overlays value as rows against
    the columns ``obs``, each name read as :mod:`._names` says (``session``): a rename of
    what an earlier apply renamed is of what it is called now, and a name the
    person took back since is given back. ``uns``: the keys of the ``uns``
    records, the object's and the step's results', that may name a column's
    categories (:func:`._names.unheld_key_note`). ``of_tables``: the keys of
    ``renamedFields`` that are columns of the computed tables', planned with
    those (:mod:`._table_columns`)."""
    renamed_fields, renamed_categories, deleted_fields = _check_entries(value)
    renamed_fields = [entry for entry in renamed_fields if entry["source"] != "obs" or entry["key"] not in of_tables]
    present = session.present
    rows: list[dict[str, Any]] = []
    rename: dict[str, str] = {}
    renamed: list[dict[str, Any]] = []

    def unread(key: str) -> str:
        """Why a name of the history's reads as no column of the object."""
        return session.unread_note(key) or absent_column_note(key)

    def called(key: str, name: str) -> str:
        """What the viewer shows the column the history calls ``key`` as once it is renamed ``name``."""
        return obs.called(session.column_of(key) or key, name)

    def column_row(planned: PlannedName, key: str) -> None:
        """The row of a planned column name, the history's own name of it ``key``; none where another says the same."""
        name = planned.name
        if planned.status == "write" and planned.place is not None:
            before = present[planned.place]
            rename[before] = name
            renamed.append({"kind": "column", "column": None, "from": before, "to": name})
            rows.append(_row("column-renamed", name, "write", **{"from": [before], "note": RENAMED_COLUMN_NOTE}))
        elif planned.status == "unchanged":
            rows.append(_row("column-renamed", name, "unchanged", **{"from": [key]}))
        elif planned.status != "said":
            note = taken_column_note(name) if planned.status == "taken" else unread(key)
            rows.append(_row("column-renamed", name, "not-applied", **{"from": [key], "note": note}))

    # Columns: every applicable rename at once (two swapped names apply).
    asked = [
        entry for entry in renamed_fields
        if entry["source"] == "obs" and entry["name"] != entry["key"] and session.held(entry["key"]) not in session.unapplied
    ]
    columns = plan_names(
        present, session.columns, [(session.held(entry["key"]), called(entry["key"], entry["name"])) for entry in asked],
        merges=False, on_line=lambda apply, place: session.on_line(apply, present[place]),
    )
    planned_of = {entry["key"]: planned for entry, planned in zip(asked, columns.entries, strict=True)}
    for entry in renamed_fields:
        key, name = entry["key"], entry["name"]
        if entry["source"] == "var":
            rows.append(_row("column-renamed", name, "not-applied", **{"from": [key], "note": GENE_NAME_NOTE}))
        elif name == key:
            continue
        elif session.held(key) in session.unapplied:
            rows.append(_row("column-renamed", name, "not-applied", **{"from": [key], "note": unread(key)}))
        else:
            column_row(planned_of[key], key)
    for planned in columns.back:
        assert planned.place is not None
        column_row(planned, present[planned.place])

    # Categories, in the column each is in once the columns are renamed.
    relabeling: dict[str, _Relabeling | None] = {}

    def relabeling_of(before: str) -> _Relabeling | None:
        """What the step makes of the categories of a column of the object; None where it holds numbers."""
        if before not in relabeling:
            labels = _labels_of(obs[before])
            entries = [entry for entry in renamed_categories if entry["source"] == "obs" and session.column_of(entry["field"]) == before]
            if labels is None:
                relabeling[before] = None
            else:
                now = list(dict.fromkeys(map(label_text, labels)))
                renames = [(label_text(entry["category"]), label_text(entry["name"])) for entry in entries]
                read = session.categories(before, now, [category for category, _ in renames])
                plan = plan_names(now, read, renames, merges=True, on_line=lambda apply, _place: session.on_line(apply, before))
                relabeling[before] = _Relabeling(
                    before=before, after=rename.get(before, before), column=obs[before], beside=obs.beside(before), now=now, entries=entries, read=read, plan=plan,
                )
        return relabeling[before]

    for entry in renamed_categories:
        field, category, name = entry["field"], label_text(entry["category"]), label_text(entry["name"])
        if entry["source"] == "var":
            rows.append(_row("categories-renamed", name, "not-applied", **{"column": field, "from": [category], "note": GENE_CATEGORY_NOTE}))
            continue
        before = session.column_of(field)
        if before is None:
            rows.append(_row("categories-renamed", name, "not-applied", **{"column": field, "from": [category], "note": unread(field)}))
            continue
        of = relabeling_of(before)
        if of is None:
            after = rename.get(before, before)
            rows.append(_row("categories-renamed", name, "not-applied", **{"column": after, "from": [category], "note": numbers_note(after)}))
            continue
        at = next(index for index, other in enumerate(of.entries) if other is entry)
        shared = sum(label_text(other["name"]) == name for other in of.entries) > 1
        row = _category_row(of, of.plan.entries[at], category, shared=shared, uns=uns)
        if row is not None:
            rows.append(row)
    for before in present:
        of = relabeling_of(before) if before in session.relabeled else relabeling.get(before)
        for planned in of.plan.back if of is not None else []:
            assert of is not None and planned.place is not None
            row = _category_row(of, planned, of.now[planned.place], shared=False, uns=uns)
            if row is not None:
                rows.append(row)

    replaced: list[_ColumnPlan] = []
    relabeled: dict[str, list[str]] = {}
    for before, of in relabeling.items():
        if of is None or of.plan.after == of.now:
            continue
        # The renames of one apply are made at once; one that others are made one with is listed too, as itself.
        renamed.extend(
            {"kind": "category", "column": of.after, "from": name, "to": to}
            for name, to in zip(of.now, of.plan.after, strict=True) if to != name or name in of.plan.joined
        )
        plan, relabeled[before] = _relabeled(of)
        replaced.append(plan)

    for field, listed in _check_orders(value):
        rows.append(_row("categories-ordered", field, "not-applied", **{"from": [label_text(each) for each in listed], "note": ORDER_NOTE}))
    for entry in deleted_fields:
        rows.append(_row("field-deleted", entry["key"], "not-applied", note=DELETION_NOTE))
    return _Labels(rows=rows, rename=rename, replaced=replaced, relabeled=relabeled, renamed=renamed)
