"""
The names a person gave columns and categories in the viewer, written by a pull.

A live viewer sends what the person calls columns of the dataset's ``obs`` and
categories of them (a ``names`` result), each by the dataset's own name. A
pull renames them in the object by the road an apply takes: the names are read
in the object as :mod:`._names` says and planned by :mod:`._labels`, and what
follows a column follows it: its colors, the records of scanpy's and
Cellucid's that name it or its categories, and the computed elements by its
groups. The renames are recorded in ``uns['cellucid']['history_applied']``
beside those of every apply, so a later pull, and a later apply of a session of
the same history, reads each name as the column or category it is.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from ..session import package_version
from ._analyses import analyses_renamed
from ._apply import (
    _GeneSetColumns,
    _iso_now,
    _refuse_original_position,
    _write_object,
    _Writes,
    history_applied,
)
from ._columns import ShownColumns
from ._computed import ClustersAfter, computed_rows, follow_labelings
from ._groupings import GroupingNames, column_names_after, grouping_categories_of
from ._labels import _plan_labels
from ._names import session_column_of, viewer_names


@dataclass(frozen=True)
class WrittenNames:
    """What :func:`write_viewer_names` did: the ``obs`` columns renamed
    (``columns``, old name to new), the categories renamed (``categories``, by
    the column's name now), the computed elements taken off the object
    (``removed``: by groups that are no longer there), and each name not
    written, with why (``skipped``)."""

    columns: dict[str, str] = field(default_factory=dict)
    categories: dict[str, dict[str, str]] = field(default_factory=dict)
    removed: list[str] = field(default_factory=list)
    skipped: dict[str, str] = field(default_factory=dict)


def write_viewer_names(target: Any, names: dict[str, Any], *, take_back: bool) -> WrittenNames:
    """Rename the ``obs`` columns of ``target`` and their categories as the
    viewer calls them, in place. ``names``: the ``meta`` of a ``names`` result;
    ``take_back``: whether a name an earlier pull or apply of the same history
    gave, which the viewer no longer says, is taken back."""
    applied = history_applied(target)
    columns = ShownColumns(target)
    # A whole value of the domain, as a step holds one: the labels plan reads every part of it.
    overlays = {
        "renamedFields": [{"source": "obs", "key": entry["key"], "name": entry["name"]} for entry in names["columns"]],
        "renamedCategories": [
            {"source": "obs", "field": entry["column"], "category": entry["category"], "name": entry["name"]} for entry in names["categories"]
        ],
        "deletedFields": [],
        "userFields": [],
    }
    used = list(dict.fromkeys([*(entry["key"] for entry in names["columns"]), *(entry["column"] for entry in names["categories"])]))
    called = viewer_names(target, applied, history=names["history"], used=used, columns=columns.names, take_back=take_back)
    labels = _plan_labels(overlays, columns, session=called, uns=columns.uns_keys)
    skipped = {
        f"obs/{row['from'][0]}" if row["column"] is None else f"obs/{row['column']}: {row['from'][0]}": str(row["note"])
        for row in labels.rows if row["status"] == "not-applied"
    }
    if not labels.renamed:
        return WrittenNames(skipped=skipped)
    _refuse_original_position([], labels.replaced, labels.rename)
    after = column_names_after(columns.names, labels.rename, applied)
    column_of = session_column_of(called, labels.rename)
    followed = follow_labelings(
        [], target, columns, labels, applied, carried={}, fields={}, replaced={}, names=after, column_of=column_of,
        clusters=ClustersAfter([], columns, rename=labels.rename, names=after, column_of=column_of),
    )
    categories = grouping_categories_of([], columns, labels, applied, carried={}, fields={}, replaced={}, column_of=column_of)
    computed = computed_rows([] if followed.removed is None else [followed.removed], target, after, followed.relabeled)
    writes = _Writes(
        columns=[], replaced=labels.replaced, rename=labels.rename, gene_sets={}, renamed=labels.renamed,
        gene_set_columns=_GeneSetColumns(slot=None, modality=None, columns=[], notes=[]), recolor={},
        computed=computed.writes, computed_removes=computed.removes, computed_tables=followed.tables, computed_columns={}, computed_record=computed.record,
        analyses={}, analyses_removes=[], analyses_record=analyses_renamed(target, after),
        grouping_names=GroupingNames(columns=after, held=categories.held, written=categories.written),
    )
    _write_object(target, writes, {
        "session_sha256": None,
        "history": names["history"],
        "branch": names["branch"],
        "step": names["step"],
        "applied_at": _iso_now(),
        "cellucid_version": package_version(),
        "package": "python",
        "columns": [],
        "renamed": labels.renamed,
        "skipped": [
            {"kind": row["kind"], "name": row["name"], "note": row["note"] or ""} for row in labels.rows if row["status"] == "not-applied"
        ],
        "expression": None,
        "session": None,
    })
    by_column: dict[str, dict[str, str]] = {}
    for entry in labels.renamed:
        if entry["kind"] == "category" and entry["from"] != entry["to"]:
            by_column.setdefault(entry["column"], {})[entry["from"]] = entry["to"]
    return WrittenNames(
        columns=dict(labels.rename), categories=by_column,
        removed=[row["name"] for row in computed.rows if row["status"] == "remove"], skipped=skipped,
    )
