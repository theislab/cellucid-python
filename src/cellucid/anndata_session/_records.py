"""
The records the planners hand back, and those earlier applies left in an object.

:class:`_ColumnPlan` is one prepared ``obs`` column a pull writes;
:class:`_Candidate` is one column a session's step holds (a highlight group or
a user-defined field), with its values when the session applies it and why
not when it does not; the apply plan settles each against the object
(:mod:`._apply`). Nothing is written until every candidate is built, which is
what makes an application atomic. :func:`applied_records` reads what earlier
applies recorded under ``uns['cellucid']``, for a writer that goes on from it;
:func:`recorded_entries` reads the same for one that only looks at the object.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import pandas as pd

from .. import _history_rules as _rules
from ._primitives import RoundTripError


def applied_records(uns: Any, key: str, model: str) -> list[dict[str, Any]]:
    """What earlier applies recorded under ``uns['cellucid'][key]``: JSON
    text, a list of the history model's ``model`` records, oldest first.

    One this version cannot read (another version wrote it, or it was
    changed) is refused with what to do about it, never read loosely: the
    rule, its code and its advice are the web app's (``appliedRecords`` in
    ``app/history/exports/anndata-copy.js``) and cellucid-r's too.
    """
    if not isinstance(uns, Mapping):
        raise RoundTripError("object-uns", "adata.uns must be a dictionary")
    record = uns.get("cellucid")
    if record is None:
        return []
    if not isinstance(record, Mapping):
        raise RoundTripError("object-uns", "adata.uns['cellucid'] must be a dictionary if present")
    text = record.get(key)
    if text is None:
        return []

    def refusal(why: object) -> RoundTripError:
        return RoundTripError(
            "object-record",
            f"This version of Cellucid cannot read adata.uns['cellucid']['{key}'], which an earlier apply or copy wrote: {why}. "
            f"Delete it (del adata.uns['cellucid']['{key}']) and go on; everything else that was written stays.",
        )

    if not isinstance(text, str):
        raise refusal("it is not text")
    try:
        entries = json.loads(text)
    except ValueError as error:
        raise refusal("it is not JSON") from error
    if not isinstance(entries, list):
        raise refusal("it is not a list")
    for index, entry in enumerate(entries):
        try:
            _rules.check_record(model, entry, f"{key}[{index}]")
        except _rules.HistoryModelError as error:
            raise refusal(error) from error
    return entries


def recorded_entries(uns: Any, key: str) -> list[dict[str, Any]]:
    """The entries of the list ``uns['cellucid'][key]`` keeps as JSON text,
    for a reader that writes nothing back: a record that is no such list has
    none, and is never a reason to refuse the object (the web app's
    ``recordEntries``, ``data/anndata/cellucid-records.js``)."""
    record = uns.get("cellucid") if isinstance(uns, Mapping) else None
    text = record.get(key) if isinstance(record, Mapping) else None
    if not isinstance(text, str):
        return []
    try:
        entries = json.loads(text)
    except ValueError:
        return []
    return [entry for entry in entries if isinstance(entry, dict)] if isinstance(entries, list) else []


@dataclass(frozen=True)
class _ColumnPlan:
    """One ``obs`` column to write (:func:`._columns.write_columns`).

    ``colors`` are the colors a written column opens with in the viewer, one
    ``#rrggbb`` a category in its order (``uns['<name>_colors']``), or None
    when the writer knows none. ``sources`` belongs to a column relabeled in
    place (``write_columns``' ``replace``): for each category it has after,
    the place among its categories before of the first one it was made from
    (a merge keeps that one's color); None for a text column. ``beside`` is
    the same change made to a modality's own column, of one the global
    ``obs`` holds a copy of (:class:`._columns.ShownColumns`).
    """

    name: str
    values: pd.Series
    metadata: dict[str, Any]
    colors: tuple[str, ...] | None = None
    sources: tuple[int, ...] | None = None
    beside: pd.Series | None = None


@dataclass(frozen=True)
class _Candidate:
    """One column a step's state holds.

    ``kind`` is the plan row's (``user-field`` or ``highlight``), ``name`` the
    column it is written to, ``values`` the column (None when the session
    itself does not apply it: a field deleted in it, ``note`` says why),
    ``cells`` the cells it marks or labels, ``metadata`` what a pull records
    beside it (its result's kind and id), ``colors`` the colors it is shown
    in (a categorical field's, :func:`._colors.shown_category_colors`: the
    view in focus's recolors, else its ``palette``, else Cellucid's own
    category colors), None for a column without categories.
    """

    kind: str
    domain: str
    name: str
    values: pd.Series | None
    cells: int | None
    note: str | None
    metadata: dict[str, Any]
    colors: tuple[str, ...] | None = None
