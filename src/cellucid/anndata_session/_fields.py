"""
Planning the ``obs`` columns that carry a session's user-defined fields.

The ``field-overlays`` value at a step (``app/state/domains/field-overlays.js``)
lists every field a person or a notebook made (``userFields``), each one of:

- categorical: ``categories`` and ``codes``, a per-cell column ``{cells,
  values}`` by original position (``cells`` null: every cell); a code is a
  category's index, and its code type's largest value marks a cell with no
  category. (``groups``, a digest of the cells of each category and of the
  cells of none, is what the viewer tells an out-of-date result by; nothing
  of it is applied.) The column is a pandas ``category`` with those categories in
  order (every one, used or not), missing where a cell has no category. The
  colors it is shown in go with it as ``uns['<key>_colors']``
  (:func:`._columns.write_columns`), one ``#rrggbb`` a category
  (:func:`._colors.shown_category_colors`): the view in focus's recolors,
  else its ``palette`` (the colors it opens with: a field made from highlight
  pages takes its pages'), else Cellucid's own category colors;
- continuous with its own values (a column a notebook pushed, a copy of one
  or of what a computation made): ``values``, a per-cell column of
  ``Float32Array`` or ``Float64Array`` values, NaN for no value. The column
  has that type, NaN where a cell has no value;
- a copy of a numeric column of the dataset or of a gene (``sourceField``, no
  values of its own): the viewer reads its values from the field it names, and
  so does this (:class:`_Copies`): an obs column, a column of an ``obsm``
  element named by the obsm column name rule (``X_pca[3]``,
  ``palantir_fate_probabilities[Beta]``: :mod:`._obsm_fields`), or a gene
  named the way the session's data mapping names it (its gene-name set on its
  gene axis, made unique with the shared rule), copied from the expression
  matrix the mapping reads. The copy is written as an ``obs`` column under its
  own name, in the type the viewer holds the field it copies
  (:func:`continuous_type`); the ``obsm`` element it copies is never written
  as one. One whose values are not to be had (the object has no such column)
  is not applied, and says so.

Each column is named by the field's key (as shown). A field deleted in the
session, and a purged one (which holds no values), is not applied, and says
so. A cell the session does not know (one the viewer did not open) is
missing.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse

from .._plural import plural
from ..data_mapping import mapped_expression_matrix, resolve_gene_names
from ._colors import Recolors, shown_category_colors
from ._columns import categorical_column, continuous_column, without_unknown
from ._feature_tables import feature_named
from ._names import SessionNames
from ._obsm_fields import (
    obsm_column_type,
    obsm_column_values,
    obsm_entries_of,
    parse_obsm_column_key,
)
from ._primitives import (
    RoundTripError,
    _require_array,
    _require_bool,
    _require_category_list,
    _require_cell_list,
    _require_exact_keys,
    _require_list,
    _require_new_field_key,
    _require_optional_text,
    _require_record,
    _require_source,
    _require_text,
    _require_whole_number,
)
from ._records import _Candidate
from ._schema import (
    CODE_TYPES,
    COLUMN_KEYS,
    OVERLAP_STRATEGIES,
    SOURCE_FIELD_KEYS,
    USER_CATEGORY_KEYS,
    USER_CATEGORY_OPTIONAL_KEYS,
    USER_FIELD_KEYS,
    USER_VALUES_KEYS,
)


def _source_field(value: Any, *, label: str) -> dict[str, Any]:
    record = _require_record(value, label=label)
    if "sourceKey" not in record or set(record) - SOURCE_FIELD_KEYS:
        raise RoundTripError("apply-value-keys", f"This session's {label} must name sourceKey, and may name sourceIndex and kind only.")
    out: dict[str, Any] = {"sourceKey": _require_text(record["sourceKey"], label=f"{label}.sourceKey")}
    if "sourceIndex" in record:
        out["sourceIndex"] = _require_whole_number(record["sourceIndex"], label=f"{label}.sourceIndex")
    if "kind" in record:
        out["kind"] = _require_text(record["kind"], label=f"{label}.kind")
    return out


def _operation(value: Any, *, of_gene: bool, label: str) -> None:
    """What made a field. A cut's rule, its own (``cut``) or the one a later edit of its categories keeps, says for how
    many of the open cells the viewer had read the gene cut (``of_gene``), and nothing of a numeric column."""
    if value is None:
        return
    record = _require_record(value, label=label)
    kind = _require_text(record.get("type"), label=f"{label}.type")
    if kind != "cut":
        if "cut" not in record:
            return
        label = f"{label}.cut"
        record = _require_record(record["cut"], label=label)
    if of_gene:
        _require_whole_number(record.get("known"), label=f"{label}.known")
    elif "known" in record:
        raise RoundTripError("apply-value-keys", f"This session's {label} holds known, which only a cut of a gene does.")


def _created_at(value: Any, *, label: str) -> None:
    if value is None:
        return
    if isinstance(value, bool) or not isinstance(value, int | float) or not np.isfinite(value) or value < 0:
        raise RoundTripError("apply-value-number", f"This session's {label} must be a finite non-negative number or null.")


def _column_part(value: Any, types: tuple[str, ...], n_obs: int, *, label: str) -> tuple[np.ndarray | None, np.ndarray, str]:
    """A per-cell column ``{cells, values}``: its cells (None: every cell),
    its values, and their typed-array type."""
    column = _require_exact_keys(value, COLUMN_KEYS, label=label)
    cells = None if column["cells"] is None else _require_cell_list(column["cells"], n_obs, label=f"{label}.cells")
    values = _require_array(column["values"], types, label=f"{label}.values")
    expected = n_obs if cells is None else cells.size
    if values.data.size != expected:
        held = int(values.data.size)
        raise RoundTripError(
            "object-column-length",
            f"This session's {label} holds {held} {plural(held, 'value')} for "
            + ("every one of the dataset's" if cells is None else "its")
            + f" {expected} {plural(expected, 'cell')}."
        )
    return cells, values.data, values.type


def continuous_type(stored: Any) -> np.dtype:
    """The type the viewer holds a continuous field's values in, by the type
    its source is stored in (``data/continuous-values.js``): float64 for an
    integer type wider than 16 bits, which float32 cannot hold exactly (a
    pandas nullable integer by its own); float32 for every other number."""
    dtype = np.dtype(getattr(stored, "numpy_dtype", stored))
    return np.dtype(np.float64) if dtype.kind in "iu" and dtype.itemsize > 2 else np.dtype(np.float32)


def _numeric_series(values: Any, stored: Any, *, n_obs: int, index: pd.Index) -> pd.Series | None:
    """A copy's column: ``values`` (one a cell), the field it copies stored as ``stored``; None where they are no real numbers."""
    if isinstance(values, pd.api.extensions.ExtensionArray) and pd.api.types.is_numeric_dtype(values.dtype) and not pd.api.types.is_bool_dtype(values.dtype):
        # A pandas nullable number: a missing value is no value, NaN.
        values = values.to_numpy(dtype=np.float64, na_value=np.nan)
    array = np.asarray(values.toarray()) if sparse.issparse(values) else np.asarray(values)
    if array.ndim == 2 and array.shape[1] == 1:
        array = array[:, 0]
    if (
        array.shape != (n_obs,)
        or not np.issubdtype(array.dtype, np.number)
        or np.issubdtype(array.dtype, np.bool_)
        or np.issubdtype(array.dtype, np.complexfloating)
    ):
        return None
    # Copied as the viewer holds them (``overlay-public.js``): NaN, the
    # stored missing value -- and every cell a MuData modality did not
    # measure -- stays NaN.
    return pd.Series(array.astype(continuous_type(stored)), index=index)


def copy_absent_note(key: str) -> str:
    """Why a copy is not applied: the dataset has no column of the name it copies."""
    return f'It copies "{key}", which is no column of the dataset here, and the session holds no numbers of it.'


def copy_gene_note(key: str) -> str:
    """Why a copy of a gene is not applied: the object has no such gene, or has it at another place."""
    return f'It copies the gene "{key}", which this object does not have where the session has it.'


def copy_unread_note(key: str) -> str:
    """Why a copy of a gene is not applied: the session reads its genes in no matrix the object has."""
    return f'It copies the gene "{key}", and this object has no matrix the session reads genes in.'


def copy_not_numbers_note(key: str) -> str:
    """Why a copy is not applied: the object holds something else than numbers under the name of the field it copies."""
    return f'It copies "{key}", which holds no numbers in this object.'


@dataclass(frozen=True)
class _Copies:
    """What a copy that holds no values reads: the column of the dataset, or
    the gene, it names by the dataset's name of it.

    That is a column of the object (``shown``), one an earlier apply renamed by
    its name now (``names``); never a field of the person's own, nor one a
    result of the step made (``computed``: whether one is, by its name), which
    may have the same name: a copy of those holds its own values."""

    shown: Any
    mapping: dict[str, Any]
    computed: Callable[[str], bool]
    names: SessionNames

    def values(self, source: str, source_field: Mapping[str, Any]) -> pd.Series | str:
        """The values of a copy of ``source_field``, or why they are not to be had."""
        key = source_field["sourceKey"]
        return self._gene(key, source_field) if source == "var" else self._cells(key)

    def _cells(self, key: str) -> pd.Series | str:
        """A field of the cells: a column of ``obs`` or of an ``obsm``
        element, found by its key alone, as the viewer finds it: its
        ``sourceIndex`` is its place in the viewer's list of the cells' fields
        (``getObsFields``: the continuous columns first, then the categorical
        ones, the obsm columns, the computed ones), which no object holds, and
        is not compared."""
        shown = self.shown
        if self.computed(key):
            return copy_absent_note(key)
        unread = self.names.unread_note(key)
        if unread is not None:
            return unread
        name = self.names.column_of(key) or self.names.held(key)
        matching = [position for position, held in enumerate(shown.obs.columns) if held == name]
        if len(matching) == 1:
            column = shown.obs.iloc[:, matching[0]]
            values = column.array if isinstance(column.dtype, pd.api.extensions.ExtensionDtype) else column.to_numpy(copy=True)
            # A MuData's modality column is placed among the cells as float64: stored as its own type.
            return self._column(key, values, getattr(shown, "obs_types", {}).get(name, column.dtype))
        named = None if matching else parse_obsm_column_key(name, obsm_entries_of(shown))
        return copy_absent_note(key) if named is None else self._column(key, obsm_column_values(shown, named), obsm_column_type(shown, named))

    def _gene(self, key: str, source_field: Mapping[str, Any]) -> pd.Series | str:
        """A gene, named the way the viewer named it: by the data mapping's
        gene-name set on its gene axis, made unique with the shared rule, so
        the second of two 'MATR3' rows is 'MATR3-1' here exactly as it was in
        the session, and at the place the session has it (its ``sourceIndex``:
        which of two rows of one name is the second goes by their order). Its
        values come from the matrix the mapping reads."""
        mapped = self.mapping.get("expression") is not None
        matching = [position for position, name in enumerate(resolve_gene_names(self.shown, self.mapping).names) if name == key] if mapped else []
        feature = None if matching else feature_named(self.shown, key)
        if feature is not None:
            # A protein shown beside the genes (`prot:CD3`): read from its own modality, whose list its index is no place in.
            genes, position, own = feature
            return self._column(key, mapped_expression_matrix(genes, own)[:, position], np.float32)
        if not mapped:
            return copy_unread_note(key)
        if len(matching) != 1 or source_field.get("sourceIndex", matching[0]) != matching[0]:
            return copy_gene_note(key)
        try:
            matrix = mapped_expression_matrix(self.shown, self.mapping)
        except ValueError:
            return copy_unread_note(key)
        # The viewer reads a gene's values as float32 whatever the matrix stores.
        return self._column(key, matrix[:, matching[0]], np.float32)

    def _column(self, key: str, values: Any, stored: Any) -> pd.Series | str:
        column = _numeric_series(values, stored, n_obs=int(self.shown.n_obs), index=self.shown.obs_names)
        return copy_not_numbers_note(key) if column is None else column


#: A palette color as a session writes it.
_HEX_COLOR = re.compile(r"#[0-9a-f]{6}")


def _check_category_definition(field: dict[str, Any], *, label: str) -> tuple[list[Any], tuple[str, ...] | None]:
    """A categorical field's categories and its palette (None when it has none)."""
    categories = _require_category_list(field["categories"], label=f"{label}.categories")
    groups = _require_list(field["groups"], label=f"{label}.groups")
    if len(groups) != len(categories) + 1 or not all(isinstance(digest, str) for digest in groups):
        raise RoundTripError("apply-value-list", f"This session's {label}.groups must be one text a category and one more.")
    _require_list(field["sourcePages"], label=f"{label}.sourcePages")
    if field["overlapStrategy"] not in OVERLAP_STRATEGIES:
        raise RoundTripError("apply-value-choice", f"This session's {label}.overlapStrategy is not one this version reads.")
    _require_optional_text(field["overlapLabel"], label=f"{label}.overlapLabel")
    if field["intersectionLabels"] is not None:
        _require_record(field["intersectionLabels"], label=f"{label}.intersectionLabels")
    _require_optional_text(field["uncoveredLabel"], label=f"{label}.uncoveredLabel")
    # The colors its categories open with in the viewer (a field made from
    # highlight pages: its pages' colors), or null.
    palette = field["palette"]
    if palette is not None and (
        not isinstance(palette, list)
        or len(palette) != len(categories)
        or not all(isinstance(color, str) and _HEX_COLOR.fullmatch(color) for color in palette)
    ):
        raise RoundTripError("apply-value-color", f"This session's {label}.palette must be null or one #rrggbb color a category.")
    return categories, None if palette is None else tuple(palette)


#: Why a field the session made is not applied.
DELETED_NOTE = "Deleted in the session."
PURGED_NOTE = "Deleted for good in the session: it holds no values."


def _plan_user_fields(
    fields: Any,
    shown: Any,
    *,
    computed: Callable[[str], bool],
    mapping: dict[str, Any],
    known: np.ndarray | None,
    recolors: Recolors,
    names: SessionNames,
) -> list[_Candidate]:
    """One column per user field, every field checked before a copy is read;
    a categorical one with the colors it is shown in (``recolors``: the view
    in focus's, :func:`._colors.focused_recolors`). A copy that holds no values
    reads the dataset's column or gene it names (:class:`_Copies`); one whose
    values are not to be had is not applied, with why, and the others are.
    ``computed``: whether a result of the step made the field of the cells of a
    name (:func:`._computed.is_computed_field`); ``names``: how the session's
    names of the ``obs`` columns read in the object."""
    n_obs = int(shown.n_obs)
    index = shown.obs_names
    ids: set[str] = set()
    candidates: list[_Candidate] = []
    for position, raw in enumerate(_require_list(fields, label="field-overlays value userFields")):
        label = f"field-overlays value userFields[{position}]"
        record = _require_record(raw, label=label)
        kind = record.get("kind")
        if kind not in ("category", "continuous"):
            raise RoundTripError("apply-value-choice", f"This session's {label}.kind must be \"category\" or \"continuous\".")
        purged = _require_bool(record.get("purged"), label=f"{label}.purged")
        copy_of = kind == "continuous" and record.get("sourceField") is not None
        keys = (
            USER_FIELD_KEYS if purged or copy_of
            else USER_CATEGORY_KEYS if kind == "category"
            else USER_VALUES_KEYS
        )
        field = _require_exact_keys(record, keys, label=label, optional=USER_CATEGORY_OPTIONAL_KEYS if keys is USER_CATEGORY_KEYS else ())
        field_id = _require_text(field["id"], label=f"{label}.id")
        if field_id in ids:
            raise RoundTripError("apply-value-twice", f"This session's field-overlays value holds the user field {field_id!r} twice.")
        ids.add(field_id)
        source = _require_source(field["source"], label=f"{label}.source")
        key = _require_new_field_key(field["key"], label=f"{label}.key")
        deleted = _require_bool(field["deleted"], label=f"{label}.deleted")
        if purged and not deleted:
            raise RoundTripError("apply-purged-not-deleted", f"This session's {label} is purged and not deleted.")
        _created_at(field["createdAt"], label=f"{label}.createdAt")
        source_field = None if field["sourceField"] is None else _source_field(field["sourceField"], label=f"{label}.sourceField")
        of_gene = source_field is not None and source_field.get("kind") == "gene-expression"
        _operation(field["operation"], of_gene=of_gene, label=f"{label}.operation")
        metadata: dict[str, Any] = {
            "kind": kind, "field_id": field_id, "key": key, "source": source, "deleted": deleted,
            "source_field": source_field,
        }

        def unapplied(note: str, metadata: dict[str, Any] = metadata, key: str = key) -> _Candidate:
            return _Candidate(kind="user-field", domain="field-overlays", name=key, values=None, cells=None, note=note, metadata=metadata)

        if purged:
            candidates.append(unapplied(PURGED_NOTE))
            continue
        colors: tuple[str, ...] | None = None
        if kind == "category":
            categories, palette = _check_category_definition(field, label=label)
            colors = shown_category_colors(categories, palette, recolors.get((source, field_id)))
            cells, codes, code_type = _column_part(field["codes"], tuple(CODE_TYPES), n_obs, label=f"{label}.codes")
            missing = CODE_TYPES[code_type]
            if len(categories) > missing:
                raise RoundTripError("apply-code-type-small", f"This session's {label} has more categories than its code type ({code_type}) can name.")
            codes64 = codes.astype(np.int64)
            invalid = np.flatnonzero((codes64 >= len(categories)) & (codes64 != missing))
            if invalid.size:
                count = len(categories)
                raise RoundTripError(
                    "object-column-code",
                    f"This session's {label}.codes holds the code {int(codes64[invalid[0]])}, and the field has "
                    f"{count} {plural(count, 'category', 'categories')}."
                )
            if deleted:
                candidates.append(unapplied(DELETED_NOTE))
                continue
            values = categorical_column(codes, categories, cells=cells, n_obs=n_obs, missing_code=missing, index=index)
        elif copy_of:
            if deleted:
                candidates.append(unapplied(DELETED_NOTE))
                continue
            values = None
        else:
            cells, numbers, _ = _column_part(field["values"], ("Float32Array", "Float64Array"), n_obs, label=f"{label}.values")
            if bool(np.isinf(numbers).any()):
                raise RoundTripError("apply-value-infinite", f"This session's {label}.values holds an infinity; a field holds finite values or NaN.")
            if deleted:
                candidates.append(unapplied(DELETED_NOTE))
                continue
            values = continuous_column(numbers, cells=cells, n_obs=n_obs, index=index)
        candidates.append(_Candidate(
            kind="user-field", domain="field-overlays", name=key, values=values, cells=None, note=None, metadata=metadata, colors=colors,
        ))
    copies = _Copies(shown=shown, mapping=mapping, computed=computed, names=names)

    def settled(candidate: _Candidate) -> _Candidate:
        """A candidate with its values on the cells the step knows; a copy's are read now that every field is checked."""
        if candidate.note is not None:
            return candidate
        values = candidate.values
        if values is None:
            read = copies.values(candidate.metadata["source"], candidate.metadata["source_field"])
            if isinstance(read, str):
                return replace(candidate, note=read)
            values = read
        known_values = without_unknown(values, known)
        return replace(candidate, values=known_values, cells=int(known_values.notna().sum()))

    return [settled(candidate) for candidate in candidates]
