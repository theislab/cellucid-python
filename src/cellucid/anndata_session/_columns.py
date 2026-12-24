"""
The ``obs`` columns of an AnnData or a MuData by the names the viewer shows
them, and the one writer of the columns Cellucid writes.

A MuData's columns lie in several frames: the global ``obs``, and each
modality's own, which the viewer shows as ``<modality>:<column>``.
:class:`ShownColumns` is that one list of names over the frames; a session
names every column by it, and :func:`write_columns` changes each in the frame
it lies in. What Cellucid adds goes to the global ``obs``; a column renamed or
relabeled stays in its modality.

Both ways results come back from the viewer use these: a saved session
(:func:`~cellucid.apply_cellucid_session_to_anndata`) and a pull from a live
viewer or the web app's exports (:func:`~cellucid.pull`). One rule each:

- a highlight group, the filter's visible cells: ``bool``, ``True`` for its
  cells; when the viewer opened a subsample, the nullable ``boolean`` dtype
  with ``<NA>`` for every cell it did not open (unknown, not "not
  selected");
- a categorical field: ``category`` with the viewer's categories in its order,
  missing (``NaN``) where a cell has no category or was not open;
- a continuous field or score: ``float32`` (``float64`` when the values came
  as such), ``NaN`` where a cell has no value or was not open.

Cells are original positions: rows of the object's ``obs`` in order.
:func:`write_columns` puts every planned column on at once, after every one
was built. What an apply or a pull writes beside them (computed elements, gene
sets, its record in ``uns``) lands with them or not at all: both write inside
:func:`whole_or_as_it_was`.

Its colors go with a column, the way Scanpy keeps them:
``uns['<column>_colors']``, one color a category in the column's order (the
viewer opens a column in them). One rule, :func:`write_columns`', the same in
cellucid-r and the web app's "Save AnnData with this state…":

- a column written (added or replaced) has the colors it is shown in when
  the writer knows them (a session's categorical field:
  :func:`._colors.shown_category_colors`), and none otherwise: colors held
  under its name described another column;
- a column removed takes its colors with it;
- a column renamed takes its colors along when they are Scanpy's form, a list
  of text (colors of another form are removed: they cannot be carried);
- a categorical column relabeled in place keeps its colors when no
  categories merged; when some did, each category keeps the color of the first
  one it was made from (it takes that one's place), and colors that are not a
  list of text with one a category before are removed; a text column
  relabeled loses its colors (Scanpy colors a text column by its sorted
  labels, which a rename reorders);
- a dataset column the session recolored (``recolor``) takes the colors it is
  shown in (:func:`._colors.plan_column_colors`), after its renames.

A column left as it is keeps its colors. The colors of a modality's column are
in the modality's ``uns``, under the column's name there, as Scanpy run on the
modality keeps them.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from typing import Any

import numpy as np
import pandas as pd

from .._anndata_files import is_mudata
from .._plural import plural
from .._scanpy_colors import colors_key, text_colors
from .._uns_copies import own_what_is_a_view
from ..data_mapping import own_name, shown_name
from ._primitives import RoundTripError
from ._records import _ColumnPlan


class ShownColumns:
    """The ``obs`` columns of an object by the names the viewer shows them:
    an AnnData's own; a MuData's global ones, then each modality's as
    ``<modality>:<column>``. Each is read as it is stored: a modality's on the
    modality's own cells.

    A global column named as the viewer shows a modality's is the copy older
    mudata versions (and ``pull_obs()``) make of it: one column in two
    frames, read from the global one, and changed in both.

    ``brought``: the computed columns an apply writes, by where they go
    (their modality, or None, and their key there): each is read in place of
    the one stored there, and a new one after the rest.
    """

    def __init__(self, target: Any, brought: Mapping[tuple[str | None, str], pd.Series] | None = None) -> None:
        self._owners: dict[str | None, Any] = {None: target}
        if is_mudata(target):
            self._owners |= {str(name): target.mod[name] for name in target.mod}
        self._brought = dict(brought or {})
        #: By the name shown, where the column lies: its modality (None: the object's own ``obs``) and its key there.
        self._homes: dict[str, list[tuple[str | None, str]]] = {}
        stored = [(modality, str(key)) for modality, owner in self._owners.items() for key in owner.obs.columns]
        for home in dict.fromkeys([*stored, *self._brought]):
            of = self._homes.setdefault(shown_name(home[1], home[0]), [])
            if not of or (of[0][0] is None and home[0] is not None and len(of) == 1):
                of.append(home)

    @property
    def names(self) -> list[str]:
        """Every column's name, as the viewer lists them."""
        return list(self._homes)

    def __contains__(self, name: object) -> bool:
        return name in self._homes

    def _stored(self, home: tuple[str | None, str]) -> pd.Series:
        return self._brought[home] if home in self._brought else self._owners[home[0]].obs[home[1]]

    def __getitem__(self, name: str) -> pd.Series:
        return self._stored(self._homes[name][0])

    def beside(self, name: str) -> pd.Series | None:
        """The modality's own column of one the global ``obs`` holds a copy of; None for a column in one place."""
        homes = self._homes[name]
        return self._stored(homes[1]) if len(homes) > 1 else None

    def modality_of(self, name: str) -> str | None:
        """The modality whose column ``name`` is; None for the object's own."""
        return self._homes[name][-1][0] if name in self._homes else None

    def called(self, name: str, new: str) -> str:
        """What the viewer shows a column as once it is renamed ``new``: a modality's stays its modality's."""
        modality = self.modality_of(name)
        return new if modality is None or own_name(new, modality) is not None else shown_name(new, modality)

    def colors(self, name: str) -> Any:
        """The colors Scanpy keeps for a column, as the viewer reads them: a modality's in the modality's ``uns``, else in the root's."""
        for modality, key in reversed(self._homes.get(name, [(None, name)])):
            held = self._owners[modality].uns.get(colors_key(key))
            if held is not None:
                return held
        return self._owners[None].uns.get(colors_key(name))

    def uns_keys(self, name: str) -> set[str]:
        """The keys of the ``uns`` records that may name a column: the root's, and its modality's."""
        return {str(key) for modality in {None, self.modality_of(name)} for key in self._owners[modality].uns}

    def frames(self) -> list[tuple[str | None, Any]]:
        """The object and each modality, by name, that hold a frame of columns."""
        return list(self._owners.items())

    def keys_in(self, modality: str | None) -> dict[str, str]:
        """The columns of one of :meth:`frames`, by the name shown, each with its key there."""
        return {name: key for name, homes in self._homes.items() for at, key in homes if at == modality}


def membership_column(
    n_obs: int,
    cells: np.ndarray | None,
    *,
    open_cells: np.ndarray | None,
    index: pd.Index,
) -> pd.Series:
    """``True`` for ``cells`` (every cell when None); ``<NA>`` outside ``open_cells``."""
    mask = np.ones(n_obs, dtype=bool) if cells is None else np.zeros(n_obs, dtype=bool)
    if cells is not None:
        mask[np.asarray(cells, dtype=np.int64)] = True
    if open_cells is None:
        return pd.Series(mask, index=index, copy=False)
    known = np.zeros(n_obs, dtype=bool)
    known[np.asarray(open_cells, dtype=np.int64)] = True
    if cells is None:
        # Every open cell: the visible set of a subsample is its open cells.
        mask = known.copy()
    values = pd.arrays.BooleanArray(mask, ~known)
    return pd.Series(values, index=index, copy=False)


def categorical_column(
    codes: np.ndarray,
    categories: Sequence[Any],
    *,
    cells: np.ndarray | None,
    n_obs: int,
    missing_code: int | None,
    index: pd.Index,
) -> pd.Series:
    """A categorical from codes over ``cells`` (every cell when None).

    ``missing_code`` is the code meaning "no category" (a code type's largest
    value), or None when every code names one. A cell outside ``cells`` has
    no category.
    """
    category_codes = np.asarray(codes).astype(np.int64, copy=True)
    if missing_code is not None:
        category_codes[category_codes == missing_code] = -1
    invalid = np.flatnonzero((category_codes < -1) | (category_codes >= len(categories)))
    if invalid.size:
        raise RoundTripError(
            "object-column-code",
            f"Code {int(category_codes[invalid[0]])} at position {int(invalid[0])} names no category "
            f"of the {len(categories)} declared"
        )
    if cells is not None:
        placed = np.full(n_obs, -1, dtype=np.int64)
        placed[np.asarray(cells, dtype=np.int64)] = category_codes
        category_codes = placed
    elif category_codes.size != n_obs:
        raise RoundTripError("object-column-length", f"{category_codes.size} {plural(category_codes.size, 'code')} do not cover the {n_obs} {plural(n_obs, 'cell')}")
    categorical = pd.Categorical.from_codes(
        category_codes.tolist() if category_codes.size == 0 else category_codes,
        categories=pd.Index(list(categories)),
        ordered=False,
    )
    return pd.Series(categorical, index=index)


def continuous_column(
    values: np.ndarray,
    *,
    cells: np.ndarray | None,
    n_obs: int,
    index: pd.Index,
) -> pd.Series:
    """Numbers over ``cells`` (every cell when None), ``NaN`` elsewhere."""
    array = np.asarray(values)
    dtype = np.float64 if array.dtype == np.float64 else np.float32
    if cells is None:
        if array.size != n_obs:
            raise RoundTripError("object-column-length", f"{array.size} {plural(array.size, 'value')} do not cover the {n_obs} {plural(n_obs, 'cell')}")
        return pd.Series(array.astype(dtype, copy=True), index=index)
    placed = np.full(n_obs, np.nan, dtype=dtype)
    placed[np.asarray(cells, dtype=np.int64)] = array
    return pd.Series(placed, index=index)


def without_unknown(values: pd.Series, known: np.ndarray | None) -> pd.Series:
    """A column with every cell outside ``known`` (ascending original
    positions; None: every cell) missing: no category for a categorical,
    ``NaN`` for numbers. A session that knows the state of some cells only
    (the cells the viewer had open) says nothing about the others."""
    if known is None:
        return values
    unknown = np.ones(len(values), dtype=bool)
    unknown[np.asarray(known, dtype=np.int64)] = False
    if isinstance(values.dtype, pd.CategoricalDtype):
        codes = values.cat.codes.to_numpy().astype(np.int64, copy=True)
        codes[unknown] = -1
        return pd.Series(pd.Categorical.from_codes(codes, dtype=values.dtype), index=values.index)
    numbers = values.to_numpy(copy=True)
    if numbers.dtype.kind != "f":
        raise RoundTripError("object-column-unknown", "Only a categorical or a floating-point column has a missing value for an unknown cell")
    numbers[unknown] = np.nan
    return pd.Series(numbers, index=values.index)


def _next_colors(
    columns: ShownColumns,
    plans: Sequence[_ColumnPlan],
    remove: Sequence[str],
    replace: Sequence[_ColumnPlan],
    rename: Mapping[str, str],
    recolor: Mapping[str, Sequence[str]] | None = None,
) -> dict[str, list[str] | None]:
    """The colors a :func:`write_columns` call leaves (see the module): of
    each column whose colors it changes, by the name shown, its colors or
    None (removed)."""
    changed: dict[str, list[str] | None] = {}

    def held(column: str) -> Any:
        return changed[column] if column in changed else columns.colors(column)

    def put(column: str, colors: list[str] | None) -> None:
        changed[column] = colors

    for name in remove:
        put(name, None)
    for plan in replace:
        if plan.sources is None:
            put(plan.name, None)
            continue
        before = len(columns[plan.name].cat.categories)
        if len(plan.sources) == before:
            continue
        colors = text_colors(held(plan.name))
        put(plan.name, None if colors is None or len(colors) < before else [colors[at] for at in plan.sources])
    moved = {old: text_colors(held(old)) for old in rename}
    for old in rename:
        put(old, None)
    for old, new in rename.items():
        put(new, moved[old])
    for name, shown in (recolor or {}).items():
        put(name, list(shown))
    for plan in plans:
        put(plan.name, None if plan.colors is None else list(plan.colors))
    return changed


@contextmanager
def whole_or_as_it_was(target: Any) -> Iterator[None]:
    """What is written on ``target`` inside lands whole: when a write fails or
    the person interrupts it, what was written before it is taken back and the
    error goes on, so an object never holds columns whose record is missing.

    What is kept to go back to is which value every key and column held, of
    the object, each modality and each raw matrix, never a copy of the values:
    every writer here puts a new value under a key and changes none in place.
    """
    own_what_is_a_view(target)
    owners = [target, *(target.mod[name] for name in target.mod)] if is_mudata(target) else [target]
    raws = [raw for raw in (getattr(owner, "raw", None) for owner in owners) if raw is not None]
    frames = [(owner, name, getattr(owner, name).copy(deep=False)) for owner in owners for name in ("obs", "var")]
    raw_frames = [(raw, raw.var.copy(deep=False)) for raw in raws]
    mappings = [(owner, name, dict(getattr(owner, name))) for owner in owners for name in ("obsm", "varm", "obsp", "uns")]
    mappings += [(raw, "varm", dict(raw.varm)) for raw in raws]
    try:
        yield
    except BaseException:
        for owner, name, frame in frames:
            setattr(owner, name, frame)
        for raw, frame in raw_frames:
            # ``Raw`` takes no new frame: its own is put back in place.
            for column in [column for column in raw.var.columns if column not in frame.columns]:
                del raw.var[column]
            for column in frame.columns:
                raw.var[column] = frame[column]
        for owner, name, held in mappings:
            mapping = getattr(owner, name)
            for key in list(mapping):
                del mapping[key]
            for key, value in held.items():
                mapping[key] = value
        raise


def write_columns(
    target: Any,
    plans: Sequence[_ColumnPlan],
    *,
    remove: Sequence[str] = (),
    replace: Sequence[_ColumnPlan] = (),
    rename: Mapping[str, str] | None = None,
    recolor: Mapping[str, Sequence[str]] | None = None,
) -> None:
    """Change the columns of ``target``, each by the name the viewer shows it:
    drop those of ``target.obs`` in ``remove``, put each of ``replace`` in
    place of the column of its name, rename the columns ``rename`` names (old
    name to new, all at once, each keeping its place), then put every planned
    column on ``target.obs`` (replacing a column of the same name). A column
    replaced or renamed is changed in the frame it lies in, a modality's
    among them. Every column is built before this runs, so each frame changes
    once. Each column's colors in ``uns`` follow it (the module's rule); a
    column ``recolor`` names (by its name after the renames) takes the colors
    given."""
    columns = ShownColumns(target)
    rename = rename or {}
    removed = [name for name in remove if name in target.obs.columns]
    colors = _next_colors(columns, plans, removed, replace, rename, recolor)
    frames: list[tuple[Any, pd.DataFrame, dict[str, list[str] | None]]] = []
    for modality, owner in columns.frames():
        keys = columns.keys_in(modality)
        moved = {keys[old]: str(own_name(new, modality)) for old, new in rename.items() if old in keys}
        obs = owner.obs.copy(deep=False)
        if modality is None:
            obs = obs.drop(columns=removed)
        for plan in replace:
            if plan.name in keys:
                obs[keys[plan.name]] = plan.values if modality is None or plan.beside is None else plan.beside
        obs = obs.rename(columns=moved)
        held = {*keys, *(new for old, new in rename.items() if old in keys)}
        if modality is None:
            for plan in plans:
                obs[plan.name] = plan.values
            held |= {plan.name for plan in plans}
            # The colors of a modality's column are the modality's: none stay behind under the name the viewer shows.
            own = {colors_key(name): value if name in held else None for name, value in colors.items()}
        else:
            own = {colors_key(str(own_name(name, modality))): value for name, value in colors.items() if name in held}
        if modality is None or moved or own or any(plan.name in keys for plan in replace):
            frames.append((owner, obs, own))
    for owner, obs, own in frames:
        owner.obs = obs
        for key, value in own.items():
            if value is None:
                owner.uns.pop(key, None)
            else:
                owner.uns[key] = value


def rename_column_records(record: dict[str, Any], rename: Mapping[str, str]) -> None:
    """The records of ``uns['cellucid']`` (``record``) that name obs columns,
    with each column ``rename`` renames (old name to new) named by its new
    name, so the object's records name each column as the object holds it:
    the launch defaults' ``obsKeys`` (each in its place), each
    ``totalCounts`` record's ``field`` (an AnnData's one, a MuData's by
    modality), and the columns ``outlierQuantiles['fields']`` and ``pulled``
    keep a record of (each under its new name, its value as it is). The
    apply writes ``computed`` with the new names; ``history_applied`` is the
    log of each apply, what it wrote and what it renamed, kept as written. A
    record that names no renamed column is left as it is."""
    if not rename:
        return

    def named(name: Any) -> bool:
        return isinstance(name, str) and name in rename

    def by_column(value: Any) -> Any:
        """A mapping by column name, each column under its new name, in its place."""
        if not isinstance(value, Mapping) or not any(named(key) for key in value):
            return value
        return {rename.get(key, key): item for key, item in value.items()}

    def with_field(value: Any) -> Any:
        """A ``{field, over}`` record with its field renamed."""
        if not isinstance(value, Mapping) or not named(value.get("field")):
            return value
        return {**value, "field": rename[value["field"]]}

    defaults = record.get("defaults")
    if isinstance(defaults, Mapping):
        keys = defaults.get("obsKeys")
        texts = [keys] if isinstance(keys, str) else list(keys) if isinstance(keys, (list, tuple, np.ndarray)) else None
        if texts is not None and any(named(name) for name in texts):
            renamed = [rename.get(name, name) for name in texts]
            record["defaults"] = {**defaults, "obsKeys": renamed[0] if isinstance(keys, str) else renamed}
    quantiles = record.get("outlierQuantiles")
    if isinstance(quantiles, Mapping) and "fields" in quantiles:
        record["outlierQuantiles"] = {**quantiles, "fields": by_column(quantiles["fields"])}
    if "pulled" in record:
        record["pulled"] = by_column(record["pulled"])
    totals = record.get("totalCounts")
    if isinstance(totals, Mapping):
        # An AnnData's `{field, over}`, or a MuData's such record by modality.
        record["totalCounts"] = with_field(totals) if "field" in totals else {modality: with_field(each) for modality, each in totals.items()}
