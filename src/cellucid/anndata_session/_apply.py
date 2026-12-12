"""
Applying one step of a session to an AnnData or a MuData: the plan, then the change.

:func:`apply_cellucid_session_to_anndata` (and
:meth:`cellucid.CellucidSession.apply`) reads a session file, takes the step
asked for (by tracker, branch and step), checks that the object is the
dataset the session was saved on, and plans every change the step's state
holds as rows (:class:`ApplyPlan`, the history model's ``ApplyPlan``): one
per renamed column, renamed or merged category, deleted field, user-defined
field, gene set, highlight group, and presentation domain the step changed.
A dry run returns the plan; :meth:`ApplyPlan.apply` (or ``dry_run=False``)
writes the rows to write, all at once, and records what it did in
``uns['cellucid']['history_applied']`` (:class:`ApplyReport`).

The rules are the same in cellucid-python, cellucid-r and the web app's
"Save AnnData with this state…" (``app/history/exports/anndata-copy.js``),
compared with one shared expected plan (``history_golden.expected.json``,
``apply.sequence``):

- **Rows**, in domain order. ``computed``: one row an element of every
  computed result the step mounts (a column, an embedding, a neighbor graph,
  an ``uns`` record), written by its structure, never by its method
  (:mod:`._computed`); every row after it is planned against the object with
  those elements written. ``field-overlays``: renamed columns, then
  renamed categories, then deleted fields, then user-defined fields;
  ``gene-sets``: each set; ``highlights``: each group of every page;
  ``analysis``: one ``analysis-result`` row a Marker genes result of the
  step, written as scanpy's ``uns['rank_genes_groups']``
  (:mod:`._rank_genes_groups`), then the domain's presentation row; every
  other domain whose value at the step differs from the tracker's opening is
  one ``presentation`` row, not applied (filters, colors, views, the camera,
  the analyses' settings are how the data was shown, not the data).
- **Statuses**: ``write`` (the object lacks it), ``unchanged`` (the object
  holds exactly it already: applying again is a no-op, never a failure),
  ``replace`` (a column or gene set an earlier apply wrote, holding other
  values, with ``overwrite=True``), ``remove`` (an element by a grouping an
  earlier apply wrote, whose grouping column this apply changes:
  :func:`._computed.follow_labelings`), ``not-applied`` (with the reason: a
  column the person made is never replaced, a column or category the object
  lacks, a deletion, a presentation domain).
- **Provenance**: one record per apply that wrote something, appended to
  ``uns['cellucid']['history_applied']`` (JSON text: a list of the model's
  ``Provenance``): the session's SHA-256, the tracker, branch and step, when,
  the package and its version, the columns it owns (which a later apply
  replaces only with ``overwrite=True``), what it renamed, what it did not
  apply, the step's expression values (``expression``: its ``expression``
  value, ``{"normalize": bool, "log1p": bool, "target": {"rule", "sum",
  "cells"}}``, None when the session holds none), and, with
  ``keep_session=True``, the session file itself (base64), so the history
  can be rebuilt from the object. The expression values say what the person
  looked at the genes in (normalized to 10,000 counts per cell or to the
  median of the cells' totals -- the number used and the cells it was taken
  over --, log1p, both, or as stored); they are never applied: ``X``
  and the layers keep their values, and the ``expression`` domain is a
  ``presentation`` row like the others.
- **Gene sets** go to ``uns['cellucid']['gene_sets']`` by name (origin
  ``session``) and, one ``bool`` column each, to the frame of the gene axis
  the step's data mapping reads, where a computed gene-axis output of that
  matrix goes (:func:`._computed.mapped_gene_slot`, :func:`._computed._place`):
  ``var`` when it reads ``X`` or a layer, ``adata.raw.var`` when it reads
  ``raw`` (written in place), of the modality the mapping names in a MuData
  (``mdata.mod[modality]``; the global ``mdata.var`` is not written). The
  columns are named over every set of the step, in its order:
  ``cellucid_gene_set__<name>``, the highlight columns' rule, with ``_2``,
  ``_3``... on a clash (``gene_set_columns``). Only a set written or
  replaced gets its column, ``True`` on each row whose gene (as the mapping
  names genes) the set lists, a gene the dataset lacks left out and warned:
  a new column goes after the frame's columns, an earlier apply's
  (``replace``) is replaced in place, and a column of that name beside a set
  no apply wrote is the dataset's own, kept and warned. A mapping that reads
  no expression matrix has no genes to mark, and an object without the
  frame (no raw matrix, no such modality) has no place for them: the sets
  stay in ``uns`` only, warned. A set the step no longer holds has no row:
  its record and its column stay. ``expected.apply.*.var_columns`` pins the
  columns, on ``var_axis``. The plan's rows and the provenance's ``columns``
  (obs columns) are the same as without them.
- **Colors** go with the columns, as Scanpy keeps them
  (``uns['<column>_colors']``, :func:`._columns.write_columns`; a MuData's
  global ``uns``): a categorical user field written or replaced with the
  colors it is shown in, one ``#rrggbb`` a category in its order
  (:mod:`._colors`): in the view in focus at the step, the color the person
  or an agent gave a category (the ``colors`` value), else the color it
  opens with -- its ``palette`` (a field made from highlight pages takes its
  pages'), else Cellucid's own category colors by position; any other
  column written or replaced with none (the colors held under its name
  described another column); a renamed column's colors carried along; a
  relabeled categorical's kept, a merged category taking the color of the
  first category it was made from. A column the apply leaves as it is
  (``unchanged``, ``not-applied``) keeps its colors, but a column that came
  with the dataset and was recolored in the view in focus: one
  ``column-colors`` row each (domain ``colors``, before the domain's
  presentation row), written with the colors it is shown in
  (:func:`._colors.plan_column_colors`). The ``colors`` domain's
  presentation row stays ``not-applied`` (every other color is how the data
  was shown), its note saying so when colors went with a column
  (``COLORS_NOTE``). The web app's copy writes the same (``colorChanges``).
- **Computed results** written are recorded in
  ``uns['cellucid']['computed']`` (JSON text: a list of the model's
  ``AppliedComputed``, :func:`._computed.computed_applied`), each element
  by a labeling with that labeling. A column the apply renames is named by
  its new name in every record of ``uns['cellucid']`` that names columns
  (the launch defaults' ``obsKeys``, ``totalCounts``' ``field``,
  ``outlierQuantiles``' ``fields`` and ``pulled`` by column, ``computed``'s
  keys); ``history_applied`` is the log of each apply, kept as written. A key of the
  session's data mapping, or a column its state uses, that the session's own
  computed results present is the session's own: it is not asked of the
  object before the apply writes it. The Marker genes results written are
  recorded in ``uns['cellucid']['analyses']`` (JSON text: a list of the
  model's ``AppliedAnalysis``, :func:`._rank_genes_groups.analyses_applied`).
- **A save into a Zarr folder** from the web app records what it wrote in
  ``uns['cellucid']['in_place']``, a record of that folder: an apply that
  writes drops it from the object (its elements are the object's own once
  it is written anywhere). The row status ``remove`` is planned here only
  for an element by a grouping an earlier apply wrote whose column this
  apply replaces or relabels (above), whether or not the step mounts its
  result.
- **The dataset** is the session's: its id (``datasetId``) must be the one
  the object declares (``uns['cellucid']['id']``), or the one it was shown
  under when the viewer was given another (``dataset_id=``; a viewer's
  :meth:`~cellucid.jupyter.AnnDataViewer.apply_session_to_anndata` names the
  id it served the object under itself).
- **The priority-order column** ``obs['cellucid_original_position']`` (each
  row's original position in a file stored in priority order) is never
  written, renamed or replaced: a plan that would, or that renames another
  column onto it, is refused before anything is written, dry runs included.
"""

from __future__ import annotations

import base64
import copy
import hashlib
import json
import warnings
from collections.abc import Callable, Mapping
from dataclasses import dataclass, replace
from datetime import UTC, datetime
from functools import partial
from pathlib import Path
from typing import Any, cast

import numpy as np
import pandas as pd

from .. import _history_model as model
from .. import _history_rules as _rules
from .._anndata_files import is_mudata
from .._contracts import _require_dataset_id
from .._plural import plural
from ..data_mapping import (
    MODALITY_KEY,
    mapped_var_axis,
    mapped_var_count,
    require_mapping_matches_anndata,
    require_mapping_modality,
    resolve_gene_names,
)
from ..history import DOMAIN_NAMES, Step, Tracker
from ..session import CellucidSession, package_version
from ._cells import known_cells
from ._colors import COLORS_NOTE, focused_column_recolors, focused_recolors, plan_column_colors
from ._columns import rename_column_records, write_columns
from ._computed import (
    COMPUTED_DOMAIN,
    COMPUTED_KEY,
    _ComputedWrite,
    _Place,
    _place,
    computed_keys,
    computed_obs_columns,
    computed_obsm_entries,
    computed_presented,
    computed_rows,
    decide_computed,
    follow_labelings,
    mapped_gene_slot,
    mapping_without_computed,
    remove_computed,
    write_column,
    write_computed,
)
from ._fields import _plan_user_fields
from ._groupings import column_names_after, rename_groupings
from ._highlights import _plan_highlights, column_part, unique_column
from ._labels import _plan_labels
from ._mudata import MuDataSessionView
from ._obsm_fields import obsm_entries_of, parse_obsm_column_key
from ._primitives import (
    _require_bool,
    _require_exact_keys,
    _require_finite_number,
    _require_list,
    _require_text,
)
from ._rank_genes_groups import ANALYSES_KEY, ANALYSIS_DOMAIN, ANALYSIS_NOTE, plan_analyses
from ._records import _Candidate, _ColumnPlan
from ._schema import (
    CELLS_DOMAIN,
    COLORS_DOMAIN,
    EXPRESSION_DOMAIN,
    EXPRESSION_FIXED_SUM,
    EXPRESSION_KEYS,
    EXPRESSION_TARGET_KEYS,
    FIELD_OVERLAYS_DOMAIN,
    GENE_SET_KEYS,
    GENE_SETS_DOMAIN,
    GENE_SETS_KEYS,
    HIGHLIGHTS_DOMAIN,
    OVERLAY_KEYS,
    VIEWS_DOMAIN,
)

#: The ``uns['cellucid']`` key every apply appends its record to (JSON text).
HISTORY_APPLIED_KEY = "history_applied"
#: Where gene sets go (``uns['cellucid']['gene_sets']``), as a pull writes them.
GENE_SETS_KEY = "gene_sets"
#: What saves into a Zarr folder from the web app wrote (``uns['cellucid']['in_place']``): a record of that
#: folder, whose elements carry its marks. An object an apply writes is another, so it never carries it.
IN_PLACE_KEY = "in_place"
#: The domains an apply writes; every other domain is presentation.
DATA_DOMAINS = (CELLS_DOMAIN, COMPUTED_DOMAIN, FIELD_OVERLAYS_DOMAIN, GENE_SETS_DOMAIN, HIGHLIGHTS_DOMAIN)
#: The data domains every session's state holds a value of (a session from
#: before computations holds none of ``computed``: nothing was computed).
REQUIRED_DOMAINS = (CELLS_DOMAIN, FIELD_OVERLAYS_DOMAIN, GENE_SETS_DOMAIN, HIGHLIGHTS_DOMAIN)
#: The attributes a plan and a report keep beside their fields.
_CONTEXT = "_context"
_ADATA = "_adata"
#: Why a presentation domain is not applied.
PRESENTATION_NOTE = "Presentation: not applied to the object."
#: The start of every gene set's ``var`` column.
GENE_SET_PREFIX = "cellucid_gene_set__"
#: Why the gene sets an apply writes have no columns: the step's data mapping reads no genes (the web app's words).
GENE_SETS_UNS_ONLY_NOTE = (
    "The gene sets are kept in uns['cellucid']['gene_sets'] only: the data mapping reads no expression matrix, "
    "so they have no var columns."
)
#: Why an apply refuses a plan that would write, rename or replace the priority-order column.
ORIGINAL_POSITION_MESSAGE = (
    "obs['cellucid_original_position'] holds each row's original position in a file stored in priority order, "
    "so an apply never writes, renames or replaces it."
)


def owned_note(name: str, step: str) -> str:
    """Why a column or gene set an earlier apply wrote is not replaced without ``overwrite``."""
    return f'An earlier apply (step {step}) wrote "{name}" with other values; overwrite replaces it.'


def taken_set_note(name: str) -> str:
    return f'The object already has a gene set "{name}" that no session wrote; it is never replaced.'


def taken_column_note(name: str) -> str:
    return f'The object already has an obs column "{name}" that Cellucid did not write; it is never replaced.'


def gene_sets_without_place_note(reason: str) -> str:
    """Why the gene sets an apply writes have no columns: the object has no
    frame of the gene axis the step's data mapping reads (``reason``, what
    :func:`._computed._place` says of a column there)."""
    return f"The gene sets are kept in uns['cellucid']['gene_sets'] only: {reason}"


def own_var_column_note(name: str, column: str, slot: str = "var") -> str:
    """Why a gene set no apply wrote gets no column: one of that name in the frame ``slot`` is the dataset's own."""
    return f'The gene set "{name}" has no {slot} column: the {slot} column "{column}" is the dataset\'s own.'


def missing_genes_note(name: str, missing: list[str], slot: str = "var") -> str:
    """The genes a gene set names that the dataset lacks, left out of its column of ``slot`` (the first three)."""
    shown = ", ".join(missing[:3]) + (", …" if len(missing) > 3 else "")
    return (
        f'The gene set "{name}" names {len(missing)} {plural(len(missing), "gene")} the dataset does not have '
        f"({shown}), left out of its {slot} column."
    )


def steps_only_message() -> str:
    return (
        "This session was shared as its steps only, without the values they leave behind, so it cannot be "
        "applied to an object; replay it in Cellucid on its dataset instead."
    )


def _require_session(session: Any) -> CellucidSession:
    if isinstance(session, CellucidSession):
        return session
    if isinstance(session, str | Path):
        return CellucidSession(session)
    raise TypeError("session must be a CellucidSession or the path of a .cellucid-session file")


# ---------------------------------------------------------------------------
# The dataset the session was saved on


def declared_dataset_id(adata: Any) -> str | None:
    """The id an object declares (``uns['cellucid']['id']``; a MuData's
    global ``uns``), or None when it names none."""
    uns = getattr(adata, "uns", None)
    record = uns.get("cellucid") if isinstance(uns, Mapping) else None
    own_id = record.get("id") if isinstance(record, Mapping) else None
    return own_id if isinstance(own_id, str) and own_id else None


def _check_fingerprint(
    fingerprint: dict[str, Any], adata: Any, *, open_cells: int, shown_as: str | None, carried: Mapping[str, Any],
) -> Any:
    """Check the object against the session's dataset before anything is planned.

    Returns what the session is checked and planned against: ``adata``
    itself, or for a MuData the cells and the modality its data mapping
    names, as the viewer showed them (:class:`MuDataSessionView`). The order
    is the viewer's: the dataset's id (when the session names one: the id
    the object was shown under, ``shown_as``, when given -- a viewer given
    ``dataset_id=`` serves an object under that id, not the one it declares
    -- else the one the object declares in ``uns['cellucid']['id']``, when
    it declares one), the cell count, then the data mapping -- every key it
    names must exist on the object, but a key the session's own computed
    results present (``carried``, the file's ``manifest.computed``), which
    the apply writes -- and the gene count of the axis that mapping reads.
    """
    dataset_id = fingerprint["datasetId"]
    own_id = declared_dataset_id(adata)
    if dataset_id is not None and shown_as is not None and shown_as != dataset_id:
        raise ValueError(
            f"This session was saved on the dataset {dataset_id!r}, and this object was shown as {shown_as!r}. "
            "Apply it to the dataset it was saved on."
        )
    if dataset_id is not None and shown_as is None and own_id is not None and own_id != dataset_id:
        raise ValueError(
            f"This session was saved on the dataset {dataset_id!r}, and this object is {own_id!r} "
            "(uns['cellucid']['id']). Apply it to the dataset it was saved on; when it is that dataset, "
            f"shown under another id (dataset_id= when it was shown), name that id: dataset_id={dataset_id!r}."
        )
    if fingerprint["cellCount"] != open_cells:
        raise ValueError(
            f"This session was saved on {fingerprint['cellCount']} {plural(fingerprint['cellCount'], 'cell')}, "
            f"and this object has {open_cells}. Apply it to the dataset it was saved on."
        )
    mapping = mapping_without_computed(fingerprint["dataMapping"], carried)
    shown = adata
    if is_mudata(adata):
        require_mapping_modality(mapping, [str(name) for name in adata.mod])
        shown = MuDataSessionView(adata, mapping[MODALITY_KEY])
        mapping = {key: value for key, value in mapping.items() if key != MODALITY_KEY}
    require_mapping_matches_anndata(shown, mapping)
    expected_var_count = mapped_var_count(shown, mapping)
    if fingerprint["varCount"] != expected_var_count:
        axis = (
            "the raw matrix's genes" if mapping["expression"] == "raw"
            else "genes on a mapping without expression" if mapping["expression"] is None
            else "genes"
        )
        raise ValueError(
            f"This session was saved on a dataset of {fingerprint['varCount']} {plural(fingerprint['varCount'], 'gene')}, "
            f"and this object has {expected_var_count} {axis}. Apply it to the dataset it was saved on."
        )
    return shown


# The cell-order digest (``data/cell-order-digest.js``): MurmurHash3 (x86,
# 32-bit) arithmetic on uint64 arrays, each value kept to 32 bits.
_MASK32 = np.uint64(0xFFFFFFFF)
_SEEDS = (0x9E3779B1, 0x85EBCA6B)


def _mul(a: np.ndarray, b: int) -> np.ndarray:
    return (a * np.uint64(b)) & _MASK32


def _rotl(a: np.ndarray, r: int) -> np.ndarray:
    return ((a << np.uint64(r)) | (a >> np.uint64(32 - r))) & _MASK32


def _scramble(word: np.ndarray) -> np.ndarray:
    return _mul(_rotl(_mul(word, 0xCC9E2D51), 15), 0x1B873593)


def _step(h: np.ndarray, k: np.ndarray) -> np.ndarray:
    return (_mul(_rotl(h ^ k, 13), 5) + np.uint64(0xE6546B64)) & _MASK32


def _fmix(h: np.ndarray) -> np.ndarray:
    h = h ^ (h >> np.uint64(16))
    h = _mul(h, 0x85EBCA6B)
    h = h ^ (h >> np.uint64(13))
    h = _mul(h, 0xC2B2AE35)
    mixed: np.ndarray = h ^ (h >> np.uint64(16))
    return mixed


def _digest_of(positions: np.ndarray, words: list[np.ndarray]) -> str:
    """The digest of some cells, each by its original position and three
    scrambled words: two lanes a cell under the two seeds, summed modulo
    2^32, finished with the cell count."""
    cells = int(positions.size)
    scrambled = _scramble(positions.astype(np.uint64) & _MASK32)
    lanes = []
    for seed in _SEEDS:
        h = np.full(cells, seed, dtype=np.uint64)
        h = _step(h, scrambled)
        for word in words:
            h = _step(h, word)
        # The sum as a Python integer before it is masked: numpy 1 refuses a uint64 scalar and a Python int together.
        lanes.append(int(_fmix(h ^ np.uint64(16)).sum()) & 0xFFFFFFFF)
    low, high = lanes

    def fmix_one(value: int) -> int:
        return int(_fmix(np.array([value & 0xFFFFFFFF], dtype=np.uint64))[0])

    first = fmix_one(high ^ fmix_one(cells ^ 0x297A2D39))
    second = fmix_one(low ^ fmix_one(cells ^ 0x2C1B3C6D))
    return f"{first:08x}{second:08x}"


def cell_order_digest(values: np.ndarray, positions: np.ndarray | None = None) -> str:
    """The cell-order digest of some cells' stored embedding values
    (``data/cell-order-digest.js``): two MurmurHash3 lanes per cell over its
    original position and its float32 values on up to three axes, summed,
    finalized with the cell count; 16 lower-case hex digits.

    ``values`` is one row per cell, 1 to 3 columns; ``positions`` each row's
    original position (None: row ``i`` is position ``i``).
    """
    array = np.ascontiguousarray(values, dtype=np.float32)
    if array.ndim == 1:
        array = array[:, None]
    cells, width = array.shape
    if not 1 <= width <= 3:
        raise ValueError("A cell-order digest is taken over 1, 2 or 3 columns.")
    bits = array.view(np.uint32).astype(np.uint64)
    nan = (bits & 0x7F800000) == 0x7F800000
    bits = np.where(nan & ((bits & 0x007FFFFF) != 0), np.uint64(0x7FC00000), bits)
    zero = _scramble(np.zeros(cells, dtype=np.uint64))
    words = [_scramble(bits[:, axis]) if axis < width else zero for axis in range(3)]
    return _digest_of(np.arange(cells, dtype=np.uint64) if positions is None else np.asarray(positions, dtype=np.uint64), words)


def name_hashes(names: Any) -> np.ndarray:
    """The 32-bit hash of each obs name (``nameHash``): MurmurHash3 (x86,
    32-bit) of its UTF-8 bytes under seed 0 -- its 4-byte blocks read
    little-endian, a tail of 1 to 3 bytes, the byte length mixed in before
    the final mix. Names of one byte length are hashed together (barcodes
    are one such group)."""
    encoded = [str(name).encode("utf-8") for name in names]
    lengths = np.fromiter((len(item) for item in encoded), dtype=np.int64, count=len(encoded))
    out = np.zeros(len(encoded), dtype=np.uint64)
    for length in (int(value) for value in np.unique(lengths)):
        at = np.flatnonzero(lengths == length)
        data = np.frombuffer(b"".join(encoded[index] for index in at), dtype=np.uint8).reshape(at.size, length).astype(np.uint64)
        h = np.zeros(at.size, dtype=np.uint64)
        whole = length & ~3
        for start in range(0, whole, 4):
            block = data[:, start] | (data[:, start + 1] << np.uint64(8)) | (data[:, start + 2] << np.uint64(16)) | (data[:, start + 3] << np.uint64(24))
            h = _step(h, _scramble(block))
        if length & 3:
            k = np.zeros(at.size, dtype=np.uint64)
            for offset in range(length & 3):
                k |= data[:, whole + offset] << np.uint64(8 * offset)
            h = h ^ _scramble(k)
        out[at] = _fmix(h ^ np.uint64(length))
    return out


def cell_order_name_digest(names: Any, positions: np.ndarray | None = None) -> str:
    """The cell-order digest of some cells' obs names, as stored (the names
    basis: a session saved while the data mapping enabled no embedding the
    file stores): each cell's original position, its name's hash
    (:func:`name_hashes`) and two zero words.

    ``positions`` is each name's original position (None: name ``i`` is
    position ``i``)."""
    hashes = name_hashes(names)
    zero = np.zeros(hashes.size, dtype=np.uint64)
    at = np.arange(hashes.size, dtype=np.uint64) if positions is None else np.asarray(positions, dtype=np.uint64)
    if at.size != hashes.size:
        raise ValueError("A cell-order digest names one original position per cell.")
    return _digest_of(at, [_scramble(hashes), zero, zero])


def _check_cell_order(fingerprint: dict[str, Any], shown: Any, kept: np.ndarray | None) -> None:
    """The cell-order digest the session names, over the cells it was saved
    on: of the embedding it names when the object has that embedding, or of
    the cells' obs names when it names none (the names basis). A mismatch
    means the rows are other cells (or in another order), so every cell
    position the session holds would name the wrong cell."""
    order = fingerprint["cellOrder"]
    rows = None if kept is None else np.asarray(kept, dtype=np.int64)
    if order["embedding"] is None:
        names = np.asarray(shown.obs_names, dtype=object)
        digest = cell_order_name_digest(names if rows is None else names[rows], rows)
        if digest != order["digest"]:
            raise ValueError(
                f"This object's cells are not the cells the session was saved on, in the same order: the cell-order "
                f"digest of its obs names is {digest}, and the session's is {order['digest']}. Its cells are in "
                "another order, or its obs names differ from the file's (obs_names_make_unique() renames them): put "
                "the cells in their original order and their names back, or apply the session to the object as read."
            )
        return
    key = order["embedding"]["key"]
    columns = list(order["embedding"]["columns"])
    obsm = getattr(shown, "obsm", None)
    if obsm is None or key not in obsm:
        return
    values = np.asarray(obsm[key])
    if values.ndim != 2 or max(columns) >= values.shape[1]:
        return
    picked = values[:, columns] if rows is None else values[rows][:, columns]
    digest = cell_order_digest(picked, kept)
    if digest != order["digest"]:
        raise ValueError(
            f"This object's cells are not the cells the session was saved on, in the same order: the cell-order "
            f"digest of obsm[{key!r}] (columns {', '.join(map(str, columns))}) is {digest}, and the session's is "
            f"{order['digest']}. Put the cells in their original order, or apply the session to the object it was "
            "saved on."
        )


def required_fields(state: Mapping[str, Any]) -> dict[str, list[str]]:
    """The dataset fields a step's state uses (``collectRequiredFields``): every
    obs column and gene a view colors by or filters on, or a highlight group
    is bound to, by the key the dataset gives it; fields the session made
    itself are not listed (a field a person made, a column a computation
    made, a column of an ``obsm`` element a computation made: ``X_diffmap[1]``
    by the obsm column name rule). Sorted as JavaScript sorts text."""
    required: dict[str, set[str]] = {"obs": set(), "var": set()}

    def add(ref: Any) -> None:
        if isinstance(ref, Mapping) and isinstance(ref.get("key"), str) and ref.get("source") in required:
            required[ref["source"]].add(ref["key"])

    for domain in ("filters", "colors"):
        value = state.get(domain)
        for view in (value or {}).get("views", []) if isinstance(value, Mapping) else []:
            for entry in view or []:
                if isinstance(entry, Mapping):
                    add(entry.get("field"))
    active = state.get("active-field")
    for ref in (active or {}).get("views", []) if isinstance(active, Mapping) else []:
        add(ref)
    highlights = state.get("highlights")
    for page in (highlights or {}).get("pages", []) if isinstance(highlights, Mapping) else []:
        for group in page.get("groups", []):
            add(group.get("field"))

    def utf16(text: str) -> bytes:
        return text.encode("utf-16-be", "surrogatepass")

    computed = state.get(COMPUTED_DOMAIN)
    required["obs"] -= computed_keys(computed, "obs")
    computed_obsm = computed_obsm_entries(computed)
    required["obs"] = {key for key in required["obs"] if parse_obsm_column_key(key, computed_obsm) is None}
    return {source: sorted(keys, key=utf16) for source, keys in required.items()}


def _require_session_fields(shown: Any, requires: Mapping[str, list[str]], mapping: dict[str, Any], step: str) -> None:
    """Refuse an object that lacks a field the step uses, naming all of them.
    An obs field is held when the object's ``obs`` has it, or when it names a
    column of the object's ``obsm`` by the obsm column name rule
    (``X_pca[3]``, ``palantir_fate_probabilities[Beta]``:
    :mod:`._obsm_fields`), as the viewer lists one."""
    obs_keys = set(shown.obs.columns)
    entries = obsm_entries_of(shown.obsm)
    missing_obs = [key for key in requires["obs"] if key not in obs_keys and parse_obsm_column_key(key, entries) is None]
    missing_var: list[str] = []
    if requires["var"]:
        gene_names = set(resolve_gene_names(shown, mapping).names)
        missing_var = [key for key in requires["var"] if key not in gene_names]
    if not missing_obs and not missing_var:
        return
    parts: list[str] = []
    if missing_obs:
        parts.append(f"the obs {plural(len(missing_obs), 'column')} " + ", ".join(repr(key) for key in missing_obs))
    if missing_var:
        parts.append(f"the {plural(len(missing_var), 'gene')} " + ", ".join(repr(key) for key in missing_var))
    raise ValueError(f"The state at step {step} uses " + " and ".join(parts) + ", which this dataset does not have.")


def _read_gene_sets(value: Any) -> list[dict[str, Any]]:
    """The gene sets of a ``gene-sets`` value."""
    record = _require_exact_keys(value, GENE_SETS_KEYS, label="gene-sets value")
    sets: list[dict[str, Any]] = []
    for index, raw in enumerate(_require_list(record["sets"], label="gene-sets value sets")):
        label = f"gene-sets value sets[{index}]"
        entry = _require_exact_keys(raw, GENE_SET_KEYS, label=label)
        name = _require_text(entry["name"], label=f"{label}.name")
        if not isinstance(entry["description"], str):
            raise ValueError(f"This session's {label}.description must be a text.")
        genes = [
            _require_text(gene, label=f"{label}.genes[{position}]")
            for position, gene in enumerate(_require_list(entry["genes"], label=f"{label}.genes"))
        ]
        sets.append({"name": name, "description": entry["description"], "genes": genes})
    return sets


# ---------------------------------------------------------------------------
# What earlier applies wrote


def history_applied(adata: Any) -> list[dict[str, Any]]:
    """Every apply recorded on an object (``uns['cellucid']['history_applied']``),
    oldest first, each the model's ``Provenance`` as JSON: the session's
    SHA-256, the tracker, branch and step, ``applied_at``,
    ``cellucid_version``, ``package``, the ``columns`` it wrote, what it
    ``renamed`` and ``skipped``, the step's ``expression`` values
    (``{"normalize": bool, "log1p": bool, "target": {...}}``: what the person looked at the
    genes in, recorded and never applied; None when the session holds none)
    and the kept ``session`` (or None)."""
    uns = getattr(adata, "uns", None)
    if not isinstance(uns, Mapping):
        raise TypeError("adata.uns must be a dictionary")
    record = uns.get("cellucid")
    if record is None:
        return []
    if not isinstance(record, Mapping):
        raise TypeError("adata.uns['cellucid'] must be a dictionary if present")
    text = record.get(HISTORY_APPLIED_KEY)
    if text is None:
        return []
    if not isinstance(text, str):
        raise ValueError("adata.uns['cellucid']['history_applied'] must be JSON text (a list of apply records).")
    try:
        entries = json.loads(text)
    except ValueError as error:
        raise ValueError("adata.uns['cellucid']['history_applied'] is not JSON.") from error
    if not isinstance(entries, list):
        raise ValueError("adata.uns['cellucid']['history_applied'] must be a list of apply records.")
    for index, entry in enumerate(entries):
        try:
            _rules.check_record("Provenance", entry, f"history_applied[{index}]")
        except _rules.HistoryModelError as error:
            raise ValueError(f"adata.uns['cellucid']['history_applied'] is not as an apply writes it: {error}.") from error
    return entries


def _same_column(existing: pd.Series, planned: pd.Series) -> bool:
    """Whether the object's column holds the planned one. Numbers are the
    same at any width of one kind (``_history_rules.same_numbers``): an R
    object holds every float as a double, so what an R apply wrote of a
    float32 value reads back as that value, and the web app's and
    cellucid-r's applies compare it so too."""
    held, want = existing.reset_index(drop=True), planned.reset_index(drop=True)
    if isinstance(held.dtype, np.dtype) and isinstance(want.dtype, np.dtype) and {held.dtype.kind, want.dtype.kind} <= set("fiu"):
        return _rules.same_numbers(held.to_numpy(), want.to_numpy())
    return bool(held.equals(want))


# ---------------------------------------------------------------------------
# The plan


@dataclass(frozen=True)
class _VarColumn:
    """One gene set's ``bool`` column of the frame of the gene axis its data mapping reads."""

    name: str
    values: np.ndarray


@dataclass(frozen=True)
class _GeneSetColumns:
    """The gene sets' columns of a plan: the frame they go to (``slot``,
    ``var`` or ``raw.var``, of ``modality`` in a MuData; None when they go
    nowhere), the columns, and what was left out of them (``notes``, warned
    when written)."""

    slot: str | None
    modality: str | None
    columns: list[_VarColumn]
    notes: list[str]


@dataclass(frozen=True)
class _Writes:
    """What applying a plan writes: obs columns (added, replaced, rebuilt with
    renamed categories, renamed), gene sets, and their columns on the gene
    axis the step's data mapping reads (``gene_set_columns``)."""

    columns: list[_ColumnPlan]
    replaced: list[_ColumnPlan]
    rename: dict[str, str]
    gene_sets: dict[str, dict[str, Any]]
    renamed: list[dict[str, Any]]
    gene_set_columns: _GeneSetColumns
    #: The dataset columns recolored, by their name after the renames, to the
    #: colors each is shown in (:func:`._colors.plan_column_colors`).
    recolor: dict[str, tuple[str, ...]]
    #: The computed elements written or replaced, each on the object's rows,
    #: those taken off it, and what ``uns['cellucid']['computed']`` becomes
    #: (None: as it is).
    computed: list[_ComputedWrite]
    computed_removes: list[_ComputedWrite]
    computed_record: str | None
    #: The Marker genes results written or replaced as scanpy keeps them, by
    #: ``uns`` key, and what ``uns['cellucid']['analyses']`` becomes (None: as it is).
    analyses: dict[str, dict[str, Any]]
    analyses_record: str | None
    #: Each name a record may give a column that names another column once the apply is made, to that name
    #: (:func:`._groupings.column_names_after`): what scanpy's records are renamed by.
    grouping_names: dict[str, str]


@dataclass(frozen=True)
class ApplyPlan(model.ApplyPlan):
    """What applying one step to an object would change, written nowhere yet.

    Every field of the history model's ``ApplyPlan`` (``session_sha256``,
    ``tracker``, ``branch``, ``step``, ``requires``, ``rows``); ``table`` is
    the rows as a DataFrame; :meth:`apply` writes them into the object the
    plan was made for.
    """

    @property
    def table(self) -> pd.DataFrame:
        """One row per change (``kind``, ``domain``, ``name``, ``column``,
        ``from``, ``cells``, ``status``, ``note``), in domain order."""
        return pd.DataFrame(
            [[row.kind, row.domain, row.name, row.column, list(row.from_), row.cells, row.status, row.note] for row in self.rows],
            columns=["kind", "domain", "name", "column", "from", "cells", "status", "note"],
        )

    @property
    def writes_anything(self) -> bool:
        """Whether applying it would write anything (a row to write, replace or remove)."""
        return any(row.status in ("write", "replace", "remove") for row in self.rows)

    def apply(self) -> ApplyReport:
        """Write the plan into the object it was made for, all at once, and
        record it in ``uns['cellucid']['history_applied']``.

        The plan is made again first: an object changed since (another apply,
        a column added) is refused rather than half-written.
        """
        context = cast(_PlanContext, getattr(self, _CONTEXT))
        again = _plan(context.session, context.adata, tracker=context.tracker, branch=context.branch, step=context.step,
                      overwrite=context.overwrite, keep_session=False, shown_as=context.shown_as)
        if again.rows != self.rows:
            raise ValueError("The object changed since this plan was made; make the plan again (dry_run=True) and apply that.")
        object.__setattr__(again, _CONTEXT, replace(cast(_PlanContext, getattr(again, _CONTEXT)), kept=context.kept))
        return _write(again)

    def __repr__(self) -> str:
        counts = {status: sum(1 for row in self.rows if row.status == status) for status in model.APPLY_ROW_STATUSES}
        summary = ", ".join(f"{count} {status}" for status, count in counts.items() if count)
        return f"ApplyPlan(step {self.step} of branch {self.branch} of tracker {self.tracker}: {summary or 'no change'})"


@dataclass(frozen=True)
class ApplyReport(model.ApplyReport):
    """What an apply did: its plan, whether it wrote anything (``applied``),
    and the record it wrote (``provenance``, None when nothing was written).
    ``adata`` is the object it was applied to."""

    @property
    def adata(self) -> Any:
        return getattr(self, _ADATA)


@dataclass(frozen=True)
class _PlanContext:
    session: CellucidSession
    adata: Any
    tracker: str | None
    branch: str | None
    step: str | None
    overwrite: bool
    # The id the object was shown under (``dataset_id``), None: the one it declares.
    shown_as: str | None
    # The session file's bytes, read once when the plan is made with
    # keep_session (so the file may go before the plan is applied).
    kept: bytes | None
    writes: _Writes
    # The step's expression values (the provenance's ``expression``).
    expression: dict[str, bool] | None


def _choose(session: CellucidSession, *, tracker: str | None, branch: str | None, step: str | None) -> tuple[Tracker, str, Step]:
    """The tracker, branch and step an apply takes: the step asked for (on the
    branch asked for, when both are), a branch's tip, or the tracker's head
    on its active branch."""
    found = session.tracker(tracker)
    if step is not None:
        chosen = found.step(step)
        if branch is None:
            return found, chosen.branch, chosen
        on = found.branch(branch)
        if chosen.id not in {item.id for item in on.path}:
            raise ValueError(
                f'Step {chosen.id} is not on the branch "{on.name}" (its path runs from the root to step {on.tip}); '
                f'it was made on "{found.branch(chosen.branch).name}".'
            )
        return found, on.id, chosen
    if branch is not None:
        on = found.branch(branch)
        return found, on.id, found.step(on.tip)
    return found, found.active_branch, found.step(found.head_id)


def _row(kind: str, domain: str, name: str, status: str, *, column: str | None = None, from_: list[str] | None = None,
         cells: int | None = None, note: str | None = None) -> dict[str, Any]:
    return {"kind": kind, "domain": domain, "name": name, "column": column, "from": list(from_ or []), "cells": cells,
            "status": status, "note": note}


def _session_bytes(session: CellucidSession) -> bytes:
    """The session file's bytes, which must still be the file that was read."""
    data = session.path.read_bytes()
    if hashlib.sha256(data).hexdigest() != session.sha256:
        raise ValueError(f"{session.path.name} changed since it was read; read it again and make the plan again.")
    return data


def renamed_columns(overlays: Mapping[str, Any]) -> dict[str, str]:
    """The obs columns a step's field overlays rename, each to its new name."""
    entries = overlays.get("renamedFields")
    return {
        entry["key"]: entry["name"] for entry in (entries if isinstance(entries, list) else [])
        if isinstance(entry, Mapping) and entry.get("source") == "obs" and isinstance(entry.get("key"), str)
        and isinstance(entry.get("name"), str) and entry["name"] != entry["key"]
    }


def _plan(
    session: CellucidSession,
    adata: Any,
    *,
    tracker: str | None,
    branch: str | None,
    step: str | None,
    overwrite: bool,
    keep_session: bool,
    shown_as: str | None,
) -> ApplyPlan:
    """Check the object and plan every row, writing nothing."""
    if session.scope.content == "steps":
        raise ValueError(steps_only_message())
    chosen_tracker, branch_id, chosen = _choose(session, tracker=tracker, branch=branch, step=step)
    if not hasattr(adata, "obs") or not hasattr(adata, "var") or not hasattr(adata, "uns"):
        raise TypeError("adata must be an AnnData-compatible object")
    if type(getattr(adata, "isbacked", None)) is not bool:
        raise TypeError("adata.isbacked must be exactly True or False")

    # An AnnData read from a file in priority order holds its cells in the
    # stored order; a session names cells in their original order.
    from ..prepare_data._priority import stored_order_of

    stored = stored_order_of(adata)
    if stored.notice is not None:
        warnings.warn(stored.notice, UserWarning, stacklevel=4)
    if stored.positions is not None:
        raise ValueError(
            "adata holds its cells in a Cellucid-ready file's stored order (uns['cellucid']['priority']), "
            "and a session names cells in their original order. Put them back first: "
            "adata = cellucid.restore_original_order(adata)."
        )
    n_obs = int(adata.n_obs)
    saved_on = session.cells
    open_cells = n_obs
    kept = None
    if saved_on is not None:
        if n_obs != saved_on["spec"]["nObs"]:
            raise ValueError(
                f"This session was saved on {saved_on['spec']['k']} of {saved_on['spec']['nObs']} "
                f"{plural(saved_on['spec']['nObs'], 'cell')}, and this object has {n_obs}. Apply it to the dataset it was saved on."
            )
        kept = saved_on["kept"]
        open_cells = int(kept.size)
    fingerprint = session.dataset_fingerprint
    shown = _check_fingerprint(fingerprint, adata, open_cells=open_cells, shown_as=shown_as, carried=session.manifest["computed"])
    _check_cell_order(fingerprint, shown, kept)
    mapping = {key: value for key, value in fingerprint["dataMapping"].items() if key != MODALITY_KEY}
    raw = chosen_tracker._raw_state(chosen.id)
    root = chosen_tracker._hashes(chosen_tracker.root_id)
    hashes = chosen_tracker._hashes(chosen.id)
    for domain in REQUIRED_DOMAINS:
        if domain not in raw:
            raise ValueError(f"This session's state at step {chosen.id} holds no {domain} value.")
    plain = chosen.state()
    requires = required_fields(plain)
    _require_session_fields(shown, requires, mapping, chosen.id)

    applied = history_applied(adata)
    # The columns earlier applies wrote, by the name each has now (a later apply's renames followed), and the step of each.
    owners: dict[str, str] = {}
    for record in applied:
        for entry in record["renamed"]:
            if entry["kind"] == "column" and entry["from"] in owners:
                owners[entry["to"]] = owners.pop(entry["from"])
        for column in record["columns"]:
            owners[column] = record["step"]
    earlier_renames = [entry for record in applied for entry in record["renamed"]]

    known = known_cells(saved_on=saved_on, cells_value=raw[CELLS_DOMAIN], shown=shown, n_obs=n_obs, step=chosen.id)
    overlays = _require_exact_keys(raw[FIELD_OVERLAYS_DOMAIN], OVERLAY_KEYS, label="field-overlays value")
    # The computed elements first: everything after is planned against the object with their obs columns written.
    decided = decide_computed(raw.get(COMPUTED_DOMAIN), adata, session.computed, overwrite=overwrite, renamed=renamed_columns(overlays))
    computed_obs = computed_obs_columns(decided)
    planned = adata if not computed_obs else _WithObs(adata, computed_obs)
    modality_columns = set(map(str, shown.obs.columns)) - set(map(str, adata.obs.columns))
    labels = _plan_labels(overlays, planned.obs, modality_columns=modality_columns, earlier=earlier_renames)
    # An element by a labeling's categories is held to the column as the labels plan leaves it, the object's record's
    # too (``followers``: those of no result the step decides).
    followers = follow_labelings(decided, adata, planned.obs, labels, earlier_renames)
    # The name each column a record names has once the apply is made: what scanpy's records are held to.
    names = column_names_after([str(name) for name in planned.obs.columns], labels.rename, earlier_renames)
    computed = computed_rows(decided if followers is None else [*decided, followers], adata, names)
    # The data mapping at the step: the matrix a Marker genes result of the mapped matrix read, and its genes' names.
    at_step = plain.get("mapping")
    step_mapping: Mapping[str, Any] = at_step if isinstance(at_step, Mapping) else fingerprint["dataMapping"]
    # The Marker genes results, as scanpy keeps them, under keys past the uns elements the computed results write.
    analyses = plan_analyses(
        plain.get(ANALYSIS_DOMAIN), adata, overwrite=overwrite, matrix=step_mapping.get("expression") or "X",
        taken=[write.key for write in computed.writes if write.slot == "uns" and write.modality is None],
        id_of=partial(_gene_ids, adata, step_mapping),
        names=names,
    )
    present_after = (set(map(str, planned.obs.columns)) - set(labels.rename)) | set(labels.rename.values())

    columns: list[_ColumnPlan] = []

    def settle(candidate: _Candidate) -> dict[str, Any]:
        """A column's row: written, already there, replaced, or why not."""
        name = candidate.name
        if candidate.values is None:
            return _row(candidate.kind, candidate.domain, name, "not-applied", cells=candidate.cells, note=candidate.note)
        if name not in present_after:
            columns.append(_ColumnPlan(name=name, values=candidate.values, metadata=candidate.metadata, colors=candidate.colors))
            return _row(candidate.kind, candidate.domain, name, "write", cells=candidate.cells)
        existing_name = next((old for old, new in labels.rename.items() if new == name), name)
        existing = planned.obs[existing_name]
        if name not in owners:
            return _row(candidate.kind, candidate.domain, name, "not-applied", cells=candidate.cells, note=taken_column_note(name))
        if _same_column(existing, candidate.values):
            return _row(candidate.kind, candidate.domain, name, "unchanged", cells=candidate.cells)
        if overwrite:
            columns.append(_ColumnPlan(name=name, values=candidate.values, metadata=candidate.metadata, colors=candidate.colors))
            return _row(candidate.kind, candidate.domain, name, "replace", cells=candidate.cells,
                        note=f"Written by an earlier apply (step {owners[name]}); replaced.")
        return _row(candidate.kind, candidate.domain, name, "not-applied", cells=candidate.cells, note=owned_note(name, owners[name]))

    recolors = focused_recolors(raw.get(COLORS_DOMAIN), raw.get(VIEWS_DOMAIN))
    fields = _plan_user_fields(overlays["userFields"], _with_computed(shown, decided, adata), mapping=mapping, known=known, recolors=recolors)
    field_rows = [settle(candidate) for candidate in fields]
    # Whether a field written or replaced took colors the step's colors value gave it.
    recolored_written = any(
        row["status"] in ("write", "replace") and recolors.get((candidate.metadata["source"], candidate.metadata["field_id"]))
        for candidate, row in zip(fields, field_rows, strict=True)
    )
    step_sets = _read_gene_sets(raw[GENE_SETS_DOMAIN])
    gene_set_rows, gene_sets = _plan_gene_sets(step_sets, adata, session, overwrite=overwrite)
    gene_set_columns = _plan_gene_set_columns(step_sets, gene_set_rows, gene_sets, adata=adata, mapping=step_mapping)
    highlight_rows = [settle(candidate) for candidate in _plan_highlights(raw[HIGHLIGHTS_DOMAIN], n_obs=n_obs, index=adata.obs_names, known=known)]
    _refuse_original_position(columns, labels.replaced, labels.rename)
    column_colors = plan_column_colors(
        focused_column_recolors(raw.get(COLORS_DOMAIN), raw.get(VIEWS_DOMAIN)), planned,
        replaced=labels.replaced, rename=labels.rename,
        earlier_names={entry["from"]: entry["to"] for entry in earlier_renames if entry["kind"] == "column"},
        modality_columns=modality_columns,
    )
    # Whether any colors went with a column: a field's, or a recolored dataset column's.
    colors_went = recolored_written or any(row["status"] != "not-applied" for row in column_colors.rows)
    # Whether a Marker genes result went as scanpy keeps it.
    analyses_went = any(row["status"] != "not-applied" for row in analyses.rows)
    presentation = {
        domain: _row("presentation", domain, DOMAIN_NAMES[domain], "not-applied",
                     note=COLORS_NOTE if domain == COLORS_DOMAIN and colors_went
                     else ANALYSIS_NOTE if domain == ANALYSIS_DOMAIN and analyses_went else PRESENTATION_NOTE)
        for domain in model.DOMAINS
        if domain not in DATA_DOMAINS and hashes.get(domain) != root.get(domain)
    }
    by_domain: dict[str, list[dict[str, Any]]] = {
        COMPUTED_DOMAIN: computed.rows,
        FIELD_OVERLAYS_DOMAIN: [*labels.rows, *field_rows],
        GENE_SETS_DOMAIN: gene_set_rows,
        HIGHLIGHTS_DOMAIN: highlight_rows,
    }
    if column_colors.rows:
        by_domain[COLORS_DOMAIN] = [*column_colors.rows, *([presentation[COLORS_DOMAIN]] if COLORS_DOMAIN in presentation else [])]
    if analyses.rows:
        by_domain[ANALYSIS_DOMAIN] = [*analyses.rows, *([presentation[ANALYSIS_DOMAIN]] if ANALYSIS_DOMAIN in presentation else [])]
    rows = [row for domain in model.DOMAINS for row in by_domain.get(domain, [presentation[domain]] if domain in presentation else [])]
    plan = ApplyPlan(
        session_sha256=session.sha256,
        tracker=chosen_tracker.id,
        branch=branch_id,
        step=chosen.id,
        requires=model.Requires(obs=tuple(requires["obs"]), var=tuple(requires["var"])),
        rows=tuple(model.build("ApplyPlanRow", row) for row in rows),
    )
    writes = _Writes(
        columns=columns, replaced=labels.replaced, rename=labels.rename, gene_sets=gene_sets, renamed=labels.renamed,
        gene_set_columns=gene_set_columns, recolor=column_colors.recolor, computed=computed.writes, computed_removes=computed.removes,
        computed_record=computed.record,
        analyses=analyses.uns, analyses_record=analyses.record, grouping_names=names,
    )
    object.__setattr__(plan, _CONTEXT, _PlanContext(
        session=session, adata=adata, tracker=tracker, branch=branch, step=step, overwrite=overwrite, shown_as=shown_as,
        kept=_session_bytes(session) if keep_session else None, writes=writes,
        expression=_expression_values(raw.get(EXPRESSION_DOMAIN), chosen.id),
    ))
    return plan


def _gene_ids(adata: Any, mapping: Mapping[str, Any], matrix: str) -> Callable[[str], str]:
    """A gene's ``var`` index name from the name a result of ``matrix``
    holds: for the matrix the step's data mapping reads, its genes as the
    mapping names them (a ``var`` column, or the index) on that matrix's
    axis (``raw.var`` for the raw matrix; a MuData's modality the mapping
    names); a result of another matrix holds the index names themselves."""
    if matrix != mapping.get("expression"):
        return str
    shown = MuDataSessionView(adata, mapping[MODALITY_KEY]) if is_mudata(adata) else adata
    reads = {key: value for key, value in mapping.items() if key != MODALITY_KEY}
    names = resolve_gene_names(shown, reads).names
    ids = {name: str(index) for name, index in zip(names, mapped_var_axis(shown, reads).index, strict=True)}
    return lambda name: ids.get(name, name)


def _with_computed(shown: Any, decided: list[Any], adata: Any) -> Any:
    """The object as the viewer showed it (``shown``) once the step's computed
    ``obs`` columns and ``obsm`` elements are written, by the names the viewer
    gives them (:func:`._computed.computed_presented`): what a person's copy
    of a field reads, a computed one too, as the viewer's copy reads the
    field it shows."""
    obs, obsm = computed_presented(decided, adata)
    return shown if not obs and not obsm else _WithObs(shown, obs, obsm=obsm)


class _WithObs:
    """An object as it is once the computed ``obs`` columns of a plan are
    written (a column of the same key replaced in its place, a new one after
    the rest), and its computed ``obsm`` elements beside its own when given:
    what the labels, fields and colors of the step are planned against.
    Everything else is the object's own."""

    def __init__(self, target: Any, columns: Mapping[str, pd.Series], *, obsm: Mapping[str, Any] | None = None) -> None:
        obs = target.obs.copy(deep=False)
        for key, column in columns.items():
            obs[key] = column.array if isinstance(column.dtype, pd.api.extensions.ExtensionDtype) else column.to_numpy()
        self._target = target
        self.obs = obs
        if obsm:
            self.obsm = {**dict(target.obsm.items()), **obsm}

    def __getattr__(self, name: str) -> Any:
        return getattr(self._target, name)


def _expression_values(value: Any, step: str) -> dict[str, Any] | None:
    """The expression values a step's state holds, as the provenance records
    them (the model's ``ExpressionValues``): ``{"normalize", "log1p",
    "target"}``, the target ``{"rule", "sum", "cells"}`` (exactly the fixed
    10,000 with no cells, or a median above 0 taken over a whole number of
    cells from 1), or None when the session holds no ``expression`` value."""
    if value is None:
        return None
    label = f"expression value at step {step}"
    record = _require_exact_keys(value, EXPRESSION_KEYS, label=label)
    switches = {key: _require_bool(record[key], label=f"{label}'s {key}") for key in ("normalize", "log1p")}
    return {**switches, "target": _expression_target(record["target"], label=f"{label}'s target")}


def _expression_target(value: Any, *, label: str) -> dict[str, Any]:
    """An expression value's target, checked: the fixed one, or a median."""
    target = _require_exact_keys(value, EXPRESSION_TARGET_KEYS, label=label)
    rule, total, cells = target["rule"], target["sum"], target["cells"]
    if rule == "fixed":
        if isinstance(total, bool) or total != EXPRESSION_FIXED_SUM or cells is not None:
            raise ValueError(f"This session's {label} is fixed: a sum of {EXPRESSION_FIXED_SUM:,} and no cells.")
    elif rule == "median":
        if _require_finite_number(total, label=f"{label}'s sum") <= 0:
            raise ValueError(f"This session's {label}'s sum must be above 0.")
        if isinstance(cells, bool) or not isinstance(cells, int) or cells < 1:
            raise ValueError(f"This session's {label}'s cells must be a whole number from 1.")
    else:
        raise ValueError(f"This session's {label}'s rule must be \"fixed\" or \"median\".")
    return {"rule": rule, "sum": total, "cells": cells}


def _plan_gene_sets(
    sets: list[dict[str, Any]], adata: Any, session: CellucidSession, *, overwrite: bool,
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """A row per gene set of the step, and the entries to write."""
    record = adata.uns.get("cellucid")
    current = record.get(GENE_SETS_KEY) if isinstance(record, Mapping) else None
    if current is not None and not isinstance(current, Mapping):
        raise TypeError("adata.uns['cellucid']['gene_sets'] must be a dictionary if present")
    current = current or {}
    rows: list[dict[str, Any]] = []
    writes: dict[str, dict[str, Any]] = {}
    for entry in sets:
        name = entry["name"]
        written = {"genes": list(entry["genes"]), "description": entry["description"], "origin": "session",
                   "pulled_from": session.path.name, "id": name}
        held = current.get(name)
        if held is None:
            writes[name] = written
            rows.append(_row("gene-set", GENE_SETS_DOMAIN, name, "write"))
            continue
        same = isinstance(held, Mapping) and list(held.get("genes", [])) == written["genes"] and held.get("description") == written["description"]
        owned = isinstance(held, Mapping) and held.get("origin") == "session"
        if same:
            rows.append(_row("gene-set", GENE_SETS_DOMAIN, name, "unchanged"))
        elif not owned:
            rows.append(_row("gene-set", GENE_SETS_DOMAIN, name, "not-applied", note=taken_set_note(name)))
        elif overwrite:
            writes[name] = written
            rows.append(_row("gene-set", GENE_SETS_DOMAIN, name, "replace", note="Written by an earlier apply; replaced."))
        else:
            rows.append(_row("gene-set", GENE_SETS_DOMAIN, name, "not-applied",
                             note=f'An earlier apply wrote the gene set "{name}" with other genes; overwrite replaces it.'))
    return rows, writes


def gene_set_columns(names: list[str]) -> dict[str, str]:
    """Each gene set's ``var`` column, by name: ``cellucid_gene_set__<name>``
    (the highlight columns' rule, ``column_part``: each run
    of characters other than ASCII letters and digits one underscore, none at
    either end; ``gene_set`` when nothing is left), ``_2``, ``_3``... on a
    clash. Every set of the step is named, in its order, so a set's column is
    the same whichever of them an apply writes."""
    taken: set[str] = set()
    return {name: unique_column(f"{GENE_SET_PREFIX}{column_part(name, 'gene_set')}", taken) for name in names}


def _plan_gene_set_columns(
    sets: list[dict[str, Any]],
    rows: list[dict[str, Any]],
    writes: dict[str, dict[str, Any]],
    *,
    adata: Any,
    mapping: Mapping[str, Any],
) -> _GeneSetColumns:
    """The column of each gene set an apply writes or replaces, the frame it
    goes to, and what is left out of them.

    The columns go to the frame of the gene axis the step's data ``mapping``
    reads, placed as a computed gene-axis output of that matrix is
    (:func:`._computed.mapped_gene_slot`, :func:`._computed._place`): ``var``
    for ``X`` or a layer, the raw matrix's ``var`` for ``raw``, of the
    modality the mapping names in a MuData. A mapping that reads no
    expression matrix, or an object without that frame, has none, and the
    sets stay in ``uns`` only. A column of a set written (no apply wrote it
    before) whose name the frame holds already is the dataset's own and is
    not written; a set replaced replaces its column. ``True`` on each row
    whose gene, as the mapping names genes, the set lists; a gene the
    dataset lacks is left out.
    """
    slot = mapped_gene_slot(mapping)
    modality = mapping.get(MODALITY_KEY) if is_mudata(adata) else None
    if not writes:
        return _GeneSetColumns(slot=None, modality=None, columns=[], notes=[])
    if slot is None:
        return _GeneSetColumns(slot=None, modality=None, columns=[], notes=[GENE_SETS_UNS_ONLY_NOTE])
    column_of = gene_set_columns([entry["name"] for entry in sets])
    place = _place(adata, slot, next(iter(column_of.values())), modality)
    if not isinstance(place, _Place):
        return _GeneSetColumns(slot=None, modality=None, columns=[], notes=[gene_sets_without_place_note(place)])
    shown = MuDataSessionView(adata, modality) if modality is not None else adata
    names = resolve_gene_names(shown, {key: value for key, value in mapping.items() if key != MODALITY_KEY}).names
    row_of = {gene: position for position, gene in enumerate(names)}
    held = set(place.keys())
    status = {row["name"]: row["status"] for row in rows}
    columns: list[_VarColumn] = []
    notes: list[str] = []
    for name, entry in writes.items():
        column = column_of[name]
        if column in held and status[name] != "replace":
            notes.append(own_var_column_note(name, column, slot))
            continue
        values = np.zeros(len(names), dtype=bool)
        missing: list[str] = []
        for gene in entry["genes"]:
            position = row_of.get(gene)
            if position is None:
                missing.append(gene)
            else:
                values[position] = True
        if missing:
            notes.append(missing_genes_note(name, missing, slot))
        columns.append(_VarColumn(name=column, values=values))
    return _GeneSetColumns(slot=slot, modality=modality, columns=columns, notes=notes)


def _refuse_original_position(columns: list[_ColumnPlan], replaced: list[_ColumnPlan], rename: Mapping[str, str]) -> None:
    """Refuse a plan that would write, replace or rename
    ``obs['cellucid_original_position']`` (or rename a column onto it): the
    column a file stored in priority order keeps each row's original position
    in (:func:`~cellucid.restore_original_order` reads and drops it)."""
    from ..prepare_data._priority import ORIGINAL_POSITION_COLUMN

    touched = {plan.name for plan in (*columns, *replaced)} | set(rename) | set(rename.values())
    if ORIGINAL_POSITION_COLUMN in touched:
        raise ValueError(ORIGINAL_POSITION_MESSAGE)


def _iso_now() -> str:
    now = datetime.now(UTC)
    return now.strftime("%Y-%m-%dT%H:%M:%S.") + f"{now.microsecond // 1000:03d}Z"


def _write(plan: ApplyPlan) -> ApplyReport:
    """Write a plan made just now: the computed elements, every obs column at
    once, the gene sets' ``var`` columns, then ``uns``; then warn what the
    ``var`` columns left out."""
    context = cast(_PlanContext, getattr(plan, _CONTEXT))
    target = context.adata
    if not plan.writes_anything:
        report = ApplyReport(plan=plan, applied=False, provenance=None)
        object.__setattr__(report, _ADATA, target)
        return report
    writes = context.writes
    provenance = {
        "session_sha256": plan.session_sha256,
        "tracker": plan.tracker,
        "branch": plan.branch,
        "step": plan.step,
        "applied_at": _iso_now(),
        "cellucid_version": package_version(),
        "package": "python",
        "columns": [row.name for row in plan.rows if row.kind in ("user-field", "highlight") and row.status in ("write", "replace")],
        "renamed": copy.deepcopy(writes.renamed),
        "skipped": [{"kind": row.kind, "name": row.name, "note": row.note or ""} for row in plan.rows if row.status == "not-applied"],
        "expression": None if context.expression is None else dict(context.expression),
        "session": None if context.kept is None else base64.b64encode(context.kept).decode("ascii"),
    }
    _rules.check_record("Provenance", provenance, "provenance")
    uns = target.uns
    existing = uns.get("cellucid")
    record = copy.deepcopy(dict(existing)) if isinstance(existing, Mapping) else {}
    record.pop(IN_PLACE_KEY, None)
    # The records that name obs columns name each column the apply renames by its new name, as the object holds it.
    rename_column_records(record, writes.rename)
    if writes.gene_sets:
        sets = dict(record.get(GENE_SETS_KEY) or {})
        sets.update(writes.gene_sets)
        record[GENE_SETS_KEY] = sets
    entries = history_applied(target)
    record[HISTORY_APPLIED_KEY] = json.dumps([*entries, provenance], ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    if writes.computed_record is not None:
        record[COMPUTED_KEY] = writes.computed_record
    if writes.analyses_record is not None:
        record[ANALYSES_KEY] = writes.analyses_record
    # The computed elements first: the labels of the step rename and relabel their columns as any other.
    write_computed(target, writes.computed)
    remove_computed(target, writes.computed_removes)
    write_columns(target, writes.columns, replace=writes.replaced, rename=writes.rename, recolor=writes.recolor)
    # scanpy's records that name a column name it as the object holds it now, the object's own among them; those it
    # keys by the column under the key of its new name. The Marker genes records written below name it so already.
    rename_groupings(target.uns, writes.grouping_names)
    # The gene sets' columns, where a computed column of the same gene axis goes: a new one after the frame's
    # columns, a replaced one in its place.
    gene_set_columns = writes.gene_set_columns
    for column in gene_set_columns.columns:
        assert gene_set_columns.slot is not None
        place = _place(target, gene_set_columns.slot, column.name, gene_set_columns.modality)
        assert isinstance(place, _Place)
        write_column(place, column.name, column.values)
    for key, value in writes.analyses.items():
        target.uns[key] = value
    target.uns["cellucid"] = record
    for note in gene_set_columns.notes:
        warnings.warn(note, UserWarning, stacklevel=3)
    report = ApplyReport(plan=plan, applied=True, provenance=model.build("Provenance", provenance))
    object.__setattr__(report, _ADATA, target)
    return report


def _require_options(**flags: object) -> None:
    for label, flag in flags.items():
        if type(flag) is not bool:
            raise TypeError(f"{label} must be exactly True or False")


def apply_cellucid_session_to_anndata(
    adata: Any,
    session: CellucidSession | str | Path,
    *,
    tracker: str | None = None,
    branch: str | None = None,
    step: str | None = None,
    dry_run: bool = True,
    overwrite: bool = False,
    keep_session: bool = False,
    dataset_id: str | None = None,
) -> ApplyPlan | ApplyReport:
    """What applying one step of a session to its AnnData would change, or the change made.

    A session file holds the history of every step a person, an agent or a
    notebook took (:class:`~cellucid.CellucidSession`); this applies the
    state one step left -- its labels, user-defined fields, gene sets and
    highlight groups -- to the object it was saved on. With ``dry_run=True``
    (the default) nothing is written: the returned :class:`ApplyPlan` lists
    every change, one row each, with what would happen to it; ``plan.apply()``
    then writes it. With ``dry_run=False`` the plan is applied at once and
    the :class:`ApplyReport` returned. Every check runs before anything is
    written, and everything is written at once, so a failed apply leaves the
    object as it was.

    What is checked (only what the chosen step needs):

    - the dataset: the cell count (of the subsample the session was saved
      on, when it was), the data mapping's keys and gene count, the dataset
      id (the one the object was shown under, ``dataset_id``, when given;
      else the one it declares, ``uns['cellucid']['id']``, when it names
      one), and the cell order: when the object has the embedding the session names, the
      cell-order digest of its stored values over the session's cells must be
      the session's (the rows are those cells, in that order); a digest is a
      sum over the cells, so a mismatch says the cells differ, not which;
    - the fields the chosen step's state uses (the obs columns and genes its
      views color by or filter on, and its highlight groups are bound to);
      the session's own ``requires`` is the shown state's. An obs field is
      held when ``obs`` has it or when it names a column of an ``obsm``
      element, ``X_pca[3]`` (counted from 0) or
      ``palantir_fate_probabilities[Beta]`` (by name), as the viewer lists
      one; a column of an element the session computed is its own.

    What a plan's rows are, in domain order: ``computed`` (an element of a
    computation the step shows -- a column, an embedding or latent space, a
    table of named columns such as fate probabilities or gene trends (a data
    frame in ``obsm`` or ``varm``), a neighbor graph, gene statistics, an
    ``uns`` record, a cell such as scanpy's ``uns['iroot']`` (its row among
    the object's cells, from 0) or cells such as Palantir's waypoints (their
    ``obs_names``) -- written by its structure: a value a cell on the cells
    it was computed on, a modality's into ``mdata.mod[modality]``, the raw
    matrix's genes' into ``adata.raw``; an element written only with another,
    PCA's loadings and record with its ``X_pca``, a diffusion map's
    eigenvalues with its eigenvectors, is not applied when that one is not; a
    graph of groups and its groups' sizes (PAGA's ``uns['paga']`` and
    ``uns['<groups>_sizes']``) only where the grouping column, as the apply
    leaves it, holds the categories they were computed by, in order, a
    category the session renames counting as itself), ``column-renamed`` (an obs
    column renamed in place, with its colors and scanpy's records that name
    it: a Marker genes record's ``params['groupby']``, a dendrogram's
    ``groupby`` and key, PAGA's ``groups`` and sizes' key, an embedding
    density's ``covariate``, the doublet scores' ``batched_by``; a record of
    any other structure is left as it is), ``categories-renamed`` and
    ``categories-merged`` (a category renamed, or renamed into one the column
    has: the two become one), ``field-deleted`` (recorded, never applied:
    the column stays), ``user-field`` (a column per field the session made: a
    categorical, or ``float32`` values; a field deleted in the session is not
    applied), ``gene-set`` (``uns['cellucid']['gene_sets']``, and a ``bool``
    ``var`` column, below), ``highlight``
    (one ``bool`` column per group, ``cellucid_highlight__<page>__<group>``
    from the page's name and the group's label, ASCII letters and digits with
    every other run one underscore, ``_2``, ``_3``... when two read alike),
    ``analysis-result`` (a Marker genes result the step shows, written as
    scanpy's ``uns['rank_genes_groups']``, the next ``rank_genes_groups_2``
    and so on, and recorded in ``uns['cellucid']['analyses']``) and
    ``presentation`` (a domain the step changed that is how the data was shown
    -- filters, colors, views, the camera, the analyses' settings, the
    expression values -- never applied).

    The expression values the genes were shown in at the step (Session ›
    Data mapping › Expression values: normalized to 10,000 counts per cell or
    to the median of the cells' totals, log1p, both, or as stored) go into
    the apply's record (``expression``), so a notebook knows what the person
    looked at; ``X`` and the layers keep their values.

    What each row's status is: ``write``; ``unchanged`` (the object holds it
    already: applying the same step again changes nothing and reports so);
    ``replace`` (a column or gene set an earlier apply wrote, holding other
    values, with ``overwrite=True``); ``remove`` (an element by a grouping,
    a PAGA or a dendrogram, an earlier apply wrote, whose grouping column
    this apply replaces or relabels: taken off the object, ``note`` saying
    why); ``not-applied`` with the reason in ``note`` -- a column or gene set
    the person made is never replaced.

    Each gene set written or replaced also gets a ``bool`` column on the
    gene axis the step's data mapping reads, where a computed column of that
    axis goes: ``adata.var`` when it reads ``X`` or a layer,
    ``adata.raw.var`` when it reads ``raw``; for a MuData, the modality the
    mapping names. It is named ``cellucid_gene_set__<name>`` by the highlight
    columns' rule over every set of the step (``_2``, ``_3``... on a clash),
    ``True`` on each row whose gene, as the mapping names genes, the set
    lists. A new column goes after the frame's columns; a replaced set's
    column is replaced in place. Warned (``UserWarning``) when written: genes
    the dataset lacks (left out of the column), a column of that name beside
    a set no apply wrote (the dataset's own: kept, no column written), a
    mapping that reads no expression matrix, and an object without the frame
    (no raw matrix, no such modality): the sets stay in ``uns`` only.
    Nothing is removed: a gene set the step no longer holds keeps its record
    and its column.

    Colors go with the columns, as Scanpy keeps them
    (``uns['<column>_colors']``, ``mdata.uns`` for a MuData): a categorical
    field written or replaced gets the colors it is shown in, one
    ``#rrggbb`` a category in the column's order (every category, used or
    not) -- in the view in focus at the step, the color the person or an
    agent gave a category, else the color it opens with: its ``palette`` (a
    field made from highlight pages takes its pages'), else Cellucid's own
    category colors by position. The ``colors`` row stays ``not-applied``
    (every other color -- a dataset column's, a color map, another view's --
    is how the data was shown), and says so when a field's colors went with
    its column. Any other column written or replaced gets none (colors held
    under its name described another column, and are removed). A renamed column
    takes its colors along (a list of text; another form is removed); a
    categorical whose categories merged keeps, for each category, the color
    of the first one it was made from (colors that did not cover its
    categories are removed); a text column relabeled loses its colors. A
    column left as it is keeps its colors. Dry runs write nothing.

    ``obs['cellucid_original_position']`` (each row's original position in a
    file stored in priority order) is never written, renamed or replaced: a
    plan that would is refused.

    A session saved on a subsample, or a step taken while the viewer had a
    subsample open, knows the state of those cells only: a cell it did not
    open is ``<NA>`` in a highlight column (the nullable ``boolean`` dtype)
    and missing in a field's -- unknown, not "not selected".

    Parameters
    ----------
    adata : anndata.AnnData or mudata.MuData
        The dataset the session was saved on, its cells in their original
        order (an AnnData read from a Cellucid-ready file in its stored
        priority order is refused: :func:`~cellucid.restore_original_order`
        puts it back). For a MuData the session is checked against what the
        viewer showed -- the cells with every modality placed among them,
        and the modality its data mapping names -- and labels and columns
        apply to the global ``mdata.obs``, gene sets' ``var`` columns to that
        modality's ``var``; ``mdata.uns`` records the apply. Written in place.
    session : CellucidSession, str, or Path
        The session, or the path of a ``.cellucid-session`` file (read and
        checked whole first). One shared as its steps only cannot be applied.
    tracker : str, optional
        A tracker by its name or its id. Default: the one the session shows.
    branch : str, optional
        A branch by its name or its id: its tip is applied, or ``step`` when
        it is on the branch's path.
    step : str, optional
        A step by its id. Default: the branch's tip, or with no branch the
        tracker's head (what the viewer showed).
    dry_run : bool
        Plan only (the default); False applies the plan at once.
    overwrite : bool
        Replace a column or gene set an earlier apply wrote with other values.
    keep_session : bool
        Keep the session file itself (base64) in the apply's record, so the
        history can be rebuilt from the object alone. A record holds no
        ``source`` (where the viewer opened the dataset, which may be a
        private link); the whole file kept this way does, unless it was
        shared without one.
    dataset_id : str, optional
        The id the object was shown under, when the viewer was given another
        than the one it declares (``show_anndata(..., dataset_id=...)``,
        ``serve_anndata``, ``cellucid serve --dataset-id``): the session is
        saved under that id. Default: the id the object declares
        (``uns['cellucid']['id']``). A viewer's
        :meth:`~cellucid.jupyter.AnnDataViewer.apply_session_to_anndata`
        names the id it served the object under itself.

    Returns
    -------
    ApplyPlan or ApplyReport
        The plan (``dry_run=True``), or the report of the apply: its plan,
        whether anything was written, and the record written to
        ``uns['cellucid']['history_applied']`` (JSON text; read it with
        :func:`cellucid.history_applied`).

    Raises
    ------
    TypeError
        An argument of the wrong type.
    ValueError
        A session file that is damaged, of another format, written by a newer
        Cellucid, or shared as its steps only; a tracker, branch or step it
        does not hold, or a step not on the branch named; an object that is
        not the dataset the session was saved on (another id, cell count,
        data mapping or cell order), or lacks a field the step uses; a plan that would write, rename or replace
        ``obs['cellucid_original_position']``; a value this version does not
        read.
    """
    _require_options(dry_run=dry_run, overwrite=overwrite, keep_session=keep_session)
    for label, value in (("tracker", tracker), ("branch", branch), ("step", step)):
        if value is not None and not isinstance(value, str):
            raise TypeError(f"{label} must be a string (a name or an id) or None")
    shown_as = None if dataset_id is None else _require_dataset_id(dataset_id, label="dataset_id")
    plan = _plan(_require_session(session), adata, tracker=tracker, branch=branch, step=step, overwrite=overwrite,
                 keep_session=keep_session, shown_as=shown_as)
    if dry_run:
        return plan
    return _write(plan)


def session_columns(session: Any, adata: Any, *, shown_as: str | None) -> tuple[list[_Candidate], list[dict[str, Any]]]:
    """The highlight groups and user-defined fields a session shows (its
    active tracker's head) as columns of ``adata``, and its gene sets: what
    :func:`~cellucid.pull` writes from a session file, checked as an apply
    checks it (``shown_as``: its ``dataset_id``)."""
    found = _require_session(session)
    plan = _plan(found, adata, tracker=None, branch=None, step=None, overwrite=False, keep_session=False, shown_as=shown_as)
    chosen = found.tracker().step(plan.step)
    raw = found.tracker()._raw_state(chosen.id)
    saved_on = found.cells
    shown = adata if not is_mudata(adata) else MuDataSessionView(adata, found.dataset_fingerprint["dataMapping"][MODALITY_KEY])
    known = known_cells(saved_on=saved_on, cells_value=raw[CELLS_DOMAIN], shown=shown, n_obs=int(adata.n_obs), step=chosen.id)
    mapping = {key: value for key, value in found.dataset_fingerprint["dataMapping"].items() if key != MODALITY_KEY}
    overlays = _require_exact_keys(raw[FIELD_OVERLAYS_DOMAIN], OVERLAY_KEYS, label="field-overlays value")
    decided = decide_computed(raw.get(COMPUTED_DOMAIN), adata, found.computed, overwrite=False, renamed=renamed_columns(overlays))
    candidates = [
        *_plan_highlights(raw[HIGHLIGHTS_DOMAIN], n_obs=int(adata.n_obs), index=adata.obs_names, known=known),
        *_plan_user_fields(overlays["userFields"], _with_computed(shown, decided, adata), mapping=mapping, known=known,
                           recolors=focused_recolors(raw.get(COLORS_DOMAIN), raw.get(VIEWS_DOMAIN))),
    ]
    return [candidate for candidate in candidates if candidate.values is not None], _read_gene_sets(raw[GENE_SETS_DOMAIN])
