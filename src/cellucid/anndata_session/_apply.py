"""
Applying one step of a session to an AnnData or a MuData: the plan, then the change.

:func:`apply_cellucid_session_to_anndata` (and
:meth:`cellucid.CellucidSession.apply`) reads a session file, takes the step
asked for (by history, branch and step), checks that the object is the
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
  ``analysis``: one ``analysis-result`` row a Marker genes and an Enrichment
  result of the step, written as scanpy's ``uns['rank_genes_groups']`` and as
  ``uns['enrichment']`` (:mod:`._analyses`), then the domain's presentation row; every
  other domain whose value at the step differs from the history's opening is
  one ``presentation`` row, not applied (filters, colors, views, the camera,
  the analyses' settings are how the data was shown, not the data).
- **Statuses**: ``write`` (the object lacks it), ``unchanged`` (the object
  holds exactly it already: applying again is a no-op, never a failure),
  ``replace`` (a column or gene set an earlier apply wrote, holding other
  values, with ``overwrite=True``), ``remove`` (a result by a grouping an
  earlier apply wrote, whose grouping column this apply changes:
  :func:`._computed.follow_labelings`, :func:`._analyses.plan_analyses`), ``not-applied`` (with the reason: a
  column the person made is never replaced, a column or category the object
  lacks, a deletion, a presentation domain).
- **Provenance**: one record per apply that wrote something, appended to
  ``uns['cellucid']['history_applied']`` (JSON text: a list of the model's
  ``Provenance``): the session's SHA-256, the history, branch and step, when,
  the package and its version, the columns it owns (which a later apply
  replaces only with ``overwrite=True``), what it renamed, what it did not
  apply, the step's expression values (``expression``: its ``expression``
  value, ``{"normalize": bool, "log1p": bool, "target": {"rule", "sum",
  "cells"}, "proteins": "raw", "clr" or "dsb"}``, None when the session holds none), and, with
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
  (``uns['<column>_colors']``, :func:`._columns.write_columns`; a modality's
  column in the modality's ``uns``): a categorical user field written or replaced with the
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
  object before the apply writes it. The Marker genes and Enrichment results
  written are recorded in ``uns['cellucid']['analyses']`` (JSON text: a list of
  the model's ``AppliedAnalysis``: the cells, the matrix and the values each
  was computed on, :func:`._analyses.analyses_applied`).
- **A save into a Zarr folder** from the web app records what it wrote in
  ``uns['cellucid']['in_place']``, a record of that folder: an apply that
  writes drops it from the object (its elements are the object's own once
  it is written anywhere). The row status ``remove`` is planned here only
  for a result by a grouping an earlier apply wrote whose column this
  apply replaces or relabels (above), whether or not the step mounts its
  result.
- **The dataset** is told by what it holds, never by its id: as many cells
  and genes, and the cell-order digest. One dataset has as many ids as ways
  to open it (``datasetId`` is a file's name, its address, or what
  ``dataset_id=`` said), so another id refuses nothing.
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
import re
import shutil
import textwrap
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
from .._plural import plural
from .._uns_copies import copied_uns
from ..data_mapping import (
    MODALITY_KEY,
    mapped_var_axis,
    mapped_var_count,
    mapping_keys_absent,
    require_mapping_modality,
    resolve_gene_names,
)
from ..history import DOMAIN_NAMES, History, Step
from ..session import CellucidSession, package_version
from ._analyses import ANALYSES_KEY, ANALYSIS_DOMAIN, ANALYSIS_NOTE, plan_analyses
from ._cells import known_cells
from ._colors import COLORS_NOTE, focused_column_recolors, focused_recolors, plan_column_colors
from ._columns import ShownColumns, rename_column_records, whole_or_as_it_was, write_columns
from ._computed import (
    COMPUTED_DOMAIN,
    COMPUTED_KEY,
    ClustersAfter,
    OwnField,
    TableNames,
    _ComputedWrite,
    _Place,
    _place,
    computed_keys,
    computed_obs_columns,
    computed_obsm_entries,
    computed_rows,
    decide_computed,
    follow_labelings,
    is_computed_field,
    mapped_gene_slot,
    mapping_without_computed,
    own_names_after,
    remove_computed,
    rename_tables,
    write_column,
    write_computed,
)
from ._feature_tables import (
    as_shown,
    feature_named,
    gene_axis_modality,
    on_object,
    shown_modalities,
)
from ._fields import DELETED_NOTE, PURGED_NOTE, _plan_user_fields
from ._groupings import (
    GroupingNames,
    column_names_after,
    group_names_of,
    grouping_categories_of,
    rename_groupings,
)
from ._highlights import _plan_highlights, column_part, unique_column
from ._labels import _labels_of, _plan_labels, _shown_column, label_text
from ._names import Place, SessionNames, earlier_names, session_column_of, session_names
from ._obsm_fields import obsm_entries_of, parse_obsm_column_key
from ._primitives import (
    RoundTripError,
    _require_bool,
    _require_exact_keys,
    _require_finite_number,
    _require_list,
    _require_text,
)
from ._records import _Candidate, _ColumnPlan, applied_records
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
    OVERLAY_OPTIONAL_KEYS,
    PROTEIN_VALUES,
    VIEWS_DOMAIN,
)
from ._table_columns import name_table_columns, named_tables, plan_table_columns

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
    raise RoundTripError("apply-session-type", "session must be a CellucidSession or the path of a .cellucid-session file")


# ---------------------------------------------------------------------------
# The dataset the session was saved on


def _check_fingerprint(
    fingerprint: dict[str, Any], adata: Any, *, open_cells: int, carried: Mapping[str, Any],
) -> Any:
    """Check the object against the session's dataset before anything is planned.

    Returns what the session is checked and planned against: ``adata``
    itself, or for a MuData the cells and the modality its data mapping
    names, as the viewer showed them (:func:`._feature_tables.as_shown`), as an
    AnnData that keeps a table of proteins is. The order
    is the viewer's: the cell count, then the data mapping -- every key it
    names must exist on the object, but a key the session's own computed
    results present (``carried``, the file's ``manifest.computed``), which
    the apply writes -- and the gene count of the axis that mapping reads.
    The cells themselves are :func:`_check_cell_order`'s.
    """
    if fingerprint["cellCount"] != open_cells:
        raise RoundTripError(
            "apply-other-cell-count",
            f"This session was saved on {fingerprint['cellCount']} {plural(fingerprint['cellCount'], 'cell')}, "
            f"and this object has {open_cells}. Apply it to the dataset it was saved on."
        )
    mapping = mapping_without_computed(fingerprint["dataMapping"], carried)
    shown = adata
    modalities = shown_modalities(adata, mapping)
    if modalities is not None:
        require_mapping_modality(mapping, modalities)
        shown = as_shown(adata, mapping)
        mapping = {key: value for key, value in mapping.items() if key != MODALITY_KEY}
    absent = mapping_keys_absent(shown, mapping)
    if absent:
        raise RoundTripError("apply-mapping-missing", "The session's data mapping does not match this dataset: " + "; ".join(absent) + ".")
    expected_var_count = mapped_var_count(shown, mapping)
    if fingerprint["varCount"] != expected_var_count:
        axis = (
            "the raw matrix's genes" if mapping["expression"] == "raw"
            else "genes on a mapping without expression" if mapping["expression"] is None
            else "genes"
        )
        raise RoundTripError(
            "apply-other-gene-count",
            f"This session was saved on a dataset of {fingerprint['varCount']} {plural(fingerprint['varCount'], 'gene')}, "
            f"and this object has {expected_var_count} {axis}. Apply it to the dataset it was saved on."
        )
    return shown


# The cell-order digest (``data/cell-order-digest.js``): MurmurHash3 (x86,
# 32-bit) arithmetic on uint32 arrays, which wrap at 2^32 as it does.
_SEEDS = (0x9E3779B1, 0x85EBCA6B)


def _mul(a: np.ndarray, b: int) -> np.ndarray:
    return a * np.uint32(b)


def _rotl(a: np.ndarray, r: int) -> np.ndarray:
    return (a << np.uint32(r)) | (a >> np.uint32(32 - r))


def _scramble(word: np.ndarray) -> np.ndarray:
    return _mul(_rotl(_mul(word, 0xCC9E2D51), 15), 0x1B873593)


def _step(h: np.ndarray, k: np.ndarray) -> np.ndarray:
    return _mul(_rotl(h ^ k, 13), 5) + np.uint32(0xE6546B64)


def _fmix(h: np.ndarray) -> np.ndarray:
    h = h ^ (h >> np.uint32(16))
    h = _mul(h, 0x85EBCA6B)
    h = h ^ (h >> np.uint32(13))
    h = _mul(h, 0xC2B2AE35)
    mixed: np.ndarray = h ^ (h >> np.uint32(16))
    return mixed


def _digest_of(positions: np.ndarray, words: list[np.ndarray]) -> str:
    """The digest of some cells, each by its original position and three
    scrambled words: two lanes a cell under the two seeds, summed modulo
    2^32, finished with the cell count."""
    cells = int(positions.size)
    scrambled = _scramble(positions)
    lanes = []
    for seed in _SEEDS:
        h = np.full(cells, seed, dtype=np.uint32)
        h = _step(h, scrambled)
        for word in words:
            h = _step(h, word)
        # The sum as a Python integer before it is masked: numpy 1 refuses a uint64 scalar and a Python int together.
        lanes.append(int(_fmix(h ^ np.uint32(16)).sum(dtype=np.uint64)) & 0xFFFFFFFF)
    low, high = lanes

    def fmix_one(value: int) -> int:
        return int(_fmix(np.array([value & 0xFFFFFFFF], dtype=np.uint32))[0])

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
        raise RoundTripError("apply-order-digest-columns", "A cell-order digest is taken over 1, 2 or 3 columns.")
    bits = np.where(np.isnan(array), np.uint32(0x7FC00000), array.view(np.uint32))
    zero = np.zeros(cells, dtype=np.uint32)
    words = [_scramble(bits[:, axis]) if axis < width else zero for axis in range(3)]
    return _digest_of(np.arange(cells, dtype=np.uint32) if positions is None else np.asarray(positions, dtype=np.uint32), words)


def name_hashes(names: Any) -> np.ndarray:
    """The 32-bit hash of each obs name (``nameHash``): MurmurHash3 (x86,
    32-bit) of its UTF-8 bytes under seed 0 -- its 4-byte blocks read
    little-endian, a tail of 1 to 3 bytes, the byte length mixed in before
    the final mix. Names of one byte length are hashed together (barcodes
    are one such group)."""
    encoded = [str(name).encode("utf-8") for name in names]
    lengths = np.fromiter((len(item) for item in encoded), dtype=np.int64, count=len(encoded))
    out = np.zeros(len(encoded), dtype=np.uint32)
    for length in (int(value) for value in np.unique(lengths)):
        at = np.flatnonzero(lengths == length)
        data = np.frombuffer(b"".join(encoded[index] for index in at), dtype=np.uint8).reshape(at.size, length).astype(np.uint32)
        h = np.zeros(at.size, dtype=np.uint32)
        whole = length & ~3
        for start in range(0, whole, 4):
            block = data[:, start] | (data[:, start + 1] << np.uint32(8)) | (data[:, start + 2] << np.uint32(16)) | (data[:, start + 3] << np.uint32(24))
            h = _step(h, _scramble(block))
        if length & 3:
            k = np.zeros(at.size, dtype=np.uint32)
            for offset in range(length & 3):
                k |= data[:, whole + offset] << np.uint32(8 * offset)
            h = h ^ _scramble(k)
        out[at] = _fmix(h ^ np.uint32(length))
    return out


def cell_order_name_digest(names: Any, positions: np.ndarray | None = None) -> str:
    """The cell-order digest of some cells' obs names, as stored (the names
    basis: a session saved while the data mapping enabled no embedding the
    file stores): each cell's original position, its name's hash
    (:func:`name_hashes`) and two zero words.

    ``positions`` is each name's original position (None: name ``i`` is
    position ``i``)."""
    hashes = name_hashes(names)
    zero = np.zeros(hashes.size, dtype=np.uint32)
    at = np.arange(hashes.size, dtype=np.uint32) if positions is None else np.asarray(positions, dtype=np.uint32)
    if at.size != hashes.size:
        raise RoundTripError("apply-order-digest-positions", "A cell-order digest names one original position per cell.")
    return _digest_of(at, [_scramble(hashes), zero, zero])


def gene_order_digest(names: Any) -> str:
    """The digest of the names of an axis's genes in their order
    (``data/anndata/var-axes.js`` ``geneOrderDigest``): what tells whether
    values kept a gene are of the genes an object has at those places. Names
    are taken as R's objects write them (``HLA_A`` as ``HLA-A``) and without
    what makes a repeated one unique (``-1``, ``.1``)."""
    return cell_order_name_digest([re.sub(r"(?:[-.][0-9]+)+$", "", re.sub(r"[_|]", "-", str(name))) for name in names])


def field_digest(column: pd.Series, kind: str, positions: np.ndarray | None = None) -> str | None:
    """The digest of an ``obs`` column over some cells, one value a cell
    (``data/field-digest.js``), read as ``kind``: as a ``"category"``, the
    label each cell carries (:func:`name_hashes` of its text; a cell with none
    has a word of its own), whatever the order of the categories; as
    ``"continuous"``, each value as float32, as :func:`cell_order_digest` of
    one column. None for a column that is not of that kind.

    ``positions`` is each row's original position (None: row ``i`` is
    position ``i``)."""
    shown = _shown_column(column)
    if kind == "continuous":
        return None if _labels_of(column) is not None else cell_order_digest(shown.to_numpy(dtype=np.float64, na_value=np.nan), positions)
    if isinstance(shown.dtype, pd.CategoricalDtype):
        codes, labels = shown.cat.codes.to_numpy(), shown.cat.categories
    else:
        codes, labels = pd.factorize(shown.to_numpy(dtype=object, na_value=None))
    codes = codes.astype(np.int64)
    hashes = np.append(name_hashes([label_text(label) for label in labels]), np.uint32(0))
    zero = np.zeros(codes.size, dtype=np.uint32)
    at = np.arange(codes.size, dtype=np.uint32) if positions is None else np.asarray(positions, dtype=np.uint32)
    return _digest_of(at, [_scramble(hashes[codes]), _scramble((codes < 0).astype(np.uint32)), zero])


def _comparable(column: pd.Series) -> bool:
    """Whether a column holds what the viewer reads as labels or as numbers: a
    column of dates, say, is neither here, and nothing is said of it."""
    if _labels_of(column) is None:
        return bool(pd.api.types.is_numeric_dtype(column.dtype)) and column.dtype.kind != "c"
    labels = column.cat.categories if isinstance(column.dtype, pd.CategoricalDtype) else pd.unique(_shown_column(column).dropna())
    return all(isinstance(label, str | bool | int | float | np.bool_ | np.integer | np.floating) for label in labels)


def _other_values(saved: tuple[model.FieldValues, ...], columns: ShownColumns, names: SessionNames, applied: list[dict[str, Any]],
                  obs_names: pd.Index, kept: np.ndarray | None) -> list[str]:
    """The obs columns in which the object's cells carry other values than
    the session's did when it was saved (``fieldsWithOtherValues``), by the
    name the object holds each under. A column an earlier apply renamed
    categories of holds the session's names now, and is not compared."""
    relabeled = {entry["column"] for record in applied for entry in record["renamed"] if entry["kind"] == "category"}
    rows = None if kept is None else np.asarray(kept, dtype=np.int64)
    other = []
    for field in saved:
        name = names.column_of(field.key)
        if name is None or name in relabeled:
            continue
        column = columns[name]
        if not _comparable(column):
            continue
        if len(column) != len(obs_names):
            # A modality's own column, on the modality's own cells: the viewer shows it on every cell, missing on the others.
            column = column.reindex(obs_names)
        if field_digest(column if rows is None else column.iloc[rows], field.kind, rows) != field.digest:
            other.append(name)
    return other


def other_values_words(columns: list[str]) -> str:
    """What an apply says of :func:`_other_values`, in the words Python and R both use."""
    one = len(columns) == 1
    return (
        f"The obs {plural(len(columns), 'column')} {', '.join(json.dumps(name, ensure_ascii=False) for name in columns)} "
        f"{'holds' if one else 'hold'} other values here than when the session was saved. Highlights, fields and results "
        f"made from {'it' if one else 'them'} are applied as they were saved."
    )


def _check_cell_order(fingerprint: dict[str, Any], shown: Any, kept: np.ndarray | None) -> None:
    """The cell-order digest the session names, over the cells it was saved
    on: of the embedding it names, or of the cells' obs names when it names
    none (the names basis). A mismatch means the rows are other cells (or in
    another order), so every cell position the session holds would name the
    wrong cell; an object without that embedding cannot be compared, so it is
    refused too."""
    order = fingerprint["cellOrder"]
    rows = None if kept is None else np.asarray(kept, dtype=np.int64)
    if order["embedding"] is None:
        names = np.asarray(shown.obs_names, dtype=object)
        digest = cell_order_name_digest(names if rows is None else names[rows], rows)
        if digest != order["digest"]:
            raise RoundTripError(
                "apply-other-cell-order",
                f"This object's cells are not the cells the session was saved on, in the same order: the cell-order "
                f"digest of its obs names is {digest}, and the session's is {order['digest']}. Its cells are in "
                "another order, or its obs names differ from the file's (obs_names_make_unique() renames them): put "
                "the cells in their original order and their names back, or apply the session to the object as read."
            )
        return
    key = order["embedding"]["key"]
    columns = list(order["embedding"]["columns"])
    obsm = getattr(shown, "obsm", None)
    values = None if obsm is None or key not in obsm else np.asarray(obsm[key])
    if values is None or values.ndim != 2 or max(columns) >= values.shape[1]:
        raise RoundTripError(
            "apply-cell-order-missing",
            f"This object's cells cannot be confirmed to be the cells the session was saved on: the session tells them "
            f"by obsm[{key!r}] (columns {', '.join(map(str, columns))}), which this object does not have. Put that "
            "embedding back as the file has it, or apply the session to the object it was saved on."
        )
    picked = values[:, columns] if rows is None else values[rows][:, columns]
    digest = cell_order_digest(picked, kept)
    if digest != order["digest"]:
        raise RoundTripError(
            "apply-other-cell-order",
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
    # A highlight group names its field by key, the fields a person made among them.
    overlays = state.get("field-overlays")
    made = (overlays or {}).get("userFields", []) if isinstance(overlays, Mapping) else []
    own = {(field.get("source"), field.get("key")) for field in made if isinstance(field, Mapping)}
    highlights = state.get("highlights")
    for page in (highlights or {}).get("pages", []) if isinstance(highlights, Mapping) else []:
        for group in page.get("groups", []):
            ref = group.get("field")
            if not (isinstance(ref, Mapping) and (ref.get("source"), ref.get("key")) in own):
                add(ref)

    def utf16(text: str) -> bytes:
        return text.encode("utf-16-be", "surrogatepass")

    computed = state.get(COMPUTED_DOMAIN)
    required["obs"] -= computed_keys(computed, "obs")
    computed_obsm = computed_obsm_entries(computed)
    required["obs"] = {key for key in required["obs"] if parse_obsm_column_key(key, computed_obsm) is None}
    return {source: sorted(keys, key=utf16) for source, keys in required.items()}


def _require_session_fields(
    shown: Any, requires: Mapping[str, list[str]], mapping: dict[str, Any], step: str, place_of: Callable[[str], Place],
) -> None:
    """Refuse an object that lacks a field the step uses, naming all of them.
    An obs field is held when the object's ``obs`` has it, by its name or by
    the one earlier applies gave it (``place_of``,
    :meth:`._names.SessionNames.place_of`), or when it names a
    column of the object's ``obsm`` by the obsm column name rule
    (``X_pca[3]``, ``palantir_fate_probabilities[Beta]``:
    :mod:`._obsm_fields`), as the viewer lists one. A gene is one the data
    mapping names, or a feature of another modality by both names (``prot:CD3``)."""
    obs_keys = set(shown.obs.columns)
    entries = obsm_entries_of(shown)
    missing_obs = [
        key for key in requires["obs"]
        if key not in obs_keys and place_of(key) == Place(None) and parse_obsm_column_key(key, entries) is None
    ]
    missing_var: list[str] = []
    if requires["var"]:
        gene_names = set(resolve_gene_names(shown, mapping).names)
        missing_var = [key for key in requires["var"] if key not in gene_names and feature_named(shown, key) is None]
    if not missing_obs and not missing_var:
        return
    parts: list[str] = []
    if missing_obs:
        parts.append(f"the obs {plural(len(missing_obs), 'column')} " + ", ".join(repr(key) for key in missing_obs))
    if missing_var:
        parts.append(f"the {plural(len(missing_var), 'gene')} " + ", ".join(repr(key) for key in missing_var))
    raise RoundTripError("apply-field-missing", f"The state at step {step} uses " + " and ".join(parts) + ", which this dataset does not have.")


def _read_gene_sets(value: Any) -> list[dict[str, Any]]:
    """The gene sets of a ``gene-sets`` value."""
    record = _require_exact_keys(value, GENE_SETS_KEYS, label="gene-sets value")
    sets: list[dict[str, Any]] = []
    for index, raw in enumerate(_require_list(record["sets"], label="gene-sets value sets")):
        label = f"gene-sets value sets[{index}]"
        entry = _require_exact_keys(raw, GENE_SET_KEYS, label=label)
        name = _require_text(entry["name"], label=f"{label}.name")
        if not isinstance(entry["description"], str):
            raise RoundTripError("apply-value-text", f"This session's {label}.description must be a text.")
        genes = [
            _require_text(gene, label=f"{label}.genes[{position}]")
            for position, gene in enumerate(_require_list(entry["genes"], label=f"{label}.genes"))
        ]
        sets.append({"name": name, "description": entry["description"], "genes": genes})
    return sets


# ---------------------------------------------------------------------------
# What earlier applies wrote


def history_applied(adata: Any) -> list[dict[str, Any]]:
    """Every apply, and every pull that renamed something, recorded on an object (``uns['cellucid']['history_applied']``),
    oldest first, each the model's ``Provenance`` as JSON: the session's
    SHA-256, the history, branch and step, ``applied_at``,
    ``cellucid_version``, ``package``, the ``columns`` it wrote, what it
    ``renamed`` and ``skipped``, the step's ``expression`` values
    (``{"normalize": bool, "log1p": bool, "target": {...}, "proteins": "raw", "clr" or "dsb"}``: what the
    person looked at the genes and the proteins in, recorded and never applied; None when the session holds none)
    and the kept ``session`` (or None).

    Raises
    ------
    RoundTripError
        ``adata.uns`` or ``adata.uns['cellucid']`` is not a dictionary, or
        the record is not one this version reads (another version wrote it,
        or it was changed): the message says how to delete it.
    """
    return applied_records(getattr(adata, "uns", None), HISTORY_APPLIED_KEY, "Provenance")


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
    #: The object's own tables whose categories the apply names otherwise, by ``uns`` key.
    computed_tables: dict[str, TableNames]
    #: What the columns of a computed table of the cells or of the genes are called, by its element's name.
    computed_columns: dict[str, list[str]]
    computed_record: str | None
    #: The records of analysis results written or replaced, by ``uns`` key, and
    #: what ``uns['cellucid']['analyses']`` becomes (None: as it is).
    analyses: dict[str, dict[str, Any]]
    analyses_record: str | None
    #: The keys of the ones it takes off the object.
    analyses_removes: list[str]
    #: What the records that name a column call it and its categories once the apply is made.
    grouping_names: GroupingNames


@dataclass(frozen=True)
class ApplyPlan(model.ApplyPlan):
    """What applying one step to an object would change, written nowhere yet.

    Every field of the history model's ``ApplyPlan`` (``session_sha256``,
    ``history``, ``branch``, ``step``, ``requires``, ``rows``); ``table`` is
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
        again = _plan(context.session, context.adata, history=context.history, branch=context.branch, step=context.step,
                      overwrite=context.overwrite, keep_session=False)
        if again.rows != self.rows:
            raise RoundTripError("apply-object-changed", "The object changed since this plan was made; make the plan again (dry_run=True) and apply that.")
        object.__setattr__(again, _CONTEXT, replace(cast(_PlanContext, getattr(again, _CONTEXT)), kept=context.kept))
        return _write(again)

    def __repr__(self) -> str:
        counts = {status: sum(1 for row in self.rows if row.status == status) for status in model.APPLY_ROW_STATUSES}
        summary = ", ".join(f"{count} {status}" for status, count in counts.items() if count)
        lines = [f"ApplyPlan(step {self.step} of branch {self.branch} of history {self.history}: {summary or 'no change'})"]
        # Every row under its status, its note below it (cellucid-r's print() says the same lines).
        width = shutil.get_terminal_size().columns
        for status in (status for status, count in counts.items() if count):
            lines.append(f"{status}:")
            for row in self.rows:
                if row.status != status:
                    continue
                lines.append(
                    f"  {row.kind} {row.name}"
                    + (f" of {row.column}" if row.column is not None else "")
                    + (f" (was {', '.join(row.from_)})" if row.from_ else "")
                    + (f", {row.cells:,} {plural(row.cells, 'cell')}" if row.cells is not None else "")
                )
                lines += textwrap.wrap(row.note or "", max(width, 40), initial_indent="    ", subsequent_indent="    ")
        return "\n".join(lines)


@dataclass(frozen=True)
class ApplyReport(model.ApplyReport):
    """What an apply did: its plan, whether it wrote anything (``applied``),
    and the record it wrote (``provenance``, None when nothing was written).
    ``adata`` is the object it was applied to."""

    @property
    def adata(self) -> Any:
        return getattr(self, _ADATA)

    def __repr__(self) -> str:
        return f"ApplyReport(applied={self.applied}) of {self.plan!r}"


@dataclass(frozen=True)
class _PlanContext:
    session: CellucidSession
    adata: Any
    history: str | None
    branch: str | None
    step: str | None
    overwrite: bool
    # The session file's bytes, read once when the plan is made with
    # keep_session (so the file may go before the plan is applied).
    kept: bytes | None
    writes: _Writes
    # The step's expression values (the provenance's ``expression``).
    expression: dict[str, bool] | None


def _choose(session: CellucidSession, *, history: str | None, branch: str | None, step: str | None) -> tuple[History, str, Step]:
    """The history, branch and step an apply takes: the step asked for (on the
    branch asked for, when both are), a branch's tip, or the history's head
    on its active branch."""
    found = session.history(history)
    if step is not None:
        chosen = found.step(step)
        if branch is None:
            return found, chosen.branch, chosen
        on = found.branch(branch)
        if chosen.id not in {item.id for item in on.path}:
            raise RoundTripError(
                "history-step-off-branch",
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
        raise RoundTripError("apply-session-changed", f"{session.path.name} changed since it was read; read it again and make the plan again.")
    return data


def own_field_keys(overlays: Mapping[str, Any]) -> dict[str, str]:
    """Each field of the person's own a step's field overlays hold, by its id, to its name at the step."""
    entries = overlays.get("userFields")
    return {
        entry["id"]: entry["key"] for entry in (entries if isinstance(entries, list) else [])
        if isinstance(entry, Mapping) and isinstance(entry.get("id"), str) and isinstance(entry.get("key"), str)
    }


def _plan(
    session: CellucidSession,
    adata: Any,
    *,
    history: str | None,
    branch: str | None,
    step: str | None,
    overwrite: bool,
    keep_session: bool,
) -> ApplyPlan:
    """Check the object and plan every row, writing nothing."""
    if session.scope.content == "steps":
        raise RoundTripError("apply-steps-only", steps_only_message())
    chosen_history, branch_id, chosen = _choose(session, history=history, branch=branch, step=step)
    if not hasattr(adata, "obs") or not hasattr(adata, "var") or not hasattr(adata, "uns"):
        raise RoundTripError("apply-object-type", "adata must be an AnnData-compatible object")
    if type(getattr(adata, "isbacked", None)) is not bool:
        raise RoundTripError("apply-object-type", "adata.isbacked must be exactly True or False")

    # An AnnData read from a file in priority order holds its cells in the
    # stored order; a session names cells in their original order.
    from ..prepare_data._priority import stored_order_of

    stored = stored_order_of(adata)
    if stored.notice is not None:
        warnings.warn(stored.notice, UserWarning, stacklevel=4)
    if stored.positions is not None:
        raise RoundTripError(
            "object-stored-order",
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
            raise RoundTripError(
                "apply-other-cell-count",
                f"This session was saved on {saved_on['spec']['k']} of {saved_on['spec']['nObs']} "
                f"{plural(saved_on['spec']['nObs'], 'cell')}, and this object has {n_obs}. Apply it to the dataset it was saved on."
            )
        kept = saved_on["kept"]
        open_cells = int(kept.size)
    fingerprint = session.dataset_fingerprint
    shown = _check_fingerprint(fingerprint, adata, open_cells=open_cells, carried=session.manifest["computed"])
    _check_cell_order(fingerprint, shown, kept)
    mapping = {key: value for key, value in fingerprint["dataMapping"].items() if key != MODALITY_KEY}
    raw = chosen_history._raw_state(chosen.id)
    root = chosen_history._hashes(chosen_history.root_id)
    hashes = chosen_history._hashes(chosen.id)
    for domain in REQUIRED_DOMAINS:
        if domain not in raw:
            raise RoundTripError("apply-domain-missing", f"This session's state at step {chosen.id} holds no {domain} value.")
    plain = chosen.state()
    requires = required_fields(plain)

    applied = history_applied(adata)
    overlays = _require_exact_keys(raw[FIELD_OVERLAYS_DOMAIN], OVERLAY_KEYS, label="field-overlays value", optional=OVERLAY_OPTIONAL_KEYS)
    # How the session's names read in the object, which earlier applies may have renamed columns and categories of.
    computed_value, carried, computed_names = on_object(raw.get(COMPUTED_DOMAIN), session.computed, adata)
    names_in = partial(
        session_names, overlays, requires["obs"], chosen=(chosen_history, branch_id, chosen.id), adata=adata, applied=applied, held=computed_names.of,
    )
    stored_columns = ShownColumns(adata)
    held_names = names_in(decided=[], columns=stored_columns.names)
    _require_session_fields(shown, requires, mapping, chosen.id, held_names.place_of)
    other = _other_values(session.field_values, stored_columns, held_names, applied, adata.obs_names, kept)
    if other:
        warnings.warn(other_values_words(other), UserWarning, stacklevel=4)

    # The columns earlier applies wrote, by the name each has now (a later apply's renames followed), and the step of each.
    owners: dict[str, str] = {}
    for record in applied:
        # The renames of one apply are made at once: two names may change places.
        made = {entry["from"]: entry["to"] for entry in record["renamed"] if entry["kind"] == "column"}
        owners = {made.get(name, name): wrote for name, wrote in owners.items()}
        for column in record["columns"]:
            owners[column] = record["step"]

    known = known_cells(saved_on=saved_on, cells_value=raw[CELLS_DOMAIN], shown=shown, n_obs=n_obs, step=chosen.id, column_of=held_names.column_of)
    # The computed elements first: everything after is planned against the object with their obs columns written.
    decided = decide_computed(
        computed_value, adata, carried, overwrite=overwrite,
        earlier=earlier_names(held_names.present, applied),
        field_keys=own_field_keys(overlays),
    )
    planned = ShownColumns(adata, computed_obs_columns(decided))
    in_object = names_in(decided=decided, columns=planned.names)

    def uns_keys(column: str) -> set[str]:
        """The keys of the records that may name a column, the object's and the ones the step's results have."""
        places = {None, planned.modality_of(column)}
        return planned.uns_keys(column) | {
            entry.element["key"] for each in decided for entry in each.entries
            if entry.element["slot"] == "uns" and entry.element.get("modality") in places
        }

    # What the step calls the columns of a table computed here is of that table; every other rename is of an obs column.
    tables = named_tables(overlays, decided, planned.names)
    table_columns = plan_table_columns(tables, session=in_object)
    labels = _plan_labels(overlays, planned, session=in_object, uns=uns_keys, of_tables={key for table in tables for key, _, _ in table.asked})
    present_after = (set(planned.names) - set(labels.rename)) | set(labels.rename.values())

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
        existing = planned[existing_name]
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
    fields = _plan_user_fields(overlays["userFields"], shown, computed=partial(is_computed_field, raw.get(COMPUTED_DOMAIN)), mapping=mapping,
                               known=known, recolors=recolors, names=in_object)
    field_rows = [settle(candidate) for candidate in fields]
    # Whether a field written or replaced took colors the step's colors value gave it.
    recolored_written = any(
        row["status"] in ("write", "replace") and recolors.get((candidate.metadata["source"], candidate.metadata["field_id"]))
        for candidate, row in zip(fields, field_rows, strict=True)
    )
    # Each field of the person's own by its id, with what the apply does with it: what a result by its groups follows.
    own_fields = {
        candidate.metadata["field_id"]: OwnField(
            key=candidate.metadata["key"], status=row["status"],
            values=candidate.values if candidate.metadata["kind"] == "category" else None,
        )
        for candidate, row in zip(fields, field_rows, strict=True)
    }
    # The name each column a record names has once the apply is made: what those records are held to.
    names = column_names_after(planned.names, labels.rename, applied)
    names |= own_names_after(decided, own_fields, names=names, held=present_after | {column.name for column in columns})
    # The column the object holds that the session calls so, which a rename takes along.
    column_of = session_column_of(in_object, labels.rename)
    # An element by a labeling's categories is held to the column as the labels plan and the fields leave it, the
    # object's record's too.
    written_over = {column.name: column.values for column in columns if column.name in present_after}
    clusters = ClustersAfter(decided, planned, rename=labels.rename, names=names, column_of=column_of)
    followed = follow_labelings(
        decided, adata, planned, labels, applied, carried=carried, fields=own_fields, replaced=written_over, names=names,
        column_of=column_of, clusters=clusters,
    )
    # What those records call the categories of those columns, as the labels plan and the fields leave them.
    categories = grouping_categories_of(
        decided, planned, labels, applied, carried=carried, fields=own_fields, replaced=written_over, column_of=column_of,
    )
    grouping_names = GroupingNames(columns=names, held=categories.held | table_columns.held, written=categories.written)
    computed = computed_rows(decided if followed.removed is None else [*decided, followed.removed], adata, names, followed.relabeled)
    # The data mapping at the step: the names of the genes an analysis result of the mapped matrix holds.
    at_step = plain.get("mapping")
    step_mapping: Mapping[str, Any] = at_step if isinstance(at_step, Mapping) else fingerprint["dataMapping"]
    # The Marker genes and Enrichment results, under keys past the uns elements the computed results write.
    analyses = plan_analyses(
        plain.get(ANALYSIS_DOMAIN), adata, overwrite=overwrite,
        taken=[write.key for write in computed.writes if write.slot == "uns" and write.modality is None],
        id_of=partial(
            _gene_ids, adata, step_mapping,
            {entry["key"]: entry["name"] for entry in overlays["renamedFields"] if entry["source"] == "var"},
        ),
        names=grouping_names,
        clusters=clusters,
        names_of=partial(
            group_names_of, rename=labels.rename, source_of=column_of,
            categories_of=categories.of, fields=own_fields, tables=table_columns.names,
        ),
    )
    step_sets = _read_gene_sets(raw[GENE_SETS_DOMAIN])
    gene_set_rows, gene_sets = _plan_gene_sets(step_sets, adata, session, overwrite=overwrite)
    gene_set_columns = _plan_gene_set_columns(step_sets, gene_set_rows, gene_sets, adata=adata, mapping=step_mapping)
    highlight_rows = [settle(candidate) for candidate in _plan_highlights(raw[HIGHLIGHTS_DOMAIN], n_obs=n_obs, index=adata.obs_names, known=known)]
    _refuse_original_position(columns, labels.replaced, labels.rename)
    column_colors = plan_column_colors(
        focused_column_recolors(raw.get(COLORS_DOMAIN), raw.get(VIEWS_DOMAIN)), planned,
        replaced=labels.replaced, rename=labels.rename,
        column_of=column_of, unread_note=in_object.unread_note,
    )
    # Whether any colors went with a column: a field's, or a recolored dataset column's.
    colors_went = recolored_written or any(row["status"] != "not-applied" for row in column_colors.rows)
    # Whether an analysis's result went into uns.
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
        FIELD_OVERLAYS_DOMAIN: [*labels.rows, *table_columns.rows, *field_rows],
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
        history=chosen_history.id,
        branch=branch_id,
        step=chosen.id,
        requires=model.Requires(obs=tuple(requires["obs"]), var=tuple(requires["var"])),
        rows=tuple(model.build("ApplyPlanRow", row) for row in rows),
    )
    writes = _Writes(
        columns=columns, replaced=labels.replaced, rename=labels.rename, gene_sets=gene_sets, renamed=[*labels.renamed, *table_columns.renamed],
        gene_set_columns=gene_set_columns, recolor=column_colors.recolor, computed=computed.writes, computed_removes=computed.removes,
        computed_tables=followed.tables, computed_columns=table_columns.columns, computed_record=computed.record,
        analyses=analyses.uns, analyses_removes=analyses.removes, analyses_record=analyses.record, grouping_names=grouping_names,
    )
    object.__setattr__(plan, _CONTEXT, _PlanContext(
        session=session, adata=adata, history=history, branch=branch, step=step, overwrite=overwrite,
        kept=_session_bytes(session) if keep_session else None, writes=writes,
        expression=_expression_values(raw.get(EXPRESSION_DOMAIN), chosen.id),
    ))
    return plan


def _gene_ids(adata: Any, mapping: Mapping[str, Any], called: Mapping[str, str], mapped: bool) -> Callable[[str], str]:
    """A gene's ``var`` index name from the name a result holds: for one of
    the ``mapped`` matrix, its genes as the step's data mapping names them (a
    ``var`` column, or the index) on that matrix's axis (``raw.var`` for the
    raw matrix; a MuData's modality the mapping names), or as the person
    ``called`` them at the step, by those names; a result of another matrix
    holds the index names themselves. A name a person gave one gene and the
    mapping another is the one shown under it."""
    if not mapped or mapping.get("expression") is None:
        return str
    shown = as_shown(adata, mapping)
    reads = {key: value for key, value in mapping.items() if key != MODALITY_KEY}
    names = resolve_gene_names(shown, reads).names
    ids = {name: str(index) for name, index in zip(names, mapped_var_axis(shown, reads).index, strict=True)}
    ids |= {called[name]: ids[name] for name in called if name in ids}
    return lambda name: ids.get(name, name)


def _expression_values(value: Any, step: str) -> dict[str, Any] | None:
    """The expression values a step's state holds, as the provenance records
    them (the model's ``ExpressionValues``): ``{"normalize", "log1p",
    "target", "proteins"}``, the target ``{"rule", "sum", "cells"}`` (exactly the fixed
    10,000 with no cells, or a median above 0 taken over a whole number of
    cells from 1), the proteins' values ``"raw"`` (a value that names none),
    ``"clr"`` or ``"dsb"``, or None when the session holds no ``expression`` value."""
    if value is None:
        return None
    label = f"expression value at step {step}"
    record = _require_exact_keys(value, EXPRESSION_KEYS, label=label, optional=("proteins",))
    switches = {key: _require_bool(record[key], label=f"{label}'s {key}") for key in ("normalize", "log1p")}
    proteins = record.get("proteins", PROTEIN_VALUES[0])
    if proteins not in PROTEIN_VALUES:
        raise RoundTripError("apply-expression-proteins", f"This session's {label}'s proteins must be " + " or ".join(f'"{each}"' for each in PROTEIN_VALUES) + ".")
    return {**switches, "target": _expression_target(record["target"], label=f"{label}'s target"), "proteins": proteins}


def _expression_target(value: Any, *, label: str) -> dict[str, Any]:
    """An expression value's target, checked: the fixed one, or a median."""
    target = _require_exact_keys(value, EXPRESSION_TARGET_KEYS, label=label)
    rule, total, cells = target["rule"], target["sum"], target["cells"]
    if rule == "fixed":
        if isinstance(total, bool) or total != EXPRESSION_FIXED_SUM or cells is not None:
            raise RoundTripError("apply-expression-target", f"This session's {label} is fixed: a sum of {EXPRESSION_FIXED_SUM:,} and no cells.")
    elif rule == "median":
        if _require_finite_number(total, label=f"{label}'s sum") <= 0:
            raise RoundTripError("apply-expression-target", f"This session's {label}'s sum must be above 0.")
        if isinstance(cells, bool) or not isinstance(cells, int) or cells < 1:
            raise RoundTripError("apply-expression-target", f"This session's {label}'s cells must be a whole number from 1.")
    else:
        raise RoundTripError("apply-expression-target", f"This session's {label}'s rule must be \"fixed\" or \"median\".")
    return {"rule": rule, "sum": total, "cells": cells}


def _plan_gene_sets(
    sets: list[dict[str, Any]], adata: Any, session: CellucidSession, *, overwrite: bool,
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """A row per gene set of the step, and the entries to write."""
    record = adata.uns.get("cellucid")
    current = record.get(GENE_SETS_KEY) if isinstance(record, Mapping) else None
    if current is not None and not isinstance(current, Mapping):
        raise RoundTripError("copy-source-gene-sets", "adata.uns['cellucid']['gene_sets'] must be a dictionary if present")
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
    modality = gene_axis_modality(adata, mapping)
    if not writes:
        return _GeneSetColumns(slot=None, modality=None, columns=[], notes=[])
    if slot is None:
        return _GeneSetColumns(slot=None, modality=None, columns=[], notes=[GENE_SETS_UNS_ONLY_NOTE])
    column_of = gene_set_columns([entry["name"] for entry in sets])
    place = _place(adata, slot, next(iter(column_of.values())), modality)
    if not isinstance(place, _Place):
        return _GeneSetColumns(slot=None, modality=None, columns=[], notes=[gene_sets_without_place_note(place)])
    shown = as_shown(adata, mapping)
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
        raise RoundTripError("apply-original-position", ORIGINAL_POSITION_MESSAGE)


def _iso_now() -> str:
    now = datetime.now(UTC)
    return now.strftime("%Y-%m-%dT%H:%M:%S.") + f"{now.microsecond // 1000:03d}Z"


def _write(plan: ApplyPlan) -> ApplyReport:
    """Write a plan made just now, whole or not at all: the computed elements,
    every obs column at once, the gene sets' ``var`` columns, then ``uns``;
    then warn what the ``var`` columns left out."""
    context = cast(_PlanContext, getattr(plan, _CONTEXT))
    target = context.adata
    if not plan.writes_anything:
        report = ApplyReport(plan=plan, applied=False, provenance=None)
        object.__setattr__(report, _ADATA, target)
        return report
    writes = context.writes
    provenance = {
        "session_sha256": plan.session_sha256,
        "history": plan.history,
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
    _write_object(target, writes, provenance)
    report = ApplyReport(plan=plan, applied=True, provenance=model.build("Provenance", provenance))
    object.__setattr__(report, _ADATA, target)
    return report


def _write_object(target: Any, writes: _Writes, provenance: dict[str, Any]) -> None:
    """Write what an apply, or a pull that renames something, changes on an
    object, whole or not at all, and append its record (``Provenance``)."""
    _rules.check_record("Provenance", provenance, "provenance")
    existing = target.uns.get("cellucid")
    record = copied_uns(existing) if isinstance(existing, Mapping) else {}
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
    with whole_or_as_it_was(target):
        # The computed elements first: the labels of the step rename and relabel their columns as any other.
        write_computed(target, writes.computed)
        remove_computed(target, writes.computed_removes)
        rename_tables(target, writes.computed_tables)
        name_table_columns(target, writes.computed_columns)
        write_columns(target, writes.columns, replace=writes.replaced, rename=writes.rename, recolor=writes.recolor)
        # The records that name a column name it and its categories as the object holds them now, the object's own among
        # them; those scanpy keys by the column under the key of its new name. The analyses' records written below name them so already.
        for modality, owner in ShownColumns(target).frames():
            rename_groupings(owner.uns, writes.grouping_names.within(modality))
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
        for key in writes.analyses_removes:
            del target.uns[key]
        target.uns["cellucid"] = record
        for note in gene_set_columns.notes:
            warnings.warn(note, UserWarning, stacklevel=4)


def _require_options(**flags: object) -> None:
    for label, flag in flags.items():
        if type(flag) is not bool:
            raise RoundTripError("apply-option-type", f"{label} must be exactly True or False")


def apply_cellucid_session_to_anndata(
    adata: Any,
    session: CellucidSession | str | Path,
    *,
    history: str | None = None,
    branch: str | None = None,
    step: str | None = None,
    dry_run: bool = True,
    overwrite: bool = False,
    keep_session: bool = False,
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
      on, when it was), the data mapping's keys and gene count, and the cell
      order -- never the dataset's id, which says how it was opened: the object has the embedding the session
      names, and the cell-order digest of its stored values over the session's
      cells must be the session's (the rows are those cells, in that order); a
      digest is a sum over the cells, so a mismatch says the cells differ, not
      which;
    - the fields the chosen step's state uses (the obs columns and genes its
      views color by or filter on, and its highlight groups are bound to);
      the session's own ``requires`` is the shown state's. An obs field is
      held when ``obs`` has it or when it names a column of an ``obsm``
      element, ``X_pca[3]`` (counted from 0) or
      ``palantir_fate_probabilities[Beta]`` (by name, a data frame's or the
      one ``uns`` keeps for an array's column), as the viewer lists one; a column of an element the session computed is its own.

    Where the object's cells carry other labels or numbers than the session's
    did when it was saved, in an obs column its state rests on
    (:attr:`cellucid.CellucidSession.field_values`), the apply goes on and
    warns (``UserWarning``), naming the columns: what was made from them is
    written as it was saved.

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
    column renamed in place, with its colors and the records that name it: a
    Marker genes record's and an enrichment's ``params['groupby']``, a dendrogram's
    ``groupby`` and key, PAGA's ``groups`` and sizes' key, an embedding
    density's ``covariate``, the doublet scores' ``batched_by``; a record of
    any other structure is left as it is; or a column of a computed table the
    person named, a gene program's ``X_cnmf[Interferon]``, in every table its
    result keeps: ``obsm['X_cnmf']`` and ``varm['cnmf_scores']``), ``categories-renamed`` and
    ``categories-merged`` (a category renamed, or renamed into one the column
    has: the two become one), ``categories-ordered`` (the order a field's
    categories are listed in, in ``from``) and ``field-deleted`` (both recorded, never applied:
    the column stays), ``user-field`` (a column per field the session made: a
    categorical, or ``float32`` values; a field deleted in the session is not
    applied), ``gene-set`` (``uns['cellucid']['gene_sets']``, and a ``bool``
    ``var`` column, below), ``highlight``
    (one ``bool`` column per group, ``cellucid_highlight__<page>__<group>``
    from the page's name and the group's label, ASCII letters and digits with
    every other run one underscore, ``_2``, ``_3``... when two read alike),
    ``analysis-result`` (a Marker genes result the step shows, written as
    scanpy's ``uns['rank_genes_groups']``, the next ``rank_genes_groups_2``
    and so on, or an Enrichment result, written as ``uns['enrichment']``: its
    settings, its library file and a table of each group's sets, below; each
    recorded in ``uns['cellucid']['analyses']``) and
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
    values, with ``overwrite=True``); ``remove`` (a result by a grouping,
    a PAGA, a dendrogram, the marker genes of numbered clusters, an earlier
    apply wrote, whose grouping column this apply replaces or relabels: taken
    off the object, ``note`` saying why); ``not-applied`` with the reason in ``note`` -- a column or gene set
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

    An Enrichment result's record holds ``params`` (``method``: ``gsea``,
    ``ora`` or ``ulm``; ``source``, the analysis it read, and its ``groupby``
    column or its ``contrast``; the options that decided the numbers),
    ``gene_sets`` or, for ``ulm``, ``network`` (the library file, its version,
    license and citation, and which of its genes the data have) and
    ``table``, a data frame with a row a group and set, each group's sets
    strongest first: ``group``, ``set``, the method's numbers as the viewer's
    CSV names them, and ``genes``, the genes that make it, ``;`` apart, by
    their ``var`` index names.

    Colors go with the columns, as Scanpy keeps them
    (``uns['<column>_colors']``, for a modality's column in the modality's
    ``uns``): a categorical field written or replaced gets the colors it is shown in, one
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

    An object whose cells carry other labels or numbers in a column than when
    the session was saved is the same dataset, and the session applies: a
    warning names those columns, whose highlights, fields and results are
    written as they were saved.

    Parameters
    ----------
    adata : anndata.AnnData or mudata.MuData
        The dataset the session was saved on, its cells in their original
        order (an AnnData read from a Cellucid-ready file in its stored
        priority order is refused: :func:`~cellucid.restore_original_order`
        puts it back). For a MuData the session is checked against what the
        viewer showed -- the cells with every modality placed among them,
        and the modality its data mapping names. A column renamed, relabeled
        or recolored is changed where it lies, a modality's
        (``rna:leiden``) in ``mdata.mod["rna"]``; the columns added go to the
        global ``mdata.obs``, gene sets' ``var`` columns to that modality's
        ``var``; ``mdata.uns`` records the apply. Written in place.
    session : CellucidSession, str, or Path
        The session, or the path of a ``.cellucid-session`` file (read and
        checked whole first). One shared as its steps only cannot be applied.
    history : str, optional
        A history by its name or its id. Default: the one the session shows.
    branch : str, optional
        A branch by its name or its id: its tip is applied, or ``step`` when
        it is on the branch's path.
    step : str, optional
        A step by its id. Default: the branch's tip, or with no branch the
        history's head (what the viewer showed).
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

    Returns
    -------
    ApplyPlan or ApplyReport
        The plan (``dry_run=True``), or the report of the apply: its plan,
        whether anything was written, and the record written to
        ``uns['cellucid']['history_applied']`` (JSON text; read it with
        :func:`cellucid.history_applied`).

    Raises
    ------
    SessionFileError
        A session file that is damaged, of another format or written by a
        newer Cellucid; a history, branch or step the session does not hold.
    RoundTripError
        An argument of the wrong type; a session shared as its steps only; a
        step not on the branch named; an object that is not the dataset the
        session was saved on (another cell count, gene count or cell order), or
        lacks a field the step uses; a plan that would write, rename or
        replace ``obs['cellucid_original_position']``; a value this version
        does not read. ``code`` names the rule.
    DataMappingError
        An object the session's data mapping cannot read.
    """
    _require_options(dry_run=dry_run, overwrite=overwrite, keep_session=keep_session)
    for label, value in (("history", history), ("branch", branch), ("step", step)):
        if value is not None and not isinstance(value, str):
            raise RoundTripError("apply-option-type", f"{label} must be a string (a name or an id) or None")
    plan = _plan(_require_session(session), adata, history=history, branch=branch, step=step, overwrite=overwrite,
                 keep_session=keep_session)
    if dry_run:
        return plan
    return _write(plan)


def session_columns(session: Any, adata: Any) -> tuple[list[_Candidate], list[dict[str, Any]], dict[str, str]]:
    """The highlight groups and user-defined fields a session shows (its
    active history's head) as columns of ``adata``, and its gene sets: what
    :func:`~cellucid.pull` writes from a session file, checked as an apply
    checks it; and each field it shows whose values are not to be had, by its
    name, with why."""
    found = _require_session(session)
    plan = _plan(found, adata, history=None, branch=None, step=None, overwrite=False, keep_session=False)
    chosen = found.history().step(plan.step)
    raw = found.history()._raw_state(chosen.id)
    saved_on = found.cells
    shown = as_shown(adata, found.dataset_fingerprint["dataMapping"])
    applied = history_applied(adata)
    overlays = _require_exact_keys(raw[FIELD_OVERLAYS_DOMAIN], OVERLAY_KEYS, label="field-overlays value", optional=OVERLAY_OPTIONAL_KEYS)
    computed_value, carried, computed_names = on_object(raw.get(COMPUTED_DOMAIN), found.computed, adata)
    names_in = partial(
        session_names, overlays, plan.requires.obs, chosen=(found.history(), plan.branch, chosen.id), adata=adata, applied=applied, held=computed_names.of,
    )
    columns = ShownColumns(adata).names
    known = known_cells(
        saved_on=saved_on, cells_value=raw[CELLS_DOMAIN], shown=shown, n_obs=int(adata.n_obs), step=chosen.id,
        column_of=names_in(decided=[], columns=columns).column_of,
    )
    mapping = {key: value for key, value in found.dataset_fingerprint["dataMapping"].items() if key != MODALITY_KEY}
    decided = decide_computed(
        computed_value, adata, carried, overwrite=False, earlier=earlier_names(columns, applied), field_keys=own_field_keys(overlays),
    )
    names = names_in(decided=decided, columns=ShownColumns(adata, computed_obs_columns(decided)).names)
    candidates = [
        *_plan_highlights(raw[HIGHLIGHTS_DOMAIN], n_obs=int(adata.n_obs), index=adata.obs_names, known=known),
        *_plan_user_fields(overlays["userFields"], shown, computed=partial(is_computed_field, raw.get(COMPUTED_DOMAIN)), mapping=mapping,
                           known=known, recolors=focused_recolors(raw.get(COLORS_DOMAIN), raw.get(VIEWS_DOMAIN)), names=names),
    ]
    left_out = {
        candidate.name: candidate.note for candidate in candidates
        if candidate.values is None and candidate.note is not None and candidate.note not in (DELETED_NOTE, PURGED_NOTE)
    }
    return [candidate for candidate in candidates if candidate.values is not None], _read_gene_sets(raw[GENE_SETS_DOMAIN]), left_out
