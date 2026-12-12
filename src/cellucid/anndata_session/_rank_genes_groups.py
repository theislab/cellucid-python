"""
Marker genes results of a step, written as scanpy keeps them.

A step's ``analysis`` value holds the results the viewer showed (the docked
panel's, then each window's). Applying the step writes each Marker genes
result as scanpy's ``uns['rank_genes_groups']`` -- the record
``sc.tl.rank_genes_groups(..., pts=True)`` writes and
``sc.get.rank_genes_groups_df`` and ``sc.pl.rank_genes_groups`` read -- the
next under ``rank_genes_groups_2``, and so on, as the web app's "Save
AnnData with this state…" (``app/history/exports/anndata-copy.js``,
``app/analysis/shared/rank-genes-groups.js``) and cellucid-r's
``cellucid_apply_session()`` do; ``history_golden.expected.json``
(``apply.sequence``, ``apply.analyses``) pins the rows and the records.

- **The record.** ``params`` (``groupby``, ``reference``: ``rest`` or the
  reference group's name, ``method`` and ``corr_method`` in scanpy's words
  (:func:`scanpy_names`, the web app's table as a shared file),
  ``use_raw``, and ``layer`` when the result read a layer); ``names``,
  ``scores``, ``logfoldchanges``, ``pvals``, ``pvals_adj``: record arrays
  (``np.recarray``), one field a tested group (its name), one row a gene. A
  group's rows are its tested genes by score, highest first (a tie to the
  gene first in the dataset), then the genes it has no test for in dataset
  order with NaN statistics, so every group has a row for every gene.
  ``names`` holds each gene's ``var`` index name; ``scores`` and
  ``logfoldchanges`` are ``float32``, the p-values ``float64``, ``names``
  fixed-width text (``<U<n>``, its longest name). ``pts`` (and ``pts_rest``
  against the rest) is a data frame of the genes by the tested groups: the
  share of a group's cells (of the rest's) in which the gene is not zero.
- **Rows**, one ``analysis-result`` row a result (domain ``analysis``),
  before the domain's presentation row, whose note then says the marker
  genes went (``ANALYSIS_NOTE``). A key is the first of
  ``rank_genes_groups``, ``rank_genes_groups_2``, … that the object does
  not hold of its own (letter case folded) and that no computed element of
  the same apply writes. Its ``cells`` are the cells the result was computed
  on, its note saying so when they are not every cell of the object.
- **Statuses**: ``write`` (the key is not one an earlier apply wrote);
  ``unchanged`` (an earlier apply wrote it, and it holds the same values:
  compared, not hashed); ``replace`` (other values, with ``overwrite``);
  ``not-applied``: other values without ``overwrite``, a result the
  session left out (Share › Results: Compute on open), one of another
  layout, a group no file can name, a gene named twice.
- **What was written** is recorded in ``uns['cellucid']['analyses']`` (JSON
  text: a list of the history model's ``AppliedAnalysis``, ``{kind, key,
  provenance}``, the provenance the cells it was computed on):
  :func:`analyses_applied` reads it.
"""

from __future__ import annotations

import json
import unicodedata
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from functools import cache
from importlib import resources
from typing import Any, Final

import numpy as np
import pandas as pd

from .. import _history_rules as _rules
from .._plural import plural
from ._analysis_codec import decode_analysis_result

#: The ``uns`` key scanpy keeps the record under; a second is numbered (``rank_genes_groups_2``).
RANK_GENES_GROUPS_KEY: Final = "rank_genes_groups"
#: The plan row of an analysis result written as scanpy keeps it.
ANALYSIS_RESULT_KIND: Final = "analysis-result"
#: The state domain analysis results are in.
ANALYSIS_DOMAIN: Final = "analysis"
#: Where the analysis results an apply wrote are recorded (``uns['cellucid']``, JSON text).
ANALYSES_KEY: Final = "analyses"
#: The layout of every analysis result payload this version reads.
ANALYSIS_RESULT_VERSION: Final = 2

#: The analyses' presentation row's note when a Marker genes result went as scanpy keeps it (the web app's words).
ANALYSIS_NOTE: Final = (
    "The marker gene results are written as uns['rank_genes_groups']; the other analyses' settings and results are presentation."
)
#: Why a Marker genes result a shared session left out is not written.
ANALYSIS_LEFT_OUT_NOTE: Final = (
    "Only its settings are here: the session left its result out (Share › Results: Compute on open). "
    "Run Marker genes again, then save the AnnData again."
)
#: Why a Marker genes result not of the layout this version reads is not written.
ANALYSIS_UNREAD_NOTE: Final = "This Marker genes result is not one this version reads; run Marker genes again, then save the AnnData again."
REPLACED_ANALYSIS_NOTE: Final = "Written by an earlier apply from another result; replaced."

#: A result's provenance's fields (``app/analysis/shared/result-provenance.js``) and its cells'.
_PROVENANCE_KEYS: Final = ("cells", "dataset", "genesReadFor", "mapping", "options", "pages", "values", "visible")
_PROVENANCE_CELLS_KEYS: Final = ("digest", "method", "of", "open", "seed")


@cache
def scanpy_names() -> dict[str, dict[str, str]]:
    """Cellucid's test (``metadata.method``) and multiple-testing correction
    (``metadata.correction``) in scanpy's words (``params.method``,
    ``params.corr_method``): ``{"methods": {...}, "corrections": {...}}``,
    ``rank_genes_groups_names.json`` (the web app's ``SCANPY_METHODS`` and
    ``SCANPY_CORRECTIONS``, shipped with the package)."""
    text = resources.files("cellucid").joinpath("rank_genes_groups_names.json").read_text(encoding="utf-8")
    document = json.loads(text)
    if (
        not isinstance(document, dict) or document.get("schema") != 1
        or not all(isinstance(document.get(table), dict) for table in ("methods", "corrections"))
    ):
        raise ValueError("rank_genes_groups_names.json is not the table of scanpy's names this version reads (schema 1); update the package.")
    return {"methods": document["methods"], "corrections": document["corrections"]}


def _scanpy_name(table: str, value: Any) -> str | None:
    """``value``'s row of one of :func:`scanpy_names`' tables, or None."""
    return scanpy_names()[table].get(value) if isinstance(value, str) else None


def owned_analysis_note(key: str) -> str:
    return f"An earlier apply wrote uns['{key}'] from another result; overwrite replaces it."


def unwritable_group_note(group: str) -> str:
    return (
        f'The group "{group}" cannot be a column name in a file (a / \\ < > : " | ? *, a name a file system reserves, '
        "or one that differs from another group only in letter case): rename the category, then run Marker genes again."
    )


def twice_gene_note(gene: str) -> str:
    return f'The gene "{gene}" is named twice in the var names of the matrix it read; scanpy\'s record names each gene once.'


def computed_on_note(cells: int, n_obs: int, gene_sample: bool) -> str:
    return f"Computed on {cells:,} of the {n_obs:,} {plural(n_obs, 'cell')}{' (the cells genes were read for)' if gene_sample else ''}."


def _folded(name: str) -> str:
    """Two names a file system takes for one folder share this (the web app's ``folderKey``)."""
    return unicodedata.normalize("NFC", name).lower()


# ---------------------------------------------------------------------------
# A Marker genes result


def is_left_out(value: Any) -> bool:
    """Whether a session's result is the record of one left out of a share:
    exactly ``kind``, ``leftOut: true`` and ``provenance``."""
    return (
        isinstance(value, Mapping) and value.get("leftOut") is True and isinstance(value.get("kind"), str)
        and sorted(value) == ["kind", "leftOut", "provenance"]
    )


def _check_provenance(value: Any) -> None:
    """What a result was computed on, as the web app checks it before reading the result."""
    if not isinstance(value, Mapping) or sorted(value) != sorted(_PROVENANCE_KEYS):
        raise ValueError("A markers result's provenance must hold exactly " + ", ".join(_PROVENANCE_KEYS))
    cells = value["cells"]
    if cells is None:
        return
    if not isinstance(cells, Mapping) or sorted(cells) != sorted(_PROVENANCE_CELLS_KEYS):
        raise ValueError("A markers result's provenance cells must hold exactly " + ", ".join(_PROVENANCE_CELLS_KEYS))
    for key in ("open", "of"):
        count = cells[key]
        if not isinstance(count, int) or isinstance(count, bool) or count < 0:
            raise ValueError(f"A markers result's provenance cells {key} must be a count")
    if cells["digest"] is not None and not isinstance(cells["digest"], str):
        raise ValueError("A markers result's provenance cells digest must be text or null")


def read_markers_result(envelope: Any) -> dict[str, Any]:
    """The Marker genes result an envelope holds (``readResultEnvelope``):
    ``{stats, metadata}`` decoded, its envelope and provenance checked."""
    if not isinstance(envelope, Mapping) or sorted(envelope) != ["kind", "payload", "provenance", "version"]:
        raise ValueError("A markers result must hold exactly kind, version, payload and provenance")
    _check_provenance(envelope["provenance"])
    if envelope["kind"] != "markers":
        raise ValueError(f"A {envelope['kind']} result cannot be read as a markers result")
    if envelope["version"] != ANALYSIS_RESULT_VERSION:
        raise ValueError(f"markers result version {envelope['version']} is not one this version reads (expected {ANALYSIS_RESULT_VERSION})")
    result = decode_analysis_result(envelope["payload"], "markers result")
    if not isinstance(result, dict) or not isinstance(result.get("stats"), dict) or not isinstance(result.get("metadata"), dict):
        raise ValueError("A markers result must hold its statistics and its metadata")
    return result


def markers_computed_on(result: Mapping[str, Any]) -> tuple[int, bool]:
    """The cells a Marker genes result was computed on, and whether they
    were the cells genes were read for (a cell-major file's gene sample).
    Against the rest, every cell of its groups; against a group, the tested
    groups' cells and that group's."""
    groups = result["stats"]["groups"]
    against = any(group.get("reference") is True for group in groups)
    cells = sum(
        int(group["cellCount"]) for group in groups
        if not against or group.get("tested") is True or group.get("reference") is True
    )
    return cells, result["metadata"].get("geneSample") is not None


def _row_order(scores: np.ndarray, p_values: np.ndarray) -> tuple[list[int], int]:
    """A group's rows: its tested genes (a p-value) by score, highest first,
    a tie (or a score that is not a number) to the gene first in the
    dataset; then the genes it has no test for, in dataset order."""
    tested = [gene for gene in range(p_values.size) if not np.isnan(p_values[gene])]
    untested = [gene for gene in range(p_values.size) if np.isnan(p_values[gene])]

    def score(gene: int) -> float:
        value = float(scores[gene])
        return -np.inf if np.isnan(value) else value

    tested.sort(key=lambda gene: (-score(gene), gene))
    return [*tested, *untested], len(tested)


def _in_order(dtype: str, values: Any, order: list[int], tested: int) -> np.ndarray:
    """A statistic of one group in row order: its tested genes' values, NaN for the rest."""
    source = np.asarray(values, dtype=np.float64)
    out = np.full(len(order), np.nan, dtype=dtype)
    out[:tested] = source[order[:tested]]
    return out


def _records(fields: list[tuple[str, np.ndarray]]) -> np.recarray:
    """A record array of one field a group (its values, in order); text as
    fixed-width ``<U<n>`` of its longest value, as the web app's copy writes
    it to Zarr."""
    arrays = []
    for _, values in fields:
        if values.dtype.kind in ("U", "O"):
            width = max([1, *(len(str(value)) for value in values)])
            arrays.append(np.asarray(values, dtype=f"<U{width}"))
        else:
            arrays.append(values)
    dtype = np.dtype([(name, array.dtype) for (name, _), array in zip(fields, arrays, strict=True)])
    return np.rec.fromarrays(arrays, dtype=dtype)


def _tested_groups(result: Mapping[str, Any]) -> list[tuple[int, str]]:
    """The groups a result tested, each by its place among the result's groups and its name as text."""
    return [(index, str(group["groupName"])) for index, group in enumerate(result["stats"]["groups"]) if group.get("tested") is True]


def unwritable_note(result: Mapping[str, Any], id_of: Callable[[str], str]) -> str | None:
    """Why a result's record cannot be written as a file holds it, or None:
    a group's ``pts`` column is a path, so it must be a name every file
    system takes and differ from every other by more than letter case; a
    data frame's index names each gene once."""
    from ..prepare_data._inputs import require_element_key

    folded: set[str] = set()
    for _, group in _tested_groups(result):
        try:
            require_element_key(group, "The group")
        except (TypeError, ValueError):
            return unwritable_group_note(group)
        if _folded(group) in folded or group == "_index":
            return unwritable_group_note(group)
        folded.add(_folded(group))
    seen: set[str] = set()
    for gene in (id_of(str(name)) for name in result["stats"]["genes"]):
        if gene in seen:
            return twice_gene_note(gene)
        seen.add(gene)
    return None


def rank_genes_groups_of(
    result: Mapping[str, Any], *, matrix: str, id_of: Callable[[str], str], groupby: str | None = None,
) -> dict[str, Any]:
    """The record ``uns['rank_genes_groups']`` of a Marker genes result
    (``rankGenesGroupsOf``), of a result :func:`unwritable_note` takes.

    Parameters
    ----------
    result : Mapping
        ``{stats, metadata}`` (:func:`read_markers_result`).
    matrix : str
        The matrix the result read: ``X``, ``raw`` or ``layer:<name>``.
    id_of : Callable
        A gene's ``var`` index name from the name the result holds (the
        name the data mapping shows).
    groupby : str, optional
        The ``obs`` column the result grouped by as the object written
        names it (a column the same apply renames, or an earlier one did:
        :func:`._groupings.column_names_after`); the result's own
        ``groupBy`` by default.

    Raises
    ------
    ValueError
        A test or a correction scanpy has no name for.
    """
    stats, metadata = result["stats"], result["metadata"]
    method = _scanpy_name("methods", metadata.get("method"))
    if method is None:
        raise ValueError(f"A Marker genes result tested with {metadata.get('method')!r} has no scanpy name.")
    corr_method = _scanpy_name("corrections", metadata.get("correction"))
    if corr_method is None:
        raise ValueError(f"A Marker genes result corrected with {metadata.get('correction')!r} has no scanpy name.")
    reference = next((group for group in stats["groups"] if group.get("reference") is True), None)
    params: dict[str, Any] = {
        "groupby": metadata["groupBy"] if groupby is None else groupby,
        "reference": "rest" if reference is None else str(reference["groupName"]),
        "method": method,
        "use_raw": matrix == "raw",
    }
    if matrix.startswith("layer:"):
        params["layer"] = matrix.removeprefix("layer:")
    params["corr_method"] = corr_method
    genes = [id_of(str(gene)) for gene in stats["genes"]]
    ids = np.asarray(genes, dtype=object)
    fields: dict[str, list[tuple[str, np.ndarray]]] = {"names": [], "scores": [], "logfoldchanges": [], "pvals": [], "pvals_adj": []}
    pts: dict[str, np.ndarray] = {}
    pts_rest: dict[str, np.ndarray] = {}
    for index, name in _tested_groups(result):
        order, tested = _row_order(np.asarray(stats["scoresByGroup"][index], dtype=np.float64),
                                   np.asarray(stats["pValuesByGroup"][index], dtype=np.float64))
        fields["names"].append((name, ids[order]))
        fields["scores"].append((name, _in_order("<f4", stats["scoresByGroup"][index], order, tested)))
        fields["logfoldchanges"].append((name, _in_order("<f4", stats["log2FoldChangeByGroup"][index], order, tested)))
        fields["pvals"].append((name, _in_order("<f8", stats["pValuesByGroup"][index], order, tested)))
        fields["pvals_adj"].append((name, _in_order("<f8", stats["adjustedPValuesByGroup"][index], order, tested)))
        # Cellucid's percents as scanpy's fractions.
        pts[name] = np.asarray(stats["pctInByGroup"][index], dtype=np.float64) / 100
        pts_rest[name] = np.asarray(stats["pctRefByGroup"][index], dtype=np.float64) / 100
    index_names = pd.Index(genes, dtype=object)
    record: dict[str, Any] = {"params": params, **{key: _records(listed) for key, listed in fields.items()}}
    record["pts"] = pd.DataFrame(pts, index=index_names, columns=pd.Index(list(pts), dtype=object), dtype=np.float64)
    if reference is None:
        record["pts_rest"] = pd.DataFrame(pts_rest, index=index_names, columns=pd.Index(list(pts_rest), dtype=object), dtype=np.float64)
    return record


# ---------------------------------------------------------------------------
# The same record, compared


def _same_array(held: Any, planned: np.ndarray) -> bool:
    if isinstance(held, pd.DataFrame) or not hasattr(held, "dtype"):
        return False
    array = np.asarray(held)
    if array.shape != planned.shape or array.dtype.names != planned.dtype.names:
        return False
    if planned.dtype.names is None:
        return _same_values(array, planned)
    return all(_same_values(array[name], planned[name]) for name in planned.dtype.names)


def _same_values(held: np.ndarray, planned: np.ndarray) -> bool:
    """One column the same: text equal as text, numbers equal at any width of
    one kind (``_history_rules.same_numbers``; NaN as NaN): an R object holds
    every float as a double, so what an R apply wrote of a float32 score
    reads back as that score."""
    if planned.dtype.kind in ("U", "O", "S"):
        return held.dtype.kind in ("U", "O", "S") and [str(value) for value in held] == [str(value) for value in planned]
    if {held.dtype.kind, planned.dtype.kind} <= set("fiu"):
        return _rules.same_numbers(held, planned)
    return held.dtype.kind == planned.dtype.kind and bool(np.array_equal(held, planned))


def same_record(held: Any, planned: Mapping[str, Any]) -> bool:
    """Whether the object's record under a key is the one planned: the same
    params, record arrays of the same fields holding the same values, data
    frames of the same genes and groups holding the same values (as an
    object holds it after a write and after ``.h5ad`` or Zarr read it
    back)."""
    if not isinstance(held, Mapping) or sorted(held) != sorted(planned):
        return False
    for key, value in planned.items():
        theirs = held[key]
        if isinstance(value, pd.DataFrame):
            if (
                not isinstance(theirs, pd.DataFrame) or [str(name) for name in theirs.columns] != list(value.columns)
                or [str(name) for name in theirs.index] != list(value.index)
                or not all(_same_values(theirs[name].to_numpy(), value[name].to_numpy()) for name in value.columns)
            ):
                return False
        elif isinstance(value, np.ndarray):
            if not _same_array(theirs, value):
                return False
        elif theirs != value:
            return False
    return True


# ---------------------------------------------------------------------------
# The plan


def analyses_applied(adata: Any) -> list[dict[str, Any]]:
    """The analysis results applied to an object or saved into its file as
    scanpy keeps them (``uns['cellucid']['analyses']``), oldest first: each
    the history model's ``AppliedAnalysis`` as JSON (``kind``: ``markers``;
    ``key``: its ``uns`` key; ``provenance``: the cells it was computed on,
    ``{cells, scope, gene_sample}``).

    Raises
    ------
    ValueError
        The record is not as an apply writes it.
    """
    uns = getattr(adata, "uns", None)
    record = uns.get("cellucid") if isinstance(uns, Mapping) else None
    text = record.get(ANALYSES_KEY) if isinstance(record, Mapping) else None
    if text is None:
        return []
    if not isinstance(text, str):
        raise ValueError("adata.uns['cellucid']['analyses'] must be JSON text (a list of analysis results).")
    try:
        entries = json.loads(text)
    except ValueError as error:
        raise ValueError("adata.uns['cellucid']['analyses'] is not JSON.") from error
    if not isinstance(entries, list):
        raise ValueError("adata.uns['cellucid']['analyses'] must be a list of analysis results.")
    for index, entry in enumerate(entries):
        try:
            _rules.check_record("AppliedAnalysis", entry, f"analyses[{index}]")
        except _rules.HistoryModelError as error:
            raise ValueError(f"adata.uns['cellucid']['analyses'] is not as an apply writes it: {error}.") from error
    return entries


def markers_results_of(value: Any) -> list[Any]:
    """The Marker genes results of an ``analysis`` value, in the order an
    apply writes them: the docked panel's, then each window's, window 1
    first (each an envelope, or the record of one left out)."""
    if not isinstance(value, Mapping):
        return []
    docked = value.get("docked")
    modes = docked.get("modes") if isinstance(docked, Mapping) else None
    results = [mode.get("result") if isinstance(mode, Mapping) else None for mode in (modes or {}).values()]
    results.extend(window.get("result") if isinstance(window, Mapping) else None for window in value.get("windows") or [])
    return [result for result in results if isinstance(result, Mapping) and result.get("kind") == "markers"]


@dataclass(frozen=True)
class _AnalysesPlan:
    """The analysis-result rows of a plan, the records to write by ``uns``
    key, and what ``uns['cellucid']['analyses']`` becomes (JSON text; None:
    as it is)."""

    rows: list[dict[str, Any]]
    uns: dict[str, dict[str, Any]]
    record: str | None


def plan_analyses(
    value: Any,
    adata: Any,
    *,
    overwrite: bool,
    matrix: str,
    taken: list[str],
    id_of: Callable[[str], Callable[[str], str]],
    names: Mapping[str, str] | None = None,
) -> _AnalysesPlan:
    """One ``analysis-result`` row a Marker genes result of a step's
    ``analysis`` value, and the records an apply writes for them.

    ``matrix`` is the matrix the step's data mapping reads (what a result of
    the mapped matrix read); ``taken`` the root ``uns`` keys the rest of the
    apply writes; ``id_of(matrix)`` a gene's ``var`` index name from its
    name in a result of that matrix; ``names`` the name each column a record
    names has once the apply is made (:func:`._groupings.column_names_after`):
    a record names the column it grouped by so, and one the object holds is
    compared as the apply leaves it.
    """
    from ._groupings import renamed_grouping

    names = {} if names is None else names
    earlier = analyses_applied(adata)
    listed = {entry["key"]: entry for entry in earlier}
    own = {_folded(str(key)) for key in adata.uns if str(key) not in listed}
    used = {_folded(key) for key in taken}
    n_obs = int(adata.n_obs)
    rows: list[dict[str, Any]] = []
    uns: dict[str, dict[str, Any]] = {}
    wrote: dict[str, dict[str, Any]] = {}

    def next_key() -> str:
        number = 1
        while True:
            key = RANK_GENES_GROUPS_KEY if number == 1 else f"{RANK_GENES_GROUPS_KEY}_{number}"
            number += 1
            if _folded(key) in own or _folded(key) in used:
                continue
            used.add(_folded(key))
            return key

    def row(name: str, status: str, note: str | None = None, cells: int | None = None) -> dict[str, Any]:
        return {"kind": ANALYSIS_RESULT_KIND, "domain": ANALYSIS_DOMAIN, "name": f"uns/{name}", "column": None, "from": [],
                "cells": cells, "status": status, "note": note}

    for envelope in markers_results_of(value):
        if is_left_out(envelope):
            rows.append(row(RANK_GENES_GROUPS_KEY, "not-applied", ANALYSIS_LEFT_OUT_NOTE))
            continue
        try:
            result = read_markers_result(envelope)
        except ValueError:
            rows.append(row(RANK_GENES_GROUPS_KEY, "not-applied", ANALYSIS_UNREAD_NOTE))
            continue
        read = matrix if result["metadata"].get("matrix") == "mapped" else str(result["metadata"]["matrix"])
        gene_id = id_of(read)
        cells, gene_sample = markers_computed_on(result)
        unwritable = unwritable_note(result, gene_id)
        if unwritable is not None:
            rows.append(row(RANK_GENES_GROUPS_KEY, "not-applied", unwritable, cells))
            continue
        grouped = str(result["metadata"]["groupBy"])
        record = rank_genes_groups_of(result, matrix=read, id_of=gene_id, groupby=names.get(grouped, grouped))
        key = next_key()
        opened = envelope["provenance"]["cells"]
        provenance = {
            "cells": cells,
            "scope": None if opened is None or opened["open"] == opened["of"] else opened["digest"],
            "gene_sample": gene_sample,
        }
        computed_on = None if cells == n_obs else computed_on_note(cells, n_obs, gene_sample)
        if key not in listed:
            status, note = "write", computed_on
        elif same_record(renamed_grouping(adata.uns.get(key), names), record):
            rows.append(row(key, "unchanged", computed_on, cells))
            continue
        elif overwrite:
            status, note = "replace", REPLACED_ANALYSIS_NOTE
        else:
            rows.append(row(key, "not-applied", owned_analysis_note(key), cells))
            continue
        uns[key] = record
        wrote[key] = {"kind": "markers", "key": key, "provenance": provenance}
        rows.append(row(key, status, note, cells))
    if not wrote:
        return _AnalysesPlan(rows=rows, uns=uns, record=None)
    entries = [wrote.get(entry["key"], entry) for entry in earlier]
    entries.extend(entry for key, entry in wrote.items() if key not in listed)
    for index, entry in enumerate(entries):
        _rules.check_record("AppliedAnalysis", entry, f"analyses[{index}]")
    return _AnalysesPlan(rows=rows, uns=uns, record=json.dumps(entries, ensure_ascii=False, allow_nan=False, separators=(",", ":")))
