"""
The analysis results of a step that an apply writes into ``uns``.

A step's ``analysis`` value holds the results the viewer showed (the docked
panel's, then each window's). Applying the step writes each result of a kind
of :data:`ANALYSIS_KINDS` as its record -- a Marker genes result as scanpy's
``uns['rank_genes_groups']`` (:mod:`._rank_genes_groups`), an Enrichment result
as ``uns['enrichment']`` (:mod:`._enrichment`), the next of a kind under
``rank_genes_groups_2``, and so on -- as the web app's "Save AnnData with this
state…" (``app/history/exports/anndata-copy.js``,
``app/analysis/shared/analysis-records.js``) and cellucid-r's
``cellucid_apply_session()`` do; ``history_golden.expected.json``
(``apply.sequence``, ``apply.analyses``) pins the rows and the records.

- **Rows**, one ``analysis-result`` row a result (domain ``analysis``),
  before the domain's presentation row, whose note then says that the results
  went (``ANALYSIS_NOTE``). A key is the first of ``rank_genes_groups``,
  ``rank_genes_groups_2``, … that the object does not hold of its own (letter
  case folded) and that no computed element of the same apply writes. Its
  ``cells`` are the cells the result was computed on, an enrichment's those of
  the result it read. Its note says them when they are not every cell of the
  object, and the values it was tested on when they are not those its matrix
  stores.
- **Statuses**: ``write`` (the key is not one an earlier apply wrote);
  ``unchanged`` (an earlier apply wrote it, and it holds the same values:
  compared, not hashed); ``replace`` (other values, with ``overwrite``);
  ``not-applied``: other values without ``overwrite``, a result the
  session left out (Save… › Results: Compute on open), one of another
  layout, a group of no name, numbered clusters another run has replaced
  since; ``remove``: a result an earlier apply wrote, of numbered clusters
  this one writes others over.
- **What was written** is recorded in ``uns['cellucid']['analyses']`` (JSON
  text: a list of the history model's ``AppliedAnalysis``, ``{kind, key,
  code, provenance}``, the code the version of the app's behind it, the
  provenance the cells it was computed on, the matrix it read and the values
  it made of it; of numbered clusters, ``clusters`` too, which they are):
  :func:`analyses_applied` reads it.
"""

from __future__ import annotations

import json
import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any, Final

import numpy as np
import pandas as pd

from .. import _history_model as _model
from .. import _history_rules as _rules
from .._plural import plural
from ..data_mapping import shown_name
from ._analysis_codec import decode_analysis_result
from ._computed import ClustersAfter, _folded
from ._enrichment import (
    ENRICHMENT_KEY,
    check_enrichment,
    enrichment_computed_on,
    enrichment_of,
    groups_of_enrichment,
)
from ._groupings import GroupedBy, GroupingNames, TableOfGroups, renamed_grouping
from ._primitives import RoundTripError
from ._rank_genes_groups import (
    RANK_GENES_GROUPS_KEY,
    check_markers,
    group_of_no_column,
    groups_of_markers,
    markers_computed_on,
    nameless_group,
    nameless_group_note,
    rank_genes_groups_of,
    shares_left_out_note,
)
from ._records import applied_records

#: The plan row of an analysis result written in ``uns``.
ANALYSIS_RESULT_KIND: Final = "analysis-result"
#: The state domain analysis results are in.
ANALYSIS_DOMAIN: Final = "analysis"
#: Where the analysis results an apply wrote are recorded (``uns['cellucid']``, JSON text).
ANALYSES_KEY: Final = "analyses"
#: The layout of every analysis result payload this version reads.
ANALYSIS_RESULT_VERSION: Final = 2

#: The analyses' presentation row's note when a result went into ``uns`` (the web app's words).
ANALYSIS_NOTE: Final = (
    "The Marker genes and Enrichment results are written in uns; the other analyses' settings and results are presentation."
)
REPLACED_ANALYSIS_NOTE: Final = "Written by an earlier apply from another result; replaced."

#: A result's provenance's fields (``app/analysis/shared/result-provenance.js``) and its cells'.
_PROVENANCE_KEYS: Final = ("arrays", "cells", "code", "dataset", "genesBy", "genesReadFor", "mapping", "options", "pages", "values", "visible")
#: Beside them where something the result says was renamed since its run: what the run called it.
#: The result itself says the names of the session (``analysis/shared/result-names.js``).
_PROVENANCE_NAMES: Final = "names"
_PROVENANCE_CELLS_KEYS: Final = ("digest", "method", "of", "open", "seed")
#: The form of its ``code`` (``data/kept/result-code.js``).
_CODE: Final = re.compile(next(spec["pattern"] for key, _, spec, _ in _model.FIELDS["AppliedAnalysis"] if key == "code"))


@dataclass(frozen=True)
class AnalysisKind:
    """How the results of one analysis are written (the web app's
    ``ANALYSIS_RECORDS``): its ``title`` as its panel names it; the ``uns``
    ``key`` of its record; ``check``, what refuses a payload its record cannot
    be made of; ``computed_on``, the cells, the matrix and its values;
    ``grouped_by``, the column its groups are of, the table they are the
    columns of, or None; ``nameless``, the
    first group its record cannot name, or None; ``record_of``, the record
    itself, the last two by what the object calls those groups."""

    title: str
    key: str
    check: Callable[[Any], None]
    computed_on: Callable[[Mapping[str, Any]], dict[str, Any]]
    grouped_by: Callable[[Mapping[str, Any]], GroupedBy | TableOfGroups | None]
    nameless: Callable[[Mapping[str, Any], list[str] | None], str | None]
    record_of: Callable[..., dict[str, Any]]


#: The analyses whose results an object keeps in ``uns``, by the kind an envelope carries.
ANALYSIS_KINDS: Final[dict[str, AnalysisKind]] = {
    "markers": AnalysisKind(
        "Marker genes", RANK_GENES_GROUPS_KEY, check_markers, markers_computed_on, groups_of_markers, nameless_group, rank_genes_groups_of,
    ),
    # An enrichment names its groups in its rows, which take any text.
    "enrichment": AnalysisKind(
        "Enrichment", ENRICHMENT_KEY, check_enrichment, enrichment_computed_on, groups_of_enrichment, lambda _result, _names: None, enrichment_of,
    ),
}


def left_out_note(title: str) -> str:
    """Why a result a shared session left out is not written."""
    return (
        "Only its settings are here: the session left its result out (Save… › Results: Compute on open). "
        f"Run {title} again, then save the AnnData again."
    )


def unread_note(title: str) -> str:
    """Why a result not of the layout this version reads is not written."""
    return f"This {title} result is not one this version reads; run {title} again, then save the AnnData again."


def owned_analysis_note(key: str) -> str:
    return f"An earlier apply wrote uns['{key}'] from another result; overwrite replaces it."


def computed_on_note(cells: int, n_obs: int, gene_sample: bool) -> str:
    return f"Computed on {cells:,} of the {n_obs:,} {plural(n_obs, 'cell')}{' (the cells genes were read for)' if gene_sample else ''}."


def _total_words(total: float) -> str:
    """A total each cell is scaled to, exactly, its thousands grouped: ``10,000``, ``2,471.5`` (``targetSumWords``)."""
    from ..session import _js_number

    text = _js_number(total)
    if "e" in text:
        return text
    whole, point, decimals = text.partition(".")
    return f"{int(whole):,}{point}{decimals}"


def tested_on_note(provenance: Mapping[str, Any]) -> str | None:
    """The values a result was tested on, from its record's provenance; None for the values as the matrix stores them."""
    values = provenance["values"]
    if values is None:
        return None
    matrix, modality = provenance["matrix"], provenance["modality"]
    name = f"layers['{matrix.removeprefix('layer:')}']" if matrix.startswith("layer:") else "raw.X" if matrix == "raw" else matrix
    read = name if modality is None else f"mod['{modality}'].{name}"
    if not values["normalize"]:
        return f"Tested on {read} after log1p."
    if values["target"]["rule"] == "clr":
        return f"Tested on the CLR of {read}."
    total = _total_words(values["target"]["sum"])
    if values["target"]["rule"] == "median":
        total = f"the median ({total})"
    by = "" if values["totals"] is None else f" by obs['{values['totals']}']"
    return f"Tested on {read} normalized to {total}{by}{', then log1p' if values['log1p'] else ''}."


def fold_change_note(provenance: Mapping[str, Any]) -> str | None:
    """What the fold changes of a result are made of, from its record's
    provenance, where a reader of the object could take them for others: a
    log1p undone that the object's file does not record, or none undone, and
    whether somebody said it."""
    change = provenance["fold_change"]
    if change is None:
        return None
    said = ", as set in Cellucid's Data mapping" if change["by"] == "set" else ""
    if change["mode"] == "stored":
        return (
            "Its fold changes are the log2 ratio of the means of the values as tested: "
            f"no log1p was undone{said}."
        )
    if change["mode"] == "log1p" and change["by"] == "set":
        from ..session import _js_number

        base = "e" if change["base"] is None else _js_number(change["base"])
        return f"Its fold changes undo log1p (base {base}){said}; the file does not say it."
    if change["mode"] == "log1p" and change["by"] == "assumed":
        return (
            "Its fold changes undo log1p (base e), which the file does not record: the values are not counts "
            "and were taken for log1p ones, as scanpy takes them."
        )
    return None


# ---------------------------------------------------------------------------
# A result as a session holds it


def is_left_out(value: Any) -> bool:
    """Whether a session's result is the record of one left out of a share:
    exactly ``kind``, ``leftOut: true`` and ``provenance``."""
    return (
        isinstance(value, Mapping) and value.get("leftOut") is True and isinstance(value.get("kind"), str)
        and sorted(value) == ["kind", "leftOut", "provenance"]
    )


def _check_provenance(value: Any, kind: str) -> None:
    """What a result was computed on, as the web app checks it before reading the result."""
    if not isinstance(value, Mapping) or sorted(value.keys() - {_PROVENANCE_NAMES}) != sorted(_PROVENANCE_KEYS):
        raise RoundTripError("apply-result-keys", f"A {kind} result's provenance must hold exactly " + ", ".join(_PROVENANCE_KEYS))
    if not isinstance(value["code"], str) or not _CODE.fullmatch(value["code"]):
        raise RoundTripError("apply-result-provenance", f"A {kind} result's provenance must name the code behind it, each method with its fingerprint")
    if not isinstance(value.get(_PROVENANCE_NAMES, {}), Mapping):
        raise RoundTripError("apply-result-provenance", f"A {kind} result's provenance names must hold what its run called what was renamed since")
    cells = value["cells"]
    if cells is None:
        return
    if not isinstance(cells, Mapping) or sorted(cells) != sorted(_PROVENANCE_CELLS_KEYS):
        raise RoundTripError("apply-result-keys", f"A {kind} result's provenance cells must hold exactly " + ", ".join(_PROVENANCE_CELLS_KEYS))
    for key in ("open", "of"):
        count = cells[key]
        if not isinstance(count, int) or isinstance(count, bool) or count < 0:
            raise RoundTripError("apply-result-provenance", f"A {kind} result's provenance cells {key} must be a count")
    if cells["digest"] is not None and not isinstance(cells["digest"], str):
        raise RoundTripError("apply-result-provenance", f"A {kind} result's provenance cells digest must be text or null")


def read_result(envelope: Any, kind: str) -> dict[str, Any]:
    """The result an envelope of ``kind`` holds (``readResultEnvelope``),
    decoded, its envelope, its provenance and what its record is made of
    checked."""
    if not isinstance(envelope, Mapping) or sorted(envelope) != ["kind", "payload", "provenance", "version"]:
        raise RoundTripError("apply-result-keys", f"A {kind} result must hold exactly kind, version, payload and provenance")
    _check_provenance(envelope["provenance"], kind)
    if envelope["kind"] != kind:
        raise RoundTripError("apply-result-kind", f"A {envelope['kind']} result cannot be read as a {kind} result")
    if envelope["version"] != ANALYSIS_RESULT_VERSION:
        raise RoundTripError("apply-result-version", f"{kind} result version {envelope['version']} is not one this version reads (expected {ANALYSIS_RESULT_VERSION})")
    result: dict[str, Any] = decode_analysis_result(envelope["payload"], f"{kind} result")
    ANALYSIS_KINDS[kind].check(result)
    return result


def _values_read(record: Mapping[str, Any] | None) -> dict[str, Any] | None:
    """The values a result was computed from (the web app's ``ValuesRecord``) as its record's
    provenance says them (the model's ``AnalysisValues``); None for the values as stored."""
    if record is None:
        return None
    target = record["target"]
    return {
        "normalize": record["normalize"], "log1p": record["log1p"],
        "target": None if target is None else {key: target[key] for key in ("rule", "sum", "cells")},
        "totals": record["field"],
    }


# ---------------------------------------------------------------------------
# The same record, compared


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


def _same_text(held: Any, planned: list[Any]) -> bool:
    """A list of text, as an object holds it after a write (a list) and after a file is read back (an array)."""
    return isinstance(held, (list, tuple, np.ndarray)) and [str(item) for item in held] == [str(item) for item in planned]


def same_record(held: Any, planned: Any) -> bool:
    """Whether the object's record under a key is the one planned: mappings
    of the same keys, record arrays of the same fields and data frames of the
    same rows and columns holding the same values, the same text, numbers and
    lists of text (as an object holds them after a write and after ``.h5ad``
    or Zarr read them back)."""
    if isinstance(planned, Mapping):
        return isinstance(held, Mapping) and sorted(held) == sorted(planned) and all(same_record(held[key], value) for key, value in planned.items())
    if isinstance(planned, pd.DataFrame):
        return (
            isinstance(held, pd.DataFrame) and [str(name) for name in held.columns] == list(planned.columns)
            and [str(name) for name in held.index] == list(planned.index)
            and all(_same_values(held[name].to_numpy(), planned[name].to_numpy()) for name in planned.columns)
        )
    if isinstance(planned, np.ndarray) and planned.dtype.names is not None:
        array = None if isinstance(held, pd.DataFrame) or not hasattr(held, "dtype") else np.asarray(held)
        return (
            array is not None and array.shape == planned.shape and array.dtype.names == planned.dtype.names
            and all(_same_values(array[name], planned[name]) for name in planned.dtype.names)
        )
    if isinstance(planned, (list, np.ndarray)):
        return _same_text(held, list(planned))
    return bool(held == planned)


# ---------------------------------------------------------------------------
# The plan


def analyses_applied(adata: Any) -> list[dict[str, Any]]:
    """The analysis results applied to an object or saved into its file
    (``uns['cellucid']['analyses']``), oldest first: each the history model's
    ``AppliedAnalysis`` as JSON: ``kind`` (``markers``, a Marker genes result,
    written as scanpy's ``rank_genes_groups``; ``enrichment``, an Enrichment
    result, written as its settings, its gene sets or network and a table),
    ``key``, its key in ``uns``, ``code``, the version of Cellucid's code
    behind it (each method, the analysis's own and those of the computed
    results it read, with the fingerprint of its code: another fingerprint
    is another version), ``clusters``, where its groups are numbered clusters
    a computation wrote (``groups``, the ``obs`` column; ``of``, the digest of
    its values then: another run has other clusters under the same numbers),
    and ``provenance``, what it was computed on (an
    enrichment: what the result it read was):

    - ``cells``, how many cells; ``scope``, the digest of the cells the
      viewer had open, None when every cell was; ``gene_sample``, whether
      they were the cells genes were read for;
    - ``matrix``, the matrix it read (``X``, ``raw`` or ``layer:<name>``),
      and ``modality``, a MuData's whose matrix that was, else None;
    - ``values``, what it made of that matrix before the test: None for the
      values as stored, else ``normalize`` (each cell scaled to a total),
      ``log1p`` (then the natural log of 1 + x), ``target`` (that total:
      ``rule``, ``sum`` and ``cells``) and ``totals`` (the ``obs`` column
      each cell's own total was read from, None when it was the sum of the
      cell's row, as scanpy takes it);
    - ``fold_change``, what the fold changes are made of: ``mode``
      (``log1p``, undone before the ratio of the means; ``stored``, the
      ratio of the means of the values as tested, no log1p undone),
      ``base`` (the log1p's, None for e) and ``by``, why: ``run`` (the test
      took the log1p itself), ``values`` or ``record`` (the matrix's own
      values, or the file's ``uns['log1p']``, say what they are),
      ``assumed`` (the file does not say: values that are not counts were
      taken for log1p ones, as scanpy takes them), ``negative`` (not taken
      so, since some are below 0), ``set`` (in the viewer's data mapping) or
      ``chosen`` (in the analysis's form); None where it is not known. None
      for an enrichment of gene programs, whose loadings are no change.

    A test of counts reads them normalized and log1p, which scanpy's own
    ``params`` cannot say, so a rerun needs those values first.

    Parameters
    ----------
    adata : anndata.AnnData or mudata.MuData
        The object (a MuData keeps the record in its global ``uns``).

    Returns
    -------
    list of dict

    Raises
    ------
    RoundTripError
        ``adata.uns`` or ``adata.uns['cellucid']`` is not a dictionary, or
        the record is not one this version reads (another version wrote it,
        or it was changed): the message says how to delete it.

    Examples
    --------
    The strongest set of each group of an enrichment, with its genes::

        table = adata.uns["enrichment"]["table"]
        table.groupby("group", sort=False).head(1)[["group", "set", "nes", "padj", "genes"]]

    Repeat a Wilcoxon result of the counts in ``X`` in scanpy, one whose
    ``params["cellucid_pvals"]`` is ``normal`` or ``normal_tie`` (scanpy has
    no exact test: under ``exact`` it gives other scores and p-values). Two
    lines make the values it was tested on (with ``layer=`` for a layer)::

        tested = cellucid.analyses_applied(adata)[0]["provenance"]["values"]
        params = adata.uns["rank_genes_groups"]["params"]

        again = adata.copy()
        sc.pp.normalize_total(again, target_sum=tested["target"]["sum"])
        sc.pp.log1p(again)
        sc.tl.rank_genes_groups(again, params["groupby"], reference=params["reference"],
                                method=params["method"], tie_correct=params["tie_correct"], use_raw=False)

    With ``tested["totals"]`` an ``obs`` column, its totals scale the cells,
    not the rows' own sums, so this line takes the place of the first::

        again.X = scipy.sparse.diags(tested["target"]["sum"] / adata.obs[tested["totals"]].to_numpy()) @ adata.X

    A result of proteins (``tested["target"]["rule"]`` is ``clr``) was tested
    on their centered log ratio within each cell, muon's
    ``mu.prot.pp.clr(again, axis=1)``, in place of both lines.
    """
    return applied_records(getattr(adata, "uns", None), ANALYSES_KEY, "AppliedAnalysis")


def results_of(value: Any) -> list[Any]:
    """The results of an ``analysis`` value that an apply writes, in its
    order: the docked panel's by :data:`ANALYSIS_KINDS`, then each window's,
    window 1 first (each an envelope, or the record of one left out)."""
    if not isinstance(value, Mapping):
        return []
    docked = value.get("docked")
    modes = docked.get("modes") if isinstance(docked, Mapping) else None

    def of(holders: Any) -> list[Any]:
        results = [holder.get("result") for holder in holders if isinstance(holder, Mapping)]
        return [result for result in results if isinstance(result, Mapping) and result.get("kind") in ANALYSIS_KINDS]

    order = list(ANALYSIS_KINDS)
    return [*sorted(of((modes or {}).values()), key=lambda result: order.index(result["kind"])), *of(value.get("windows") or [])]


@dataclass(frozen=True)
class _AnalysesPlan:
    """The analysis-result rows of a plan, the records to write by ``uns``
    key, the keys of those it takes off the object, and what
    ``uns['cellucid']['analyses']`` becomes (JSON text; None: as it is)."""

    rows: list[dict[str, Any]]
    uns: dict[str, dict[str, Any]]
    removes: list[str]
    record: str | None


def plan_analyses(
    value: Any,
    adata: Any,
    *,
    overwrite: bool,
    taken: list[str],
    id_of: Callable[[bool], Callable[[str], str]],
    names: GroupingNames,
    clusters: ClustersAfter,
    names_of: Callable[[GroupedBy | TableOfGroups], tuple[str | None, list[str]]],
) -> _AnalysesPlan:
    """One ``analysis-result`` row a result of a step's ``analysis`` value
    that an apply writes, and the records it writes for them.

    ``taken`` is the root ``uns`` keys the rest of the apply writes;
    ``id_of(mapped)`` a gene's ``var`` index name from its name in a result,
    ``mapped`` when that read the mapped matrix, whose genes the data mapping
    names; ``names`` what the object's own records call columns and their
    categories once the apply is made: one it holds is compared as the apply
    leaves it; ``names_of`` what the column a result's groups are of and those
    groups are called there (:func:`._groupings.group_names_of`).

    A result whose groups are numbered clusters is written only beside those
    (``clusters``), and its entry in the object's record says which they are:
    the apply that writes others over them takes it off the object
    (``remove``).
    """
    earlier = analyses_applied(adata)
    listed = {entry["key"]: entry for entry in earlier}
    own = {_folded(str(key)) for key in adata.uns if str(key) not in listed}
    used = {_folded(key) for key in taken}
    n_obs = int(adata.n_obs)
    rows: list[dict[str, Any]] = []
    uns: dict[str, dict[str, Any]] = {}
    wrote: dict[str, dict[str, Any]] = {}
    # By key, the clusters of each result the object holds already, as the step says them.
    same: dict[str, dict[str, str] | None] = {}

    def next_key(first: str) -> str:
        number = 1
        while True:
            key = first if number == 1 else f"{first}_{number}"
            number += 1
            if _folded(key) in own or _folded(key) in used:
                continue
            used.add(_folded(key))
            return key

    def row(name: str, status: str, note: str | None = None, cells: int | None = None) -> dict[str, Any]:
        return {"kind": ANALYSIS_RESULT_KIND, "domain": ANALYSIS_DOMAIN, "name": f"uns/{name}", "column": None, "from": [],
                "cells": cells, "status": status, "note": note}

    for envelope in results_of(value):
        name = str(envelope["kind"])
        kind = ANALYSIS_KINDS[name]
        if is_left_out(envelope):
            rows.append(row(kind.key, "not-applied", left_out_note(kind.title)))
            continue
        try:
            result = read_result(envelope, name)
        except ValueError:
            rows.append(row(kind.key, "not-applied", unread_note(kind.title)))
            continue
        read = kind.computed_on(result)
        cells, gene_sample = read["cells"], read["geneSample"]
        grouped = kind.grouped_by(result)
        column = grouped.column if isinstance(grouped, GroupedBy) else None
        read_of = None if column is None else column.get("of")
        others = None if column is None else clusters.read(shown_name(column["key"], column["modality"]), read_of)
        if others is not None:
            rows.append(row(kind.key, "not-applied", others, cells))
            continue
        groupby, group_names = (None, None) if grouped is None else names_of(grouped)
        nameless = kind.nameless(result, group_names)
        if nameless is not None:
            rows.append(row(kind.key, "not-applied", nameless_group_note(nameless), cells))
            continue
        record = kind.record_of(result, id_of=id_of(read["mapped"]), groupby=groupby, group_names=group_names)
        unnamed = group_of_no_column(record)
        if unnamed is not None:
            for shares in ("pts", "pts_rest"):
                record.pop(shares, None)
        left_out = None if unnamed is None else shares_left_out_note(unnamed)
        numbered = None if groupby is None or read_of is None else {"groups": groupby, "of": read_of}
        key = next_key(kind.key)
        opened = envelope["provenance"]["cells"]
        provenance = {
            "cells": cells,
            "scope": None if opened is None or opened["open"] == opened["of"] else opened["digest"],
            "gene_sample": gene_sample,
            "matrix": read["matrix"],
            "modality": read["modality"],
            "values": _values_read(read["values"]),
            "fold_change": None if read["foldChange"] is None else {key: read["foldChange"][key] for key in ("mode", "base", "by")},
        }
        computed_on = " ".join(note for note in (
            None if cells == n_obs else computed_on_note(cells, n_obs, gene_sample),
            tested_on_note(provenance),
            fold_change_note(provenance),
            left_out,
        ) if note is not None) or None
        if key not in listed:
            status, note = "write", computed_on
        elif same_record(renamed_grouping(adata.uns.get(key), names.columns, names.held), record):
            same[key] = numbered
            rows.append(row(key, "unchanged", computed_on, cells))
            continue
        elif overwrite:
            status, note = "replace", " ".join(filter(None, (REPLACED_ANALYSIS_NOTE, left_out)))
        else:
            rows.append(row(key, "not-applied", owned_analysis_note(key), cells))
            continue
        uns[key] = record
        wrote[key] = {
            "kind": name, "key": key, "code": envelope["provenance"]["code"], "provenance": provenance,
            **({} if numbered is None else {"clusters": numbered}),
        }
        rows.append(row(key, status, note, cells))
    # What the object holds from an earlier apply, by clusters this one writes others over, is taken off it.
    removes: list[str] = []
    entries: list[dict[str, Any]] = []
    for entry in earlier:
        key, was = entry["key"], entry.get("clusters")
        if key in wrote:
            entries.append(wrote[key])
            continue
        now = same[key] if key in same else _clusters_named(entry, names.columns)
        note = clusters.held(was["groups"], was["of"]) if was is not None and key not in same and key in adata.uns else None
        if note is not None:
            rows.append(row(key, "remove", note))
            removes.append(key)
        elif now == was:
            entries.append(entry)
        else:
            entries.append({**{field: value for field, value in entry.items() if field != "clusters"}, **({} if now is None else {"clusters": now})})
    if not wrote and entries == earlier:
        return _AnalysesPlan(rows=rows, uns=uns, removes=removes, record=None)
    entries.extend(entry for key, entry in wrote.items() if key not in listed)
    return _AnalysesPlan(rows=rows, uns=uns, removes=removes, record=_analyses_text(entries))


def analyses_renamed(adata: Any, columns: Mapping[str, str]) -> str | None:
    """``uns['cellucid']['analyses']`` where columns get new names (``columns``)
    and nothing else changes: each result's clusters by the name of their
    column then. None: the record stays as it is."""
    earlier = analyses_applied(adata)
    entries = [entry if "clusters" not in entry else {**entry, "clusters": _clusters_named(entry, columns)} for entry in earlier]
    return None if entries == earlier else _analyses_text(entries)


def _clusters_named(entry: Mapping[str, Any], columns: Mapping[str, str]) -> dict[str, Any] | None:
    """An entry's numbered clusters, their column by its name in ``columns``; None of categories with names of their own."""
    clusters = entry.get("clusters")
    return None if clusters is None else {**clusters, "groups": columns.get(clusters["groups"], clusters["groups"])}


def _analyses_text(entries: list[dict[str, Any]]) -> str:
    for index, entry in enumerate(entries):
        _rules.check_record("AppliedAnalysis", entry, f"analyses[{index}]")
    return json.dumps(entries, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
