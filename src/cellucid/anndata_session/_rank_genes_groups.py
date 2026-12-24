"""
A Marker genes result of a session as scanpy keeps one:
``uns['rank_genes_groups']``, the record ``sc.tl.rank_genes_groups(...,
pts=True)`` writes and ``sc.get.rank_genes_groups_df`` and
``sc.pl.rank_genes_groups`` read, as the web app
(``app/analysis/shared/rank-genes-groups.js``) and cellucid-r make it.
:mod:`._analyses` plans and writes it.

- ``params``: ``groupby``, ``reference`` (``rest`` or the reference group's
  name), ``method`` and ``corr_method`` in scanpy's words
  (:func:`scanpy_names`, the web app's table as a shared file),
  ``use_raw``, and ``layer`` when the result read a layer; for a Wilcoxon
  result also ``tie_correct``, whether ties count in its scores, as
  scanpy's argument says it, and ``cellucid_pvals``, its p-value
  convention: ``exact`` (its scores are the z of the exact p-values, which
  scanpy has no test for), ``normal`` or ``normal_tie``. scanpy has no word
  there for the values tested, which the record's provenance and its row's
  note say.
- ``names``, ``scores``, ``logfoldchanges``, ``pvals``, ``pvals_adj``:
  record arrays (``np.recarray``), one field a tested group (its name), one
  row a gene. A group's rows are its tested genes by score, highest first (a
  tie to the gene first in the dataset), then the genes it has no test for in
  dataset order with NaN statistics, so every group has a row for every gene.
  ``names`` holds each gene's ``var`` index name (a name the index repeats,
  as 10x symbols do, each time, as scanpy's record does).
  ``scores`` and ``logfoldchanges`` are ``float32``, the p-values
  ``float64``, ``names`` fixed-width text (``<U<n>``, its longest name).
- ``pts`` (and ``pts_rest`` against the rest): a data frame of the genes by
  the tested groups, the share of a group's cells (of the rest's) in which
  the gene is not zero, its index those names.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Mapping
from functools import cache
from importlib import resources
from typing import Any, Final

import numpy as np
import pandas as pd

from ._groupings import GroupedBy, grouped_by
from ._primitives import RoundTripError

#: The ``uns`` key scanpy keeps the record under; a second is numbered (``rank_genes_groups_2``).
RANK_GENES_GROUPS_KEY: Final = "rank_genes_groups"


@cache
def scanpy_names() -> dict[str, dict[str, Any]]:
    """Cellucid's test (``metadata.method``), multiple-testing correction
    (``metadata.correction``) and Wilcoxon p-value convention
    (``metadata.pConvention``) in scanpy's words (``params.method``,
    ``params.corr_method``, ``params.tie_correct``):
    ``{"methods": {...}, "corrections": {...}, "tie_correct": {...}}``,
    ``rank_genes_groups_names.json`` (the web app's ``SCANPY_METHODS``,
    ``SCANPY_CORRECTIONS`` and ``SCANPY_TIE_CORRECT``, shipped with the
    package)."""
    text = resources.files("cellucid").joinpath("rank_genes_groups_names.json").read_text(encoding="utf-8")
    document = json.loads(text)
    if (
        not isinstance(document, dict) or document.get("schema") != 1
        or not all(isinstance(document.get(table), dict) for table in _SCANPY_TABLES)
    ):
        raise RoundTripError("apply-package-table", "rank_genes_groups_names.json is not the table of scanpy's names this version reads (schema 1); update the package.")
    return {table: document[table] for table in _SCANPY_TABLES}


_SCANPY_TABLES: Final = ("methods", "corrections", "tie_correct")


def _scanpy_name(table: str, value: Any) -> Any:
    """``value``'s row of one of :func:`scanpy_names`' tables, or None."""
    return scanpy_names()[table].get(value) if isinstance(value, str) else None


def nameless_group_note(group: str) -> str:
    return f'scanpy\'s record keeps each group under a name of its own, and "{group}" is none: rename the category, then save again.'


def shares_left_out_note(group: str) -> str:
    return (
        f'Without the shares of cells with each gene (pts): a file keeps them in a column named by the group, and "{group}" cannot be '
        'one (a / \\ < > : " | ? *, a name a file system reserves, or one that differs from another group only in letter case). '
        "Rename the category to keep them."
    )


def says_fold_change(value: Any) -> bool:
    """Whether a result says what its fold changes are made of (``FoldChange``): ``mode``, ``base`` and ``by``."""
    return isinstance(value, dict) and sorted(value) == ["base", "by", "mode"] and isinstance(value["mode"], str)


def check_markers(result: Any) -> None:
    """Refuse a decoded Marker genes payload that does not hold what its record is made of."""
    if not isinstance(result, dict) or not isinstance(result.get("stats"), dict) or not isinstance(result.get("metadata"), dict):
        raise RoundTripError("apply-result-content", "A markers result must hold its statistics and its metadata")
    read = result["metadata"].get("matrixRead")
    if not isinstance(read, dict) or not isinstance(read.get("matrix"), str) or "values" not in result["metadata"]:
        raise RoundTripError("apply-result-content", "A markers result must say the matrix and the values it read")
    if not says_fold_change(result["metadata"].get("foldChange")):
        raise RoundTripError("apply-result-content", "A markers result must say what its fold changes are made of")
    groups_of_markers(result)


def groups_of_markers(result: Mapping[str, Any]) -> GroupedBy:
    """The column a Marker genes result grouped by and its groups, tested or not."""
    metadata = result["metadata"]
    return grouped_by(str(metadata.get("groupBy")), metadata.get("grouping"), _group_names(result), metadata.get("groupCategories"))


def markers_computed_on(result: Mapping[str, Any]) -> dict[str, Any]:
    """What a Marker genes result was computed on (``SourceRead``):
    ``cells`` and whether they were the cells genes were read for
    (``geneSample``, a cell-major file's gene sample), ``matrix``,
    ``modality`` and ``values``; ``foldChange``, what its fold changes are
    made of; ``mapped``, whether that was the matrix the data mapping shows,
    whose genes the mapping names. The cells: against the rest, every cell of
    its groups; against a group, the tested groups' cells and that group's."""
    groups, metadata = result["stats"]["groups"], result["metadata"]
    against = any(group.get("reference") is True for group in groups)
    cells = sum(
        int(group["cellCount"]) for group in groups
        if not against or group.get("tested") is True or group.get("reference") is True
    )
    return {
        "cells": cells, "geneSample": metadata.get("geneSample") is not None, **metadata["matrixRead"],
        "values": metadata["values"], "foldChange": metadata["foldChange"], "mapped": metadata.get("matrix") == "mapped",
    }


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


def _group_names(result: Mapping[str, Any]) -> list[str]:
    """Each of a result's groups by its name there, as text."""
    return [str(group["groupName"]) for group in result["stats"]["groups"]]


def _tested_groups(result: Mapping[str, Any], group_names: list[str]) -> list[tuple[int, str]]:
    """The groups a result tested, each by its place among the result's groups and its name of ``group_names``."""
    return [(index, group_names[index]) for index, group in enumerate(result["stats"]["groups"]) if group.get("tested") is True]


def nameless_group(result: Mapping[str, Any], group_names: list[str] | None = None) -> str | None:
    """The first tested group no table of the record can name, or None: a
    field of a record array takes any text, but none twice, and never none.
    ``group_names``: as :func:`rank_genes_groups_of`'s."""
    groups = [group for _, group in _tested_groups(result, group_names or _group_names(result))]
    return next((group for at, group in enumerate(groups) if group == "" or group in groups[:at]), None)


def group_of_no_column(record: Mapping[str, Any]) -> str | None:
    """The first group of a record whose shares (``pts``, ``pts_rest``) no
    file can hold, or None: a group is a column of theirs, which is a path,
    so it must be a name every file system takes and differ from every other
    by more than letter case, and there is no other form scanpy finds them
    in. The record is written without them then, as scanpy writes it without
    ``pts=True``. A record of another analysis has none. A gene the ``var`` names name twice is written as scanpy
    writes it."""
    from ..prepare_data._inputs import portable_names

    groups = [str(name) for name in record["pts"].columns] if "pts" in record else []
    # The frame's index is a column of its own there.
    held = portable_names(["_index", *groups])[1:]
    return next((group for group, column in zip(groups, held, strict=True) if group != column or group == "_index"), None)


def rank_genes_groups_of(
    result: Mapping[str, Any], *, id_of: Callable[[str], str], groupby: str | None = None, group_names: list[str] | None = None,
) -> dict[str, Any]:
    """The record ``uns['rank_genes_groups']`` of a Marker genes result
    (``rankGenesGroupsOf``), of a result no group of which is
    :func:`nameless <nameless_group>`.

    Parameters
    ----------
    result : Mapping
        ``{stats, metadata}`` (:func:`check_markers`).
    id_of : Callable
        A gene's ``var`` index name from the name the result holds (the
        name the data mapping shows).
    groupby : str, optional
        The ``obs`` column the result grouped by as the object written
        names it.
    group_names : list of str, optional
        Each of the result's groups, tested or not, as that column's
        categories are called there. Both are what
        :func:`._groupings.group_names_of` says, and by default the result's
        own names, those of the run.

    Raises
    ------
    RoundTripError
        A test, a correction or a Wilcoxon p-value convention scanpy has no
        name for.
    """
    stats, metadata = result["stats"], result["metadata"]
    matrix = metadata["matrixRead"]["matrix"]
    names = group_names or _group_names(result)
    method = _scanpy_name("methods", metadata.get("method"))
    if method is None:
        raise RoundTripError("apply-result-scanpy-name", f"A Marker genes result tested with {metadata.get('method')!r} has no scanpy name.")
    corr_method = _scanpy_name("corrections", metadata.get("correction"))
    if corr_method is None:
        raise RoundTripError("apply-result-scanpy-name", f"A Marker genes result corrected with {metadata.get('correction')!r} has no scanpy name.")
    reference = next((index for index, group in enumerate(stats["groups"]) if group.get("reference") is True), None)
    params: dict[str, Any] = {
        "groupby": metadata["groupBy"] if groupby is None else groupby,
        "reference": "rest" if reference is None else names[reference],
        "method": method,
        "use_raw": matrix == "raw",
    }
    if matrix.startswith("layer:"):
        params["layer"] = matrix.removeprefix("layer:")
    params["corr_method"] = corr_method
    if metadata.get("method") == "wilcox":
        tie_correct = _scanpy_name("tie_correct", metadata.get("pConvention"))
        if tie_correct is None:
            raise RoundTripError("apply-result-scanpy-name", f"A Marker genes result with Wilcoxon p-values {metadata.get('pConvention')!r} has no scanpy name.")
        params["tie_correct"] = tie_correct
        params["cellucid_pvals"] = metadata["pConvention"]
    genes = [id_of(str(gene)) for gene in stats["genes"]]
    ids = np.asarray(genes, dtype=object)
    fields: dict[str, list[tuple[str, np.ndarray]]] = {"names": [], "scores": [], "logfoldchanges": [], "pvals": [], "pvals_adj": []}
    pts: dict[str, np.ndarray] = {}
    pts_rest: dict[str, np.ndarray] = {}
    for index, name in _tested_groups(result, names):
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
