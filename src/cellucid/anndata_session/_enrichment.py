"""
An Enrichment result of a session as an object keeps it:
``uns['enrichment']``, the record the web app
(``app/analysis/enrichment/enrichment-record.js``) and cellucid-r make of the
same result. :mod:`._analyses` plans and writes it.

- ``params``: ``method`` (``gsea``, ``ora`` or ``ulm``), ``source``
  (``markers``, ``differential`` or ``programs``) with what that read, a Marker
  genes result's ``obs`` column (``groupby``, named, as every group is, as the
  object written names it), a contrast (``contrast``: "T cells vs B cells") or
  the ``obsm`` table of the gene programs (``programs``), and the options that decided the numbers, a gene list's with
  the filters its genes passed.
- ``gene_sets`` (``network`` for an activity): the library file, its version,
  license and citation, and which of its genes the data have, as a computed
  activity's record keeps them.
- ``table``: a data frame, a row a group and set: the group, the set, its
  numbers by the names of the viewer's CSV, and the genes that make it, ``;``
  apart, by their ``var`` index names: a ranking's leading edge, a list's
  genes that are in the set, a source's targets that pull its score its way.
  A group's sets stand strongest first. A number there is none of is NaN.

The names of the options and of the numbers, and the array of a result that
holds each, are the web app's (``enrichment_record.json``, a shared file).
"""

from __future__ import annotations

import json
from collections.abc import Callable, Mapping
from functools import cache
from importlib import resources
from typing import Any, Final

import numpy as np
import pandas as pd

from ._groupings import GroupedBy, TableOfGroups, grouped_by
from ._primitives import RoundTripError
from ._rank_genes_groups import says_fold_change

#: The ``uns`` key an enrichment is kept under; a second is numbered (``enrichment_2``).
ENRICHMENT_KEY: Final = "enrichment"

_TABLES: Final = ("sources", "options", "filters", "numbers", "effects", "library")


@cache
def enrichment_names() -> dict[str, dict[str, Any]]:
    """``enrichment_record.json``: by what an enrichment reads its lists
    from, the name in ``params`` of what that read (``sources``); the
    options' and the filters' names there by the web app's keys
    (``options``, ``filters``), and by
    method the array of a column that holds each number of a set
    (``numbers``), the one a group's sets are ordered by (``effects``) and
    what the library file is under (``library``)."""
    document = json.loads(resources.files("cellucid").joinpath("enrichment_record.json").read_text(encoding="utf-8"))
    if (
        not isinstance(document, dict) or document.get("schema") != 1
        or not all(isinstance(document.get(table), dict) for table in _TABLES)
    ):
        raise RoundTripError("apply-package-table", "enrichment_record.json is not the table of an enrichment's names this version reads (schema 1); update the package.")
    return {table: document[table] for table in _TABLES}


def check_enrichment(result: Any) -> None:
    """Refuse a decoded Enrichment payload that does not hold what its record is made of."""
    problem = RoundTripError("apply-result-content", "An enrichment result must hold its method, what it read, its library file, its sets and its columns")
    if not isinstance(result, dict) or result.get("method") not in enrichment_names()["numbers"]:
        raise problem
    source, library, sets, columns = (result.get(key) for key in ("source", "library", "sets", "columns"))
    if (
        not isinstance(source, dict) or source.get("analysis") not in enrichment_names()["sources"] or not isinstance(source.get("of"), str)
        or not isinstance(source.get("read"), dict) or not isinstance(source["read"].get("matrix"), str)
        or not (says_fold_change(source.get("foldChange")) if source["analysis"] != "programs" else source.get("foldChange") is None)
        or not isinstance(library, dict) or not isinstance(library.get("record"), dict)
        or not isinstance(result.get("parameters"), dict) or not isinstance(result.get("genes"), list)
        or not isinstance(sets, dict) or not isinstance(sets.get("names"), list)
        or not isinstance(columns, list) or not columns or not all(isinstance(column, dict) for column in columns)
    ):
        raise problem
    groups_of_enrichment(result)


def groups_of_enrichment(result: Mapping[str, Any]) -> GroupedBy | TableOfGroups | None:
    """The column the groups of an enrichment are of, a group a column of the
    result, or for gene programs the table they are the columns of; None for
    one of a contrast, whose sides are any cells."""
    source, columns = result["source"], result["columns"]
    if source["analysis"] == "programs":
        if not isinstance(source.get("result"), str) or not all(isinstance(column.get("id"), str) for column in columns):
            raise RoundTripError("apply-result-content", "An enrichment of gene programs must say the result they are of, and which program each column is")
        return TableOfGroups(result=source["result"], columns=[column["id"] for column in columns], names=[str(column["name"]) for column in columns])
    if source["analysis"] != "markers":
        return None
    return grouped_by(source["of"], source.get("grouping"), [str(column["name"]) for column in columns], [column.get("category") for column in columns])


def enrichment_computed_on(result: Mapping[str, Any]) -> dict[str, Any]:
    """What the result an enrichment read was computed on (``SourceRead``), as
    :func:`._rank_genes_groups.markers_computed_on` says it."""
    source = result["source"]
    return {**source["read"], "foldChange": source["foldChange"], "mapped": source.get("matrix") == "mapped"}


def _strongest_first(column: Mapping[str, Any], effect: np.ndarray) -> np.ndarray:
    """The places of a column's table, its sets strongest first
    (``strongestFirst``): those a ranking's first draws could not tell from
    chance by effect, then the others by p-value and by effect, then those
    with no p-value; a tie in the table's order."""
    p = np.asarray(column["p"], dtype=np.float64)
    refined = column.get("refined")
    told = np.zeros(p.size, dtype=bool) if refined is None else np.asarray(refined) == 1
    rank = np.where(told, 0, np.where(np.isnan(p), 2, 1))
    strength = np.nan_to_num(np.abs(effect), nan=0.0, posinf=np.inf)
    return np.lexsort((-strength, np.where(rank == 1, p, 0.0), rank))


def _genes_behind(result: Mapping[str, Any], column: Mapping[str, Any]) -> Callable[[int], np.ndarray]:
    """The genes that make a set of a column's table, by its place there, the
    one that weighs most first (``genesBehind``), as places in the result's
    genes."""
    method, sets = result["method"], result["sets"]
    values = np.asarray(column["values"], dtype=np.float64)
    set_of = np.asarray(column["set"], dtype=np.int64)
    if method == "ulm":
        source, gene = np.asarray(sets["source"], dtype=np.int64), np.asarray(sets["gene"], dtype=np.int64)
        weight, score = np.asarray(sets["weight"], dtype=np.float64), np.asarray(column["score"], dtype=np.float64)
        by_source = np.argsort(source, kind="stable")
        starts = np.searchsorted(source[by_source], np.arange(len(sets["names"]) + 1))

        def targets(place: int) -> np.ndarray:
            edges = by_source[starts[set_of[place]]:starts[set_of[place] + 1]]
            genes = gene[edges]
            pull = weight[edges] * values[genes] * np.sign(score[place])
            order = np.lexsort((genes, -pull))
            kept: np.ndarray = genes[order[pull[order] > 0]]
            return kept

        return targets
    set_start, set_gene = np.asarray(sets["setStart"], dtype=np.int64), np.asarray(sets["setGene"], dtype=np.int64)
    if method == "ora":
        listed = np.asarray(column["state"]) == 2

        def overlap(place: int) -> np.ndarray:
            genes = set_gene[set_start[set_of[place]]:set_start[set_of[place] + 1]]
            genes = genes[listed[genes]]
            by_value: np.ndarray = genes[np.lexsort((genes, -np.abs(values[genes])))]
            return by_value

        return overlap
    ranked = np.flatnonzero(np.isfinite(values))
    order = ranked[np.argsort(-values[ranked], kind="stable")]
    place_of = np.full(values.size, -1, dtype=np.int64)
    place_of[order] = np.arange(order.size)
    edge, es = np.asarray(column["edge"], dtype=np.int64), np.asarray(column["es"], dtype=np.float64)

    def leading_edge(place: int) -> np.ndarray:
        places = np.sort(place_of[set_gene[set_start[set_of[place]]:set_start[set_of[place] + 1]]])
        places = places[places >= 0]
        return order[(places if es[place] > 0 else places[::-1])[: edge[place]]]

    return leading_edge


def enrichment_of(
    result: Mapping[str, Any], *, id_of: Callable[[str], str], groupby: str | None = None, group_names: list[str] | None = None,
) -> dict[str, Any]:
    """The record ``uns['enrichment']`` of an Enrichment result
    (``enrichmentRecordSteps``).

    Parameters
    ----------
    result : Mapping
        A decoded result (:func:`check_enrichment`).
    id_of : Callable
        A gene's ``var`` index name from the name the result holds (the
        name the data mapping shows).
    groupby : str, optional
        The ``obs`` column its groups are of as the object written names it.
    group_names : list of str, optional
        Each column of the result as that column's categories, or the
        table's columns, are called there
        (:func:`._groupings.group_names_of`); by default the result's
        own names, those of the run.
    """
    names = enrichment_names()
    method, source, parameters, filters = result["method"], result["source"], result["parameters"], result.get("filters") or {}
    numbers = names["numbers"][method]
    genes = np.asarray([id_of(str(gene)) for gene in result["genes"]], dtype=object)
    groups: list[str] = []
    sets: list[str] = []
    behind: list[str] = []
    held: dict[str, list[np.ndarray]] = {name: [] for name in numbers}
    named = group_names or [str(column["name"]) for column in result["columns"]]
    for name_of_group, column in zip(named, result["columns"], strict=True):
        order = _strongest_first(column, np.asarray(column[names["effects"][method]], dtype=np.float64))
        genes_of = _genes_behind(result, column)
        groups.extend([name_of_group] * order.size)
        sets.extend(str(result["sets"]["names"][int(column["set"][place])]) for place in order)
        behind.extend(";".join(genes[genes_of(int(place))]) for place in order)
        for name, array in numbers.items():
            held[name].append(np.asarray(column[array])[order])
    texts = {"group": groups, "set": sets, "genes": behind}
    columns = {name: np.asarray(texts[name], dtype=object) if name in texts else np.concatenate(held[name]) for name in ("group", "set", *numbers, "genes")}
    compared = {names["sources"][source["analysis"]]: groupby or str(source["of"])}
    library = {key: value if value != [] else np.array([], dtype=object) for key, value in result["library"]["record"].items()}
    return {
        "params": {
            "method": method, "source": source["analysis"], **compared,
            **{name: parameters[key] for key, name in names["options"].items() if key in parameters},
            **{name: filters[key] for key, name in names["filters"].items() if key in filters},
        },
        names["library"][method]: library,
        "table": pd.DataFrame(columns, index=pd.Index([str(row) for row in range(len(groups))], dtype=object), columns=pd.Index(list(columns), dtype=object)),
    }
