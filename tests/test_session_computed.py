"""Computed results and analysis results applied from a session file
(``cellucid.anndata_session._computed``, ``._analyses``).

A session names the results of the computations its dataset was shown with
(a clustering, an embedding, a neighbor graph, QC metrics and flags, gene
selection, PCA, an ``uns`` record) and carries their values beside its
history when it was saved with them; its ``analysis`` value holds the
Marker genes and Enrichment results the viewer showed. These tests hold the apply to:

- the shared golden history (the web app's own kernels computed its
  results): both branches of computations, each element written by its
  structure on the object's rows, as ``history_golden.expected.json``
  ``computed.elements`` says (what the web app's copy and cellucid-r write
  too); the result that travels as its recipe reported with how to get its
  values; the record in ``uns['cellucid']['computed']``; the latent space
  held of the object's own, whose loadings and record are then not applied
  (``apply.with``), and held under another letter case
  (``computed_folded_row.json``); the Marker genes results as scanpy's
  ``uns['rank_genes_groups']`` and the Enrichment ones as ``uns['enrichment']``
  (``apply.analyses``);
- the MuData golden: each modality's results written into the modality, on
  its own rows; a graph of groups by a modality's own column held to that
  column (``apply.follows``);
- anndata and mudata: the object writes to ``.h5ad``, Zarr and ``.h5mu`` and
  reads back the same, and the apply of the read-back object writes nothing;
- the analysis result codec: the decoder gives back each value the web's
  encoder encoded (``analysis_codec.json``);
- a table that names a labeling's categories (``computed_table.json``), written and named anew as its column is;
- the rules the goldens do not hold: a result on every cell, a key the
  object holds of its own, an earlier apply's (``overwrite``), the
  session's own keys not asked of the dataset, the raw matrix's genes, a
  modality the object does not have, a file that lies about what it carries;
- the structure table: every structure the web app's methods write has a
  writer here, and the table is the web app's byte for byte;
- the names of an analysis's record (scanpy's of a Marker genes result's test
  and correction, an enrichment's of its options and numbers): every row of
  the shared table is written as it says, and the table is the web app's byte
  for byte.
"""

from __future__ import annotations

import copy
import hashlib
import itertools
import json
import math
import tomllib
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import _session_files as files
import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from _golden_elements import assert_analysis, assert_element
from _refusals import refused
from _web_root import assert_shared_file
from round_trip_dump import draw_groupings

import cellucid
from cellucid import ApplyPlan, ApplyReport, CellucidSession, pull, read_session
from cellucid.anndata_session._analyses import (
    ANALYSIS_KINDS,
    ANALYSIS_NOTE,
    analyses_applied,
    fold_change_note,
    left_out_note,
    plan_analyses,
    read_result,
    same_record,
    unread_note,
)
from cellucid.anndata_session._analyses import tested_on_note as values_note
from cellucid.anndata_session._analysis_codec import UNDEFINED, decode_analysis_result
from cellucid.anndata_session._apply import cell_order_digest, gene_order_digest
from cellucid.anndata_session._cells import known_cells
from cellucid.anndata_session._columns import ShownColumns
from cellucid.anndata_session._computed import (
    _WRITERS,
    OTHER_GENES_NOTE,
    RECIPE_ONLY_NOTES,
    REPLACED_ELEMENT_NOTE,
    ClustersAfter,
    OwnField,
    _cell,
    _cells,
    absent_modality_note,
    absent_raw_note,
    base_not_counts_note,
    computed_applied,
    computed_structures,
    grouping_changed_note,
    grouping_name_note,
    grouping_not_applied_note,
    taken_element_note,
    unaligned_note,
)
from cellucid.anndata_session._enrichment import enrichment_of, groups_of_enrichment
from cellucid.anndata_session._fields import copy_absent_note, copy_gene_note, copy_not_numbers_note
from cellucid.anndata_session._groupings import (
    RENAMED_COLUMN_NOTE,
    CategoryNames,
    GroupedBy,
    GroupingNames,
    category_names_after,
    group_names_of,
    renamed_grouping,
)
from cellucid.anndata_session._names import unapplied_column_note, unheld_key_note
from cellucid.anndata_session._rank_genes_groups import (
    group_of_no_column,
    groups_of_markers,
    nameless_group,
    nameless_group_note,
    rank_genes_groups_of,
    shares_left_out_note,
)
from cellucid.prepare_data._inputs import portable_names
from cellucid.session import CarriedElement
from cellucid.subsample import cell_set_digest

FIXTURES = Path(__file__).parent / "fixtures"
GOLDEN = FIXTURES / "history_golden" / "history_golden.cellucid-session"
EXPECTED = json.loads((FIXTURES / "history_golden" / "history_golden.expected.json").read_text(encoding="utf-8"))
COMPUTED = EXPECTED["computed"]
MUDATA_GOLDEN = FIXTURES / "history_golden" / "history_golden_mudata.cellucid-session"
MUDATA_EXPECTED = json.loads((FIXTURES / "history_golden" / "history_golden_mudata.expected.json").read_text(encoding="utf-8"))
CODEC = json.loads((FIXTURES / "analysis_codec.json").read_text(encoding="utf-8"))
FOLDED = json.loads((FIXTURES / "computed_folded_row.json").read_text(encoding="utf-8"))
CELL_REFS = json.loads((FIXTURES / "computed_cell_refs.json").read_text(encoding="utf-8"))
TABLE = json.loads((FIXTURES / "computed_table.json").read_text(encoding="utf-8"))
COLUMN_NAMES = json.loads((FIXTURES / "computed_column_names.json").read_text(encoding="utf-8"))
#: The golden's eight branches of computations, in the order the shared record holds their results ("Trajectory"
#: from the tip of "Computed", whose results its tip holds too; "Embeddings" from the tip of "Trajectory";
#: "Clustering" from the tip of "Embeddings"; "Cut" from the tip of "Clustering", its leiden_R replacing the one there;
#: "Quality" from the tip of "Cut"; "Integration" from the PCA of "Prepare", whose results its tip holds too).
BRANCHES = ("Computed", "Prepare", "Trajectory", "Embeddings", "Clustering", "Cut", "Quality", "Integration")
#: Whether the shared sequence applies a branch's tip with ``overwrite`` (the cut's leiden_R over the sub-clustering's).
OVERWRITE = {entry["branch"]: entry["overwrite"] for entry in EXPECTED["apply"]["sequence"] if entry["applied"] and entry["branch"] in BRANCHES}


@pytest.fixture(scope="module")
def golden() -> CellucidSession:
    return read_session(GOLDEN)


def _counts(matrix: dict[str, Any]) -> sp.csr_matrix:
    return sp.csr_matrix((np.asarray(matrix["data"], dtype=matrix["dtype"]), matrix["indices"], matrix["indptr"]), shape=matrix["shape"])


def _obs(dataset: dict[str, Any]) -> pd.DataFrame:
    return pd.DataFrame(
        {name: pd.Categorical.from_codes(column["codes"], categories=column["categories"]) for name, column in dataset["obs"].items()},
        index=pd.Index(dataset["obs_names"]),
    )


def golden_adata() -> ad.AnnData:
    """The dataset the golden session was saved on: its counts, obs, var and embedding."""
    dataset = EXPECTED["dataset"]
    adata = ad.AnnData(X=_counts(dataset["X"]), obs=_obs(dataset), var=pd.DataFrame(dataset["var"], index=pd.Index(dataset["var_names"])))
    adata.obsm["X_umap"] = np.asarray(dataset["obsm"]["X_umap"], dtype=np.float32)
    return adata


def _categorical_frame(names: list[str], columns: dict[str, Any]) -> pd.DataFrame:
    """A frame of categorical columns, each ``{categories, codes}``, indexed by ``names``."""
    return pd.DataFrame(
        {key: pd.Categorical.from_codes(column["codes"], categories=column["categories"]) for key, column in columns.items()},
        index=pd.Index(names),
    )


def golden_mudata(*, modalities: tuple[str, ...] = ("rna", "adt")) -> md.MuData:
    """The dataset the MuData golden was saved on: each modality's counts and own columns, the global obs and embedding."""
    dataset = MUDATA_EXPECTED["dataset"]
    mdata = md.MuData({
        name: ad.AnnData(X=_counts(modality["X"]), obs=_categorical_frame(modality["obs_names"], modality.get("obs", {})),
                         var=pd.DataFrame(index=pd.Index(modality["var_names"])))
        for name, modality in dataset["mod"].items() if name in modalities
    })
    for name, column in dataset["obs"].items():
        mdata.obs[name] = pd.Categorical.from_codes(column["codes"], categories=column["categories"])
    mdata.obsm["X_umap"] = np.asarray(dataset["obsm"]["X_umap"], dtype=np.float32)
    return mdata


def _computed_rows(plan: ApplyPlan) -> dict[str, tuple[str, str | None]]:
    return {row.name: (row.status, row.note) for row in plan.rows if row.kind == "computed"}


def _rows(plan: ApplyPlan) -> list[dict[str, Any]]:
    return [
        {"kind": row.kind, "domain": row.domain, "name": row.name, "column": row.column, "from": list(row.from_),
         "cells": row.cells, "status": row.status, "note": row.note}
        for row in plan.rows
    ]


# =============================================================================
# An element as the shared expected values describe it
# =============================================================================


def _assert_record_types(have: Any, value: Any, parts: dict[str, np.ndarray], where: str) -> None:
    """Each array of a written record (``{"$part", "shape"}`` in its value) has its part's dtype."""
    if isinstance(value, dict) and isinstance(value.get("$part"), str):
        assert isinstance(have, np.ndarray) and have.dtype == parts[value["$part"]].dtype, where
    elif isinstance(value, dict) and isinstance(value.get("$sparse"), str):
        assert sp.issparse(have) and have.data.dtype == parts[f"{value['$sparse']}/data"].dtype, where
    elif isinstance(value, dict):
        for key, item in value.items():
            _assert_record_types(have[key], item, parts, f"{where}.{key}")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            _assert_record_types(have[index], item, parts, f"{where}[{index}]")



def _assert_elements(obj: Any, elements: dict[str, dict[str, Any]], *, relabel: dict[str, dict[str, str]] | None = None) -> None:
    for name, want in elements.items():
        assert_element(obj, name, want, relabel=(relabel or {}).get(name))


#: The golden's Computed branch renames the first cluster of its clustering; the Trajectory branch another. Every
#: branch calls a cell type by its short name, which a table by the cell types follows.
RELABELED = {
    "obs/leiden_2": {"0": "T-like", "7": "Late"},
    "uns/liana_res": {"NK cell": "NK"},
    "uns/celltypist_clusters": {"NK cell": "NK"},
    "uns/celltypist_cluster_genes": {"NK cell": "NK"},
    "uns/cnv": {"NK cell": "NK"},
}


def _tip_results(name: str) -> list[dict[str, Any]]:
    """The shared expected results one of the golden's branches of computations holds, by its tip's ``computed`` value."""
    history = read_session(GOLDEN).history()
    ids = [result["id"] for result in history.step(history.branch(name).tip).state()["computed"]["results"]]
    return [result for result in COMPUTED["results"] if result["id"] in ids]


def _branch_results(name: str) -> list[dict[str, Any]]:
    """The shared expected results a branch of computations adds: its tip's, but those a branch before it holds."""
    earlier = {result["id"] for before in BRANCHES[: BRANCHES.index(name)] for result in _tip_results(before)}
    return [result for result in _tip_results(name) if result["id"] not in earlier]


def _carried_elements(results: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Each element the results carry, as its own result holds it: one an apply replaced or took off the object later
    (``replaced``, ``removed``), or what every tip applied in order leaves."""
    return {
        name: {**COMPUTED["elements"], **COMPUTED["replaced"].get(result["id"], {}), **COMPUTED["removed"].get(result["id"], {})}[name]
        for result in results if result["carried"] for name in result["keys"]
    }


#: What the cut's apply takes off the object (the dendrogram of the groups it refined), absent from then on.
REMOVED = {name for elements in COMPUTED["removed"].values() for name in elements}


# =============================================================================
# The golden history
# =============================================================================


@pytest.mark.core
def test_the_golden_session_carries_its_computed_results(golden: CellucidSession) -> None:
    assert golden.scope.intermediates == "include"
    carried = golden.computed
    assert list(carried) == sorted((result["id"], result["code"]) for result in COMPUTED["results"])
    cells = np.asarray(COMPUTED["scope"]["cells"])
    for result in COMPUTED["results"]:
        held = carried[result["id"], result["code"]]
        assert (held.id, held.code) == (result["id"], result["code"])
        # A result of every cell has no scope's cells; the others are of the golden computations' cells.
        if result["scope"] is None:
            assert held.cells is None
        else:
            assert result["scope"] == COMPUTED["scope"]["digest"] and held.cells is not None and held.cells.tolist() == cells.tolist()
        if not result["carried"]:
            assert held.elements is None
            continue
        assert held.elements is not None
        assert [f"{element.slot}/{element.key}" for element in held.elements.values()] == result["keys"]
        for element in held.elements.values():
            assert not any(part.flags.writeable for part in element.parts.values())
    # Each branch's tip names its results with their methods, the two in the shared order; the head names none.
    history = golden.history()
    tips = [history.step(history.branch(name).tip).state()["computed"]["results"] for name in BRANCHES]
    seen: set[str] = set()
    named = []
    for tip in tips:
        named += [(result["id"], result["code"], result["method"]) for result in tip if result["id"] not in seen]
        seen |= {result["id"] for result in tip}
    assert named == [(result["id"], result["code"], result["method"]) for result in COMPUTED["results"]]
    assert history.step(history.head_id).state()["computed"] == {"results": [], "inputs": {}}


@pytest.mark.core
def test_the_computed_branches_are_written_by_structure_on_the_objects_rows(golden: CellucidSession) -> None:
    adata = golden_adata()
    for name in BRANCHES:
        results, held = _branch_results(name), _tip_results(name)
        plan = golden.apply(adata, branch=name, overwrite=OVERWRITE[name])
        assert isinstance(plan, ApplyPlan)
        rows = _computed_rows(plan)
        recipe_only = {key for result in held if not result["carried"] for key in result["keys"]}
        # What a branch adds is written, or, with overwrite, replaces what an earlier apply wrote under its keys.
        made = set(_carried_elements(results))
        replaced = {key for key in made if key.partition("/")[2] in getattr(adata, key.partition("/")[0])}
        assert not replaced or OVERWRITE[name], name
        assert {key for key, (status, _) in rows.items() if status == "write"} == made - replaced, name
        assert {key for key, (status, _) in rows.items() if status == "replace"} == replaced, name
        assert all(rows[key][1] == REPLACED_ELEMENT_NOTE for key in replaced), name
        # The cut replaces leiden_R with other categories: the dendrogram of the sub-clustering's is taken off the object
        # with why, and from then on is not by its groups, so no branch that holds it writes it again.
        gone = REMOVED & set(_carried_elements(held)) if BRANCHES.index(name) >= BRANCHES.index("Cut") else set()
        sequence_rows = {row["name"]: row for row in next(entry for entry in EXPECTED["apply"]["sequence"] if entry["branch"] == name and entry["applied"])["rows"]}
        assert {key for key, (status, _) in rows.items() if status == "remove"} == (gone if name == "Cut" else set()), name
        assert all(rows[key][1] is not None and rows[key][1] == sequence_rows[key]["note"] for key in gone), name
        assert {key for key, (status, _) in rows.items() if status == "unchanged"} == set(_carried_elements(held)) - made - gone, name
        assert {key for key, (status, _) in rows.items() if status == "not-applied"} == recipe_only | (set() if name == "Cut" else gone), name
        assert all(rows[key][1] == RECIPE_ONLY_NOTES["final"] == COMPUTED["recipe_only_notes"]["final"] for key in recipe_only if key.startswith("obs/"))
        # A dry run writes nothing.
        assert not any(key.partition("/")[2] in getattr(adata, key.partition("/")[0]) for key in made - replaced)
        report = plan.apply()
        assert isinstance(report, ApplyReport) and report.applied
        # What the cut replaces is the sub-clustering's as its result wrote it, until then.
        if name == "Clustering":
            for elements in [*COMPUTED["replaced"].values(), *COMPUTED["removed"].values()]:
                _assert_elements(adata, elements)
            _assert_records_typed(adata, golden, REMOVED)
    assert COMPUTED["recipe_only_notes"] == RECIPE_ONLY_NOTES
    _assert_elements(adata, COMPUTED["elements"], relabel=RELABELED)
    assert {"uns/dendrogram_leiden_R"} == REMOVED and not any(name.partition("/")[2] in adata.uns for name in REMOVED)
    _assert_records_typed(adata, golden, {f"uns/{element.key}" for held in golden.computed.values() for element in (held.elements or {}).values()} - REMOVED)
    # The record: each result written, with its recipe and the elements of it the object holds.
    assert computed_applied(adata) == COMPUTED["record"] == cellucid.computed_applied(adata)
    assert json.loads(adata.uns["cellucid"]["computed"]) == COMPUTED["record"]
    # The computed columns are after the object's own (and after the gene set's the first apply wrote), in the results' order.
    own = list(EXPECTED["dataset"]["obs"])
    assert adata.obs.columns.tolist()[: len(own) + 1] == [*own, "leiden_2"]
    computed_var = [name.partition("/")[2] for name in COMPUTED["elements"] if name.startswith("var/")]
    assert adata.var.columns.tolist() == ["gene_ids", "cellucid_gene_set__T_cell_markers", *computed_var]
    # Again: every element is there from its result already, nothing is written; the sub-clustering's leiden_R is the
    # cut's now, which no apply without overwrite replaces.
    owner = {name: entry["id"] for entry in computed_applied(adata) for name in entry["keys"]}
    for name in BRANCHES:
        results = _tip_results(name)
        again = golden.apply(adata, branch=name)
        assert isinstance(again, ApplyPlan) and _writes(again) == AGAIN[name], name
        assert {key: status for key, (status, _) in _computed_rows(again).items()} == {
            **{key: "unchanged" if owner.get(key) == result["id"] else "not-applied" for result in results if result["carried"] for key in result["keys"]},
            **{key: "not-applied" for result in results if not result["carried"] for key in result["keys"]},
        }, name


def _assert_records_typed(adata: ad.AnnData, golden: CellucidSession, names: set[str]) -> None:
    """Each record of ``names`` (``uns/<key>``) the session carries holds its arrays in the type the session carries
    them in (the dtype they were made in)."""
    for held in golden.computed.values():
        for element in (held.elements or {}).values():
            if element.slot == "uns" and element.literals["form"] == "value" and f"uns/{element.key}" in names:
                _assert_record_types(adata.uns[element.key], element.literals["value"], element.parts, element.key)




def _on_fresh(record: Mapping[str, Any]) -> dict[str, Any]:
    """A record of ``apply.analyses`` (as the golden's apply sequence leaves it) as applies that rename no column write
    it on the golden object (its step alone, or ``BRANCHES``' tips): its ``params.groupby`` the column's name before
    the sequence renamed it."""
    before = {row["name"]: row["from"][0] for entry in EXPECTED["apply"]["sequence"] for row in entry["rows"]
              if row["kind"] == "column-renamed" and row["status"] == "write"}
    params = record["params"]
    return {**record, "params": {**params, "groupby": before.get(params["groupby"], params["groupby"])}}


@pytest.mark.core
def test_the_marker_genes_and_enrichment_results_are_written_as_their_records(golden: CellucidSession) -> None:
    adata = golden_adata()
    report = golden.apply(adata, branch="Prepare", dry_run=False)
    rows = [row for row in report.plan.rows if row.domain == "analysis"]
    assert [(row.kind, row.name, row.status, row.cells) for row in rows] == [
        *(("analysis-result", f"uns/{key}", "write", adata.n_obs) for key in EXPECTED["apply"]["analyses"]),
        ("presentation", "Analysis", "not-applied", None),
    ]
    assert rows[-1].note == ANALYSIS_NOTE == EXPECTED["apply"]["analysis_note"]
    for key, want in EXPECTED["apply"]["analyses"].items():
        assert_analysis(adata.uns[key], _on_fresh(want), key)
        if "names" in want:
            assert np.asarray(adata.uns[key]["names"]).dtype[0].kind == "U"
    # What each was computed on: every cell of the object, its counts normalized (one to the fixed total, one to the
    # median of the cells' totals) and log1p, which its row's note says too.
    assert cellucid.analyses_applied(adata) == analyses_applied(adata) == EXPECTED["apply"]["analyses_applied"]
    tested = [values_note(entry["provenance"]) for entry in EXPECTED["apply"]["analyses_applied"]]
    assert None not in tested and [row.note for row in rows[:-1]] == tested
    # What its fold changes are made of is said where nothing else in the object does.
    for case in EXPECTED["apply"]["fold_change_notes"]:
        assert fold_change_note(case) == case["note"]
    # Again: the same records are there; with a record changed, kept without overwrite and replaced with it.
    again = golden.apply(adata, branch="Prepare")
    assert [row.status for row in again.rows if row.kind == "analysis-result"] == ["unchanged"] * len(tested)
    planned = {key: adata.uns[key] for key in ("rank_genes_groups_2", "enrichment")}
    adata.uns["rank_genes_groups_2"] = {**planned["rank_genes_groups_2"], "params": {**planned["rank_genes_groups_2"]["params"], "groupby": "other"}}
    adata.uns["enrichment"] = {**planned["enrichment"], "table": planned["enrichment"]["table"].assign(genes="CD3E")}
    kept = golden.apply(adata, branch="Prepare")
    assert {row.name: (row.status, row.note) for row in kept.rows if row.kind == "analysis-result"} == {
        **{f"uns/{key}": ("unchanged", note) for key, note in zip(EXPECTED["apply"]["analyses"], tested, strict=True)},
        **{f"uns/{key}": ("not-applied", f"An earlier apply wrote uns['{key}'] from another result; overwrite replaces it.") for key in planned},
    }
    replaced = golden.apply(adata, branch="Prepare", overwrite=True, dry_run=False)
    assert {row.name: (row.status, row.note) for row in replaced.plan.rows if row.kind == "analysis-result"} == {
        **{f"uns/{key}": ("unchanged", note) for key, note in zip(EXPECTED["apply"]["analyses"], tested, strict=True)},
        **{f"uns/{key}": ("replace", "Written by an earlier apply from another result; replaced.") for key in planned},
    }
    assert all(same_record(adata.uns[key], record) for key, record in planned.items())


def test_the_results_of_genes_the_person_renamed_name_them_as_the_object_does(golden: CellucidSession, tmp_path: Path) -> None:
    """Run after two genes changed names and a third was given one of its own: the records of the same results without."""
    history = golden.history()
    step = history.branch("Prepare").tip
    plain, raw = history.step(step).state(), history._raw_state(step)

    def under(value: Any, called: dict[str, str]) -> Any:
        if isinstance(value, dict):
            return {key: under(item, called) for key, item in value.items()}
        if isinstance(value, list):
            return [under(item, called) for item in value]
        return called.get(value, value) if isinstance(value, str) else value

    def records(called: dict[str, str]) -> dict[str, Any]:
        overlays = files.overlays(renamed_fields=[{"source": "var", "key": key, "name": name} for key, name in called.items()])
        session = read_session(files.session_file(
            tmp_path / f"{len(called)}.cellucid-session", fingerprint_record=golden.dataset_fingerprint,
            histories=[{"id": "one", "name": "Renamed", "steps": [], "root": files.state(
                **{"mapping": plain["mapping"], "analysis": under(raw["analysis"], called), "field-overlays": overlays})}],
        ))
        adata = golden_adata()
        session.apply(adata, dry_run=False)
        return {key: adata.uns[key] for key in EXPECTED["apply"]["analyses"]}

    renamed, as_run = (records(called) for called in ({"CD3E": "T marker", "MS4A1": "CD79A", "CD79A": "MS4A1"}, {}))
    assert {"CD3E", "MS4A1", "CD79A"} <= set(as_run["rank_genes_groups"]["pts"].index)
    for key, record in as_run.items():
        assert same_record(renamed[key], record), key


def test_an_analysis_key_the_object_holds_of_its_own_is_passed_over(golden: CellucidSession) -> None:
    adata = golden_adata()
    adata.uns["Rank_Genes_Groups"] = {"mine": True}
    adata.uns["enrichment_2"] = {"mine": True}
    rows = [row for row in golden.apply(adata, branch="Prepare").rows if row.kind == "analysis-result"]
    assert [(row.name, row.status) for row in rows] == [
        (f"uns/{key}", "write") for key in ("rank_genes_groups_2", "enrichment", "rank_genes_groups_3", "enrichment_3", "enrichment_4")]


@pytest.mark.parametrize("name", list(ANALYSIS_KINDS))
def test_a_result_the_session_left_out_or_of_another_layout_is_said_under_its_analysiss_name(name: str) -> None:

    kind = ANALYSIS_KINDS[name]
    results = [{"kind": name, "leftOut": True, "provenance": None}, {"kind": name, "version": 1, "payload": {}, "provenance": None}]
    value = {"docked": None, "windows": [{"result": result} for result in results]}
    made = plan_analyses(value, golden_adata(), overwrite=False, taken=[], id_of=lambda mapped: str,
                         names=GroupingNames(), clusters=NO_CLUSTERS, names_of=lambda grouped: (grouped.group_by, grouped.names))
    assert [(row["name"], row["status"], row["note"]) for row in made.rows] == [
        (f"uns/{kind.key}", "not-applied", note(kind.title)) for note in (left_out_note, unread_note)]
    assert not made.uns and made.record is None


@pytest.mark.core
def test_an_enrichment_is_written_strongest_first_with_the_genes_that_make_each_set() -> None:
    nan = float("nan")
    sets = {"names": ["S0", "S1", "S2"], "setStart": np.array([0, 2, 4, 6]), "setGene": np.array([0, 1, 1, 2, 2, 3])}
    result: dict[str, Any] = {
        "method": "gsea", "genes": ["a", "b", "c", "d"], "sets": sets, "filters": None,
        "source": {"analysis": "differential", "of": "T vs B"}, "library": {"record": {"name": "mine.gmt", "missing_genes": []}},
        "parameters": {"method": "gsea", "rankBy": "score", "minSize": 2, "draws": 10, "geneSets": {"name": "mine.gmt"}},
        # d has no value, so no place in the ranking: b, a, c.
        "columns": [{"name": "Contrast", "values": np.array([1.0, 2.0, -3.0, nan]), "set": np.array([0, 1, 2]), "size": np.array([2, 2, 1]), "es": np.array([1.0, 0.5, -1.0]),
                     "nes": np.array([1.5, nan, -1.2]), "p": np.array([0.01, nan, 0.01]), "adjusted": np.array([0.02, nan, 0.02]), "log2err": np.array([0.1, nan, nan]),
                     "edge": np.array([2, 1, 1]), "refined": np.array([0, 0, 0])}],
    }
    record = enrichment_of(result, id_of=str.upper)
    assert record["params"] == {"method": "gsea", "source": "differential", "contrast": "T vs B", "rank_by": "score", "min_size": 2, "first_draws": 10}
    assert record["gene_sets"]["name"] == "mine.gmt" and np.asarray(record["gene_sets"]["missing_genes"]).dtype.kind == "O"
    table = record["table"]
    # Two sets of one p-value by their effect; a set with no p-value last.
    assert table["set"].tolist() == ["S0", "S2", "S1"] and table["group"].tolist() == ["Contrast"] * 3
    assert table["genes"].tolist() == ["B;A", "C", "B"]
    # A group's column and its name, as the object calls them.
    named = enrichment_of({**result, "source": {"analysis": "markers", "of": "leiden"}}, id_of=str, groupby="cluster", group_names=["T cells"])
    assert named["params"]["groupby"] == "cluster" and named["table"]["group"].tolist() == ["T cells"] * 3
    assert table.index.tolist() == ["0", "1", "2"] and math.isnan(table["log2err"].iloc[1])
    # A network's targets, those that pull the score its way by how much; a list's genes, by their value.
    network = {"names": ["P", "Q"], "source": np.array([1, 0, 0, 1, 0]), "gene": np.array([0, 0, 1, 2, 2]), "weight": np.array([1.0, 2.0, -1.0, 1.0, 1.0])}
    ulm = {**result, "method": "ulm", "sets": network, "parameters": {"minTargets": 2}, "columns": [
        {"name": "T", "values": np.array([1.0, -9.0, 3.0, nan]), "set": np.array([0, 1]), "size": np.array([3, 2]), "score": np.array([4.0, 5.0]), "p": np.array([0.2, 0.1]), "adjusted": np.array([0.2, 0.2])}]}
    record = enrichment_of(ulm, id_of=str)
    assert "gene_sets" not in record and record["params"]["min_targets"] == 2
    assert list(zip(record["table"]["set"], record["table"]["genes"], strict=True)) == [("Q", "c;a"), ("P", "b;c;a")]
    ora = {**result, "method": "ora", "filters": {"maxAdjP": 0.05}, "columns": [
        {"name": "Up", "values": np.array([1.0, 2.0, -3.0, nan]), "state": np.array([2, 2, 1, 0]), "set": np.array([0]), "size": np.array([2]), "overlap": np.array([2]), "fold": np.array([2.0]), "p": np.array([0.1]), "adjusted": np.array([0.1])}]}
    record = enrichment_of(ora, id_of=str)
    assert record["params"]["max_adj_p"] == 0.05 and record["table"]["genes"].tolist() == ["b;a"]


#: Of a plan whose results are by no computed column: what holds a result to the clusters it read.
NO_CLUSTERS = ClustersAfter([], ShownColumns(ad.AnnData(np.zeros((1, 1)))), rename={}, names={}, column_of=lambda _name: None)
#: The form of the code behind a Marker genes result.
MARKERS_CODE = "markers:" + "0" * 16


def _markers_result(method: Any, correction: Any, p_convention: Any = "normal") -> dict[str, Any]:
    """A Marker genes result of two genes and one tested group, tested and corrected as given."""
    nan = float("nan")
    return {
        "stats": {
            "genes": ["CD3E", "NKG7"],
            "groups": [{"groupName": "T", "tested": True, "cellCount": 3}, {"groupName": "NK", "tested": False, "cellCount": 2}],
            "scoresByGroup": [[2.0, 1.0], [0.0, 0.0]],
            "pValuesByGroup": [[0.01, 0.2], [nan, nan]],
            "adjustedPValuesByGroup": [[0.02, 0.2], [nan, nan]],
            "log2FoldChangeByGroup": [[1.5, 0.5], [0.0, 0.0]],
            "pctInByGroup": [[100.0, 50.0], [0.0, 0.0]],
            "pctRefByGroup": [[0.0, 50.0], [0.0, 0.0]],
        },
        "metadata": {"method": method, "correction": correction, "pConvention": p_convention, "groupBy": "cell_type", "matrixRead": {"matrix": "X", "modality": None}},
    }


@pytest.mark.core
def test_every_test_and_correction_of_the_shared_table_is_written_in_scanpys_words() -> None:
    # The table as the package ships it, read here as a file: the writer must name each row as it says.
    shipped = json.loads((Path(cellucid.__file__).parent / "rank_genes_groups_names.json").read_text(encoding="utf-8"))
    assert shipped["schema"] == 1 and shipped["methods"] and shipped["corrections"] and shipped["tie_correct"]
    for method, scanpy_method in shipped["methods"].items():
        for correction, scanpy_correction in shipped["corrections"].items():
            params = rank_genes_groups_of(_markers_result(method, correction), id_of=str)["params"]
            wilcoxon = {"tie_correct": False, "cellucid_pvals": "normal"} if method == "wilcox" else {}
            assert params == {"groupby": "cell_type", "reference": "rest", "method": scanpy_method, "use_raw": False,
                              "corr_method": scanpy_correction, **wilcoxon}
    # A Wilcoxon record says the tie_correct its score was computed under and its p-value convention.
    assert shipped["tie_correct"] == {"exact": True, "normal": False, "normal_tie": True}
    for convention, tie_correct in shipped["tie_correct"].items():
        params = rank_genes_groups_of(_markers_result("wilcox", "bh", convention), id_of=str)["params"]
        assert (params["tie_correct"], params["cellucid_pvals"]) == (tie_correct, convention)
    assert "tie_correct" not in rank_genes_groups_of(_markers_result("ttest", "bh", "exact"), id_of=str)["params"]
    with refused("apply-result-scanpy-name"):
        rank_genes_groups_of(_markers_result("wilcox", "bh", "exact_mid"), id_of=str)
    for method, correction in (("logreg", "bh"), ("wilcox", "holm"), (["wilcox"], "bh"), ("wilcox", None)):
        with refused("apply-result-scanpy-name"):
            rank_genes_groups_of(_markers_result(method, correction), id_of=str)
    # A wheel holds only the package data listed: a table read at run time is listed.
    pyproject = tomllib.loads((Path(__file__).parents[1] / "pyproject.toml").read_text(encoding="utf-8"))
    assert {"rank_genes_groups_names.json", "enrichment_record.json"} <= set(pyproject["tool"]["setuptools"]["package-data"]["cellucid"])


def test_a_gene_the_var_names_name_twice_is_written_as_scanpy_writes_it_and_read_back_by_scanpy(tmp_path: Path) -> None:
    """10x symbols name some genes twice: the record names the var name each time, in ``names`` and in ``pts``' index,
    and scanpy reads it from a file as it reads its own record on the same var names."""
    import warnings

    import scanpy as sc

    result = _markers_result("wilcox", "bh")
    record = rank_genes_groups_of(result, id_of=lambda gene: "CD3E")
    assert group_of_no_column(record) is None
    assert record["pts"].index.tolist() == ["CD3E", "CD3E"]
    assert np.asarray(record["names"])["T"].tolist() == ["CD3E", "CD3E"]
    obs = pd.DataFrame({"cell_type": pd.Categorical(["T", "T", "T", "NK", "NK"])}, index=[f"c{i}" for i in range(5)])
    values = np.log1p(np.array([[3, 1], [2, 0], [4, 2], [0, 1], [0, 0]], dtype=np.float32))
    with warnings.catch_warnings():
        # anndata says the var names are not unique, which is the case tested.
        warnings.filterwarnings("ignore", message=".*not unique", category=UserWarning)
        ours = ad.AnnData(values.copy(), obs=obs.copy(), var=pd.DataFrame(index=["CD3E", "CD3E"]))
        theirs = ad.AnnData(values.copy(), obs=obs.copy(), var=pd.DataFrame(index=["CD3E", "CD3E"]))
        ours.uns["rank_genes_groups"] = record
        sc.tl.rank_genes_groups(theirs, "cell_type", groups=["T"], method="wilcoxon", pts=True)
        assert theirs.uns["rank_genes_groups"]["pts"].index.tolist() == ["CD3E", "CD3E"], "scanpy's own record repeats the name"
        expected = sc.get.rank_genes_groups_df(theirs, group="T")
        for suffix, read in (("h5ad", ad.read_h5ad), ("zarr", ad.read_zarr)):
            path = tmp_path / f"twice.{suffix}"
            ours.write_h5ad(path) if suffix == "h5ad" else ours.write_zarr(path)
            back = read(path)
            assert back.uns["rank_genes_groups"]["pts"].index.tolist() == ["CD3E", "CD3E"], suffix
            frame = sc.get.rank_genes_groups_df(back, group="T")
            assert list(frame.columns) == list(expected.columns) and frame["names"].tolist() == expected["names"].tolist(), suffix


@pytest.mark.core
def test_names_side_by_side_are_each_written_under_a_name_a_store_holds() -> None:
    # The same names as the web app's and cellucid-r's tests of theirs (`portableNames`, `.portable_names`).
    names = ["CD4/CD8", "CD4_CD8", "cd4_cd8", "", "..", ".zattrs", "CON", "v1.", "a:b?", "ok", "é" * 200]
    assert portable_names(names) == ["CD4_CD8_2", "CD4_CD8", "cd4_cd8_3", "_", "__", "_.zattrs", "_CON", "v1_", "a_b_", "ok", "é" * 127]


def test_a_marker_genes_record_of_a_group_no_file_has_a_column_for_is_written_without_its_shares(golden: CellucidSession, tmp_path: Path) -> None:
    """As scanpy writes it without ``pts=True``: a field of its record arrays takes any text, and a file gives it back. An
    enrichment's groups are in its rows, which take any."""
    import scanpy as sc

    history = golden.history()
    value = history.step(history.branch("Prepare").tip).state()["analysis"]

    def planned(adata: ad.AnnData, called: list[str]) -> Any:
        return plan_analyses(
            value, adata, overwrite=False, taken=[], id_of=lambda mapped: str, names=GroupingNames(), clusters=NO_CLUSTERS,
            names_of=lambda grouped: ("cell_type", [*called, *(f"group {at}" for at in range(len(called), len(grouped.names)))]),
        )

    def rows_of(plan: Any, key: str) -> list[dict[str, Any]]:
        return [row for row in plan.rows if row["name"].startswith(f"uns/{key}")]

    for called, left in ((["NK/T", "B"], "NK/T"), (["b", "B"], "B"), (["_index", "B"], "_index")):
        adata = golden_adata()
        plan = planned(adata, called)
        assert {row["status"] for row in plan.rows} == {"write"}
        assert all(row["note"].endswith(shares_left_out_note(left)) for row in rows_of(plan, "rank_genes_groups"))
        assert not any(shares_left_out_note(left) in row["note"] for row in rows_of(plan, "enrichment"))
        assert set(called) <= set(plan.uns["enrichment"]["table"]["group"])
        record = plan.uns["rank_genes_groups"]
        assert list(record) == ["params", "names", "scores", "logfoldchanges", "pvals", "pvals_adj"]
        fields = np.asarray(record["names"]).dtype.names
        assert left in fields
        adata.uns.update(plan.uns)
        for suffix in ("h5ad", "zarr"):
            path = tmp_path / f"{called[0].replace('/', '-')}.{suffix}"
            adata.write_h5ad(path) if suffix == "h5ad" else adata.write_zarr(path)
            back = ad.read_h5ad(path) if suffix == "h5ad" else ad.read_zarr(path)
            assert np.asarray(back.uns["rank_genes_groups"]["names"]).dtype.names == fields
            assert back.uns["enrichment"]["table"]["group"].tolist() == plan.uns["enrichment"]["table"]["group"].tolist()
            assert sc.get.rank_genes_groups_df(back, group=left)["names"].tolist() == record["names"][left].tolist(), suffix
    # A group of no name has no field: no such record is written, and its row says why.
    for called, nameless in ((["", "B"], ""), (["B", "B"], "B")):
        plan = planned(golden_adata(), called)
        assert {(row["status"], row["note"]) for row in rows_of(plan, "rank_genes_groups")} == {("not-applied", nameless_group_note(nameless))}
        assert {row["status"] for row in rows_of(plan, "enrichment")} == {"write"} and not any(key.startswith("rank_genes_groups") for key in plan.uns)
    assert nameless_group(_markers_result("wilcox", "bh")) is None


@pytest.mark.core
def test_a_category_given_a_name_no_file_holds_as_a_key_says_so_once_in_its_row(tmp_path: Path) -> None:
    adata = _small()
    adata.uns["scrublet"] = {"batched_by": "batch", "batches": {"x": {"threshold": 0.5}, "y": {"threshold": 0.25}}}

    def renamed(name: str) -> tuple[Any, dict[str, Any]]:
        overlays = {"field-overlays": _names_step({}, [("batch", "y", name)])}
        held = adata.copy()
        plan = _session(tmp_path, [], view=overlays, name="named.cellucid-session").apply(held, dry_run=False).plan
        (row,) = [row for row in plan.rows if row.kind == "categories-renamed"]
        return row, held.uns["scrublet"]["batches"]

    row, batches = renamed("NK/T")
    assert (row.status, row.note) == ("write", unheld_key_note("NK/T", "NK_T", ["scrublet"]))
    assert row.note is not None and "doublet scores by this column name it \"NK_T\"" in row.note and "Marker genes" not in row.note
    assert batches == {"x": {"threshold": 0.5}, "NK_T": {"threshold": 0.25}}
    row, batches = renamed("NK T")
    assert (row.status, row.note) == ("write", None) and list(batches) == ["x", "NK T"]
    # Where no record names a group by a key, there is nothing to say.
    del adata.uns["scrublet"]
    adata.uns["paga"] = {"groups": "batch"}
    overlays = {"field-overlays": _names_step({}, [("batch", "y", "NK/T")])}
    plan = _session(tmp_path, [], view=overlays, name="plain.cellucid-session").apply(adata)
    assert [row.note for row in plan.rows if row.kind == "categories-renamed"] == [None]


@pytest.mark.core
def test_a_latent_space_the_object_holds_of_its_own_keeps_its_loadings_and_record_out(golden: CellucidSession) -> None:
    entry = EXPECTED["apply"]["with"]
    adata = golden_adata()
    own = np.arange(adata.n_obs * 2, dtype=np.float32).reshape(adata.n_obs, 2)
    for slot, keys in entry["holds"].items():
        for key in keys:
            getattr(adata, slot)[key] = own
    plan = golden.apply(adata, history=entry["history"], branch=entry["branch"], step=entry["step"])
    assert (plan.history, plan.branch, plan.step) == (entry["expect"]["history"], entry["expect"]["branch"], entry["expect"]["step"])
    assert {"obs": list(plan.requires.obs), "var": list(plan.requires.var)} == entry["requires"]
    assert _rows(plan) == entry["rows"]
    report = plan.apply()
    assert report.applied is entry["applied"]
    assert [{"name": column["name"], "values": adata.var[column["name"]].tolist()} for column in entry["var_columns"]] == entry["var_columns"]
    # The object's own latent space is as it was, and neither the loadings nor the record of the other went beside it.
    assert np.array_equal(adata.obsm["X_pca"], own) and "PCs" not in adata.varm and "pca" not in adata.uns


@pytest.mark.core
def test_a_key_held_in_another_letter_case_is_never_written_over(golden: CellucidSession) -> None:
    adata = golden_adata()
    for slot, keys in FOLDED["holds"].items():
        for key in keys:
            getattr(adata, slot)[key] = np.zeros((adata.n_obs, 2), dtype=np.float32)
    rows = {row["name"]: row for row in _rows(golden.apply(adata, branch=FOLDED["branch"]))}
    assert [rows[row["name"]] for row in FOLDED["rows"]] == FOLDED["rows"]


@pytest.mark.core
def test_the_follows_rule_and_the_eigenvalues_with_rule_give_the_shared_rows(golden: CellucidSession) -> None:
    """``apply.follows``: the trajectory's tip (or the merge after it) on a fresh object, one that holds a column or a
    diffusion map of its own under the key where the case says. A graph of groups and its sizes are written only where
    their column, as the apply leaves it, holds the categories they were computed by; the eigenvalues only with their
    eigenvectors. The computed rows are the web app's and cellucid-r's."""
    cases = EXPECTED["apply"]["follows"]
    assert cases
    for entry in cases:
        adata = golden_adata()
        for slot, keys in entry.get("holds", {}).items():
            for key in keys:
                if slot == "obs":
                    adata.obs[key] = adata.obs["leiden"].copy()
                else:
                    getattr(adata, slot)[key] = np.zeros((adata.n_obs, 2), dtype=np.float32)
        plan = golden.apply(adata, history=entry["history"], branch=entry["branch"], step=entry["step"])
        assert (plan.history, plan.branch, plan.step) == (entry["expect"]["history"], entry["expect"]["branch"], entry["expect"]["step"]), entry["name"]
        assert [row for row in _rows(plan) if row["kind"] == "computed"] == entry["rows"], entry["name"]
        # What is not applied is left out of the object.
        report = plan.apply()
        for row in entry["rows"]:
            slot, _, key = row["name"].partition("/")
            if row["status"] == "not-applied" and not entry.get("holds", {}).get(slot):
                assert key not in getattr(report.adata, slot), (entry["name"], row["name"])


def _seeded(seed: dict[str, Any]) -> dict[str, Any]:
    """What a chain's object holds of its own in ``uns['cellucid']``: the quantiles float32, as written."""
    quantiles = seed["outlierQuantiles"]
    fields = {name: np.asarray(values, dtype=np.float32) for name, values in quantiles["fields"].items()}
    return {**copy.deepcopy(seed), "outlierQuantiles": {**quantiles, "fields": fields}}


@pytest.mark.core
def test_the_golden_chains_give_the_shared_rows_and_records(golden: CellucidSession) -> None:
    """``apply.chains``: tips applied one after another to a fresh object. "held": a step that no longer mounts PAGA's
    result and merges two of its groups takes its elements off the object, by the labeling the record keeps with them.
    "renamed": every record of ``uns['cellucid']`` that names a column names it by its new name, so do scanpy's records
    of the object's own (one keyed by the column under the key of its new name, one of no structure scanpy has as it
    was), and the computed column renamed is there already the second time. "followed": PAGA and its sizes follow the
    clustering renamed. The rows and records are the web app's and cellucid-r's."""
    chains = EXPECTED["apply"]["chains"]
    assert [chain["name"] for chain in chains] == ["held", "renamed", "followed"]
    for chain in chains:
        adata = golden_adata()
        if chain["seed"] is not None:
            adata.uns["cellucid"] = _seeded(chain["seed"])
        for key, value in (chain["seed_uns"] or {}).items():
            adata.uns[key] = _as_read(value)
        for entry in chain["steps"]:
            where = f"{chain['name']}, {entry['name']}"
            plan = golden.apply(adata, history=entry["history"], branch=entry["branch"], step=entry["step"])
            assert (plan.history, plan.branch, plan.step) == (entry["expect"]["history"], entry["expect"]["branch"], entry["expect"]["step"]), where
            assert [row for row in _rows(plan) if row["kind"] in ("computed", "column-renamed")] == entry["rows"], where
            report = plan.apply()
            assert report.applied is entry["applied"], where
            adata = report.adata
        assert computed_applied(adata) == chain["computed"], chain["name"]
        for key, members in chain["uns"].items():
            assert key in adata.uns, (chain["name"], key)
            for path, value in members.items():
                held = adata.uns[key]
                for member in path.split("/") if path else []:
                    held = held[member]
                assert (held.tolist() if isinstance(held, np.ndarray) else held) == value, (chain["name"], key, path)
        for key in chain["uns_absent"]:
            assert key not in adata.uns, (chain["name"], key)
        for row in chain["steps"][-1]["rows"]:
            slot, _, key = row["name"].partition("/")
            if row["status"] == "remove":
                assert key not in getattr(adata, slot), (chain["name"], row["name"])
        if chain["cellucid"] is None:
            continue
        record = adata.uns["cellucid"]
        want = chain["cellucid"]
        assert list(record["defaults"]["obsKeys"]) == want["defaults"]["obsKeys"]
        quantiles = record["outlierQuantiles"]
        assert (quantiles["latentKey"], quantiles["minPoints"]) == (want["outlierQuantiles"]["latentKey"], want["outlierQuantiles"]["minPoints"])
        assert list(quantiles["fields"]) == list(want["outlierQuantiles"]["fields"])
        for name, values in want["outlierQuantiles"]["fields"].items():
            assert quantiles["fields"][name].dtype == np.float32 and quantiles["fields"][name].tolist() == values, name
        assert record["pulled"] == want["pulled"]


def _as_read(value: Any) -> Any:
    """A plain ``uns`` value as anndata reads it back: a list an array (text as objects), a mapping a dict."""
    if isinstance(value, Mapping):
        return {key: _as_read(item) for key, item in value.items()}
    if isinstance(value, list):
        return np.asarray(value, dtype=object if all(isinstance(item, str) for item in value) else np.float64)
    return value


@pytest.mark.core
def test_a_column_renamed_is_renamed_in_its_total_counts_record() -> None:
    """``totalCounts``' field names the column of each cell's total: an AnnData's, and a MuData's by modality."""
    from cellucid.anndata_session._columns import rename_column_records

    record: dict[str, Any] = {"totalCounts": {"field": "n_counts", "over": "all genes"}, "defaults": {"obsKeys": np.asarray(["n_counts", "x"], dtype=object)}}
    rename_column_records(record, {"n_counts": "library_size"})
    assert record["totalCounts"] == {"field": "library_size", "over": "all genes"}
    assert record["defaults"]["obsKeys"] == ["library_size", "x"]
    modal: dict[str, Any] = {"totalCounts": {"rna": {"field": "rna:total_counts", "over": "stored genes"}, "adt": {"field": "nCount_ADT", "over": "all genes"}}}
    rename_column_records(modal, {"rna:total_counts": "rna:depth"})
    assert modal["totalCounts"] == {"rna": {"field": "rna:depth", "over": "stored genes"}, "adt": {"field": "nCount_ADT", "over": "all genes"}}
    untouched = {"totalCounts": {"field": "n_counts", "over": "all genes"}}
    rename_column_records(untouched, {"other": "renamed"})
    assert untouched == {"totalCounts": {"field": "n_counts", "over": "all genes"}}


@pytest.mark.core
def test_a_cell_and_cells_are_written_as_the_shared_cell_references_say() -> None:
    """``computed_cell_refs.json``: a result's cell is its row on the object, from 0 (scanpy's ``iroot``), its cells the
    object's names of them in their order (Palantir's waypoints). An object an apply writes is in original order (one in
    a stored order is refused first), so the row is the position; the browser's copy of a priority-ordered file holds
    the fixture's other rows."""
    adata = ad.AnnData(obs=pd.DataFrame(index=pd.Index(CELL_REFS["obs_names"])))
    for element in CELL_REFS["elements"]:
        if element["structure"] == "uns.cell":
            carried = CarriedElement(element["slot"], element["key"], None, "final", {"form": "cell", "cell": element["position"]}, {})
            value: Any = _cell(carried, adata, None, element["key"])
            assert isinstance(value, np.integer)
            assert int(value) == CELL_REFS["original"][element["key"]]
        else:
            carried = CarriedElement(element["slot"], element["key"], None, "final", {"form": "cells"}, {"values": np.asarray(element["positions"], dtype=np.uint32)})
            value = _cells(carried, adata, adata, None, element["key"])
            assert value.tolist() == CELL_REFS["original"][element["key"]]


def _cell_refs_stored(*, mudata: bool) -> Any:
    """``computed_cell_refs.json``'s cells in the file's priority order, holding each element as that file does
    (``priority``): the root's cell under scanpy's ``iroot`` and again under a key the record of computed results
    names, its cells by name; a MuData's modality (every cell measured) holds them too, of its own rows."""
    from cellucid.prepare_data._priority import ORIGINAL_POSITION_COLUMN, prefix_levels

    names = np.asarray(CELL_REFS["obs_names"], dtype=object)
    rows = np.asarray(CELL_REFS["priority"]["rows"], dtype=np.int64)
    stored = CELL_REFS["priority"]

    def holding(what: Any) -> Any:
        what.uns["iroot"] = np.int64(stored["iroot"])
        what.uns["iroot_2"] = np.int64(stored["iroot"])
        what.uns["palantir_waypoints"] = np.asarray(stored["palantir_waypoints"], dtype=object)
        return what

    root = ad.AnnData(obs=pd.DataFrame({ORIGINAL_POSITION_COLUMN: rows.astype(np.uint32)}, index=pd.Index(names[rows])))
    record = [{"id": "0" * 64, "code": "", "method": "dpt", "recipe": {}, "keys": ["uns/iroot_2", *(["rna:uns/iroot_2"] if mudata else [])], "tables": [], "follows": []}]
    priority = {"seed": np.int64(CELL_REFS["seed"]), "specVersion": np.int64(1), "nObs": np.int64(CELL_REFS["n"]), "levels": prefix_levels(CELL_REFS["n"])}
    if not mudata:
        holding(root).uns["cellucid"] = {"priority": priority, "computed": json.dumps(record)}
        return root
    modality = holding(ad.AnnData(obs=pd.DataFrame({ORIGINAL_POSITION_COLUMN: rows.astype(np.uint32)}, index=pd.Index(names[rows]))))
    mdata = md.MuData({"rna": modality})
    mdata.obs[ORIGINAL_POSITION_COLUMN] = rows.astype(np.uint32)
    holding(mdata).uns["cellucid"] = {"priority": priority, "computed": json.dumps(record)}
    return mdata


@pytest.mark.core
@pytest.mark.parametrize("mudata", [False, True], ids=["AnnData", "MuData"])
def test_a_cell_named_by_its_row_is_the_same_cell_once_the_order_is_restored(mudata: bool) -> None:
    """A row names a cell only in the order it was written in: the file's own ``iroot`` and a cell its record of
    computed results names, at the file's priority rows (``computed_cell_refs.json``), name the same cells once
    ``restore_original_order`` puts the rows back, in the root and in each modality; cells named by name stay."""
    restored = cellucid.restore_original_order(_cell_refs_stored(mudata=mudata))
    held = [restored, *(restored.mod.values() if mudata else [])]
    for adata in held:
        assert list(adata.obs_names) == CELL_REFS["obs_names"]
        for key in ("iroot", "iroot_2"):
            assert isinstance(adata.uns[key], np.int64), key
            assert int(adata.uns[key]) == CELL_REFS["original"]["iroot"], key
        assert list(adata.uns["palantir_waypoints"]) == CELL_REFS["original"]["palantir_waypoints"]


@pytest.mark.core
def test_a_cell_is_the_one_structure_uns_holds_as_one_number() -> None:
    """What moves a cell named by its row with the cells (``cell_row_keys``) tells it by its value: of every structure
    a computed result writes in ``uns``, only a cell is held as one number."""
    structures = computed_structures()
    scalars = {name for name, entry in structures["structures"].items() if entry["slot"] == "uns" and entry["encoding"] == "numeric-scalar"}
    assert scalars == {name for name, entry in structures["structures"].items() if entry["slot"] == "uns" and entry["form"] == "cell"} == {"uns.cell"}


def test_the_applied_object_with_pandas_strings_writes_and_reads_back_with_anndata(golden: CellucidSession, tmp_path: Path) -> None:
    """Names held as pandas' own strings (as anndata reads a nullable-string-array, which it writes of every index
    with pandas 3): every branch tip applied, written and read back. The round-trip matrix
    (``test_anndata_round_trip.py``) holds the object of plain text to the golden through every writer."""
    adata = golden_adata()
    adata.obs_names = pd.Index(adata.obs_names, dtype="string")
    adata.var_names = pd.Index(adata.var_names, dtype="string")
    for name in BRANCHES:
        golden.apply(adata, branch=name, dry_run=False, overwrite=OVERWRITE[name])
    with ad.settings.override(allow_write_nullable_strings=True):
        adata.write_h5ad(tmp_path / "applied.h5ad")
        adata.write_zarr(tmp_path / "applied.zarr")
    for read in (ad.read_h5ad(tmp_path / "applied.h5ad"), ad.read_zarr(tmp_path / "applied.zarr")):
        _assert_elements(read, COMPUTED["elements"], relabel=RELABELED)
        assert computed_applied(read) == COMPUTED["record"]
        # A table is indexed by the object's own names, in their own type.
        for key, table in [*read.obsm.items(), *read.varm.items()]:
            if isinstance(table, pd.DataFrame):
                names = read.obs_names if key in read.obsm else read.var_names
                assert table.index.equals(names) and table.index.dtype == names.dtype, key
        for key, want in EXPECTED["apply"]["analyses"].items():
            assert_analysis(read.uns[key], _on_fresh(want), key)
            assert same_record(read.uns[key], adata.uns[key])
        # Read back, the steps are already there: nothing to write.
        for name in BRANCHES:
            assert _writes(golden.apply(read, branch=name)) == AGAIN[name], name


def test_scanpy_repeats_a_marker_genes_result_from_what_its_record_says(golden: CellucidSession) -> None:
    """The example of :func:`cellucid.analyses_applied`: the values made in two lines, then scanpy's own test of them.

    An exact result is the one scanpy cannot repeat, and its record says which it is."""
    import scanpy as sc
    import scipy.sparse as sp
    from scipy.stats import norm

    adata = golden_adata()
    golden.apply(adata, branch="Prepare", dry_run=False)

    def scores(data: Any, params: Mapping[str, Any]) -> dict[str, pd.Series]:
        sc.tl.rank_genes_groups(data, params["groupby"], reference=params["reference"], method=params["method"],
                                tie_correct=params["tie_correct"], use_raw=False)
        return {group: sc.get.rank_genes_groups_df(data, group=group).set_index("names")["scores"] for group in data.uns["rank_genes_groups"]["names"].dtype.names}

    entries = [entry for entry in cellucid.analyses_applied(adata) if entry["kind"] == "markers"]
    assert [entry["provenance"]["values"]["target"]["rule"] for entry in entries] == ["fixed", "median"]
    counts = sp.csr_matrix(adata.X).toarray().astype(np.float64)
    totals = pd.Series(counts.sum(axis=1), index=adata.obs_names)
    conventions: list[str] = []
    for entry in entries:
        key, target = entry["key"], entry["provenance"]["values"]["target"]["sum"]
        params = adata.uns[key]["params"]
        again = adata.copy()
        sc.pp.normalize_total(again, target_sum=target)
        # With the cells' totals in an obs column, that column scales them.
        by_column = sp.diags(target / totals.to_numpy()) @ adata.X
        np.testing.assert_allclose(by_column.toarray(), sp.csr_matrix(again.X).toarray(), rtol=1e-6)
        sc.pp.log1p(again)
        # The same values as the viewer computes them: a cell's factor kept in 32 bits, then the count times it. Cells
        # whose counts are the same share of their totals then tie or not by a last bit, as they do in scanpy's order
        # of the operations, but not the same cells: so the lines are held to the values, and scanpy's test of the
        # viewer's own to the scores.
        viewer = adata.copy()
        viewer.X = np.log1p(counts * (target / totals.to_numpy()).astype(np.float32).astype(np.float64)[:, None]).astype(np.float32)
        np.testing.assert_allclose(sp.csr_matrix(again.X).toarray(), viewer.X, rtol=1e-6)
        frames = {group: sc.get.rank_genes_groups_df(adata, group=group, key=key).set_index("names") for group in adata.uns[key]["names"].dtype.names}
        ours = {group: frame["scores"] for group, frame in frames.items()}
        repeated, stored = scores(viewer, params), scores(adata.copy(), params)
        assert repeated.keys() == ours.keys()
        conventions.append(params["cellucid_pvals"])
        if params["cellucid_pvals"] == "exact":
            for group, frame in frames.items():
                np.testing.assert_allclose(frame["scores"].abs(), norm.isf(frame["pvals"] / 2), rtol=1e-6, atol=1e-6, err_msg=f"{key} {group}")
            assert max(float((repeated[group][values.index] - values).abs().max()) for group, values in ours.items()) > 0.01
        else:
            for group, values in ours.items():
                np.testing.assert_allclose(repeated[group][values.index], values, rtol=1e-5, atol=1e-6, err_msg=f"{key} {group}")
        # The record's arguments alone, on the counts as stored, give another result.
        assert max(float((stored[group][values.index] - values).abs().max()) for group, values in ours.items()) > 0.1
    assert conventions == ["normal", "exact"]


def test_scanpy_reads_what_the_apply_wrote(golden: CellucidSession) -> None:
    import scanpy as sc
    from round_trip_dump import cache_umap_kernels

    cache_umap_kernels()

    adata = golden_adata()
    for name in BRANCHES:
        golden.apply(adata, branch=name, dry_run=False, overwrite=OVERWRITE[name])
    # The cells the results were computed on, as a person would take them: those with a cluster.
    computed_on = adata[adata.obs["leiden_2"].notna()].copy()
    assert computed_on.n_obs == len(COMPUTED["scope"]["cells"])
    assert computed_on.uns["neighbors"]["connectivities_key"] in computed_on.obsp
    sc.tl.umap(computed_on, random_state=0)
    assert computed_on.obsm["X_umap"].shape == (computed_on.n_obs, 2) and np.isfinite(computed_on.obsm["X_umap"]).all()
    # scanpy's own readers of the Marker genes record, PCA and the gene selection.
    markers = {key: want for key, want in EXPECTED["apply"]["analyses"].items() if "names" in want}
    assert list(markers) == ["rank_genes_groups", "rank_genes_groups_2"]
    for key, want in markers.items():
        group = want["names"]["$records"]["fields"][0]["name"]
        frame = sc.get.rank_genes_groups_df(adata, group=group, key=key)
        assert frame["names"].tolist() == want["names"]["$records"]["fields"][0]["values"]
    assert computed_on.obsm["X_pca"].shape[1] == computed_on.varm["PCs"].shape[1] == len(computed_on.uns["pca"]["variance"])
    # PCA's record keeps the means it centred each gene by, NaN for a gene outside its selection.
    assert computed_on.uns["pca"]["mean"].shape == (computed_on.n_vars,)
    assert np.isfinite(computed_on.uns["pca"]["mean"][computed_on.var["highly_variable"].to_numpy()]).all()
    sc.pp.neighbors(computed_on, use_rep="X_pca")
    assert computed_on.var["highly_variable"].dtype == bool
    # scanpy's plots of the embeddings and their densities, on the keys and records the apply wrote.
    plt = pytest.importorskip("matplotlib.pyplot")
    for result in COMPUTED["record"]:
        if result["method"] != "embedding-density":
            continue
        key = next(name.partition("/")[2] for name in result["keys"] if name.startswith("obs/"))
        basis = result["recipe"]["params"]["basis"].removeprefix("X_")
        # The record as scanpy writes it: a density over every cell has a covariate of None.
        assert computed_on.uns[f"{key}_params"]["covariate"] == result["recipe"]["params"]["groupby"]
        assert computed_on.obs[key].between(0, 1).all()
        if result["recipe"]["params"]["dimensions"] == 2:
            sc.pl.embedding_density(computed_on, basis=basis, key=key, show=False)
        else:
            # scanpy's density plot takes 2 components (and its tl.embedding_density computes none of 3): a density of
            # a layout in 3D is a column its 3D plot draws.
            with pytest.raises(ValueError):
                sc.pl.embedding_density(computed_on, basis=basis, key=key, show=False)
            sc.pl.embedding(computed_on, basis=basis, projection="3d", color=key, show=False)
    sc.pl.tsne(computed_on, color="tsne_density_leiden_2", show=False)
    sc.pl.draw_graph(computed_on, layout="fa", color="tsne_density_leiden_2", show=False)
    for key in ("tsne", "draw_graph", "draw_graph_3d"):
        assert computed_on.uns[key]["params"] == COMPUTED["elements"][f"uns/{key}"]["value"]["params"]
    plt.close("all")


def test_scanpy_reads_the_clusterings_and_scores_the_apply_wrote(golden: CellucidSession) -> None:
    """The tip of "Clustering" applied: scanpy's dot plot orders leiden_R by the dendrogram the apply wrote without
    computing one (``dendrogram=True``), and its plots read the sub-clustering, the ladder's rungs, the cell cycle's
    phase and scores and Gene signature's score as columns of their own."""
    import scanpy as sc

    plt = pytest.importorskip("matplotlib.pyplot")
    adata = golden_adata()
    for name in BRANCHES[: BRANCHES.index("Clustering") + 1]:
        golden.apply(adata, branch=name, dry_run=False, overwrite=OVERWRITE[name])
    computed_on = adata[adata.obs["leiden_R"].notna()].copy()
    tree = next(result for result in COMPUTED["results"] if result["method"] == "dendrogram")
    key = tree["keys"][0].partition("/")[2]
    assert key == "dendrogram_leiden_R" and computed_on.uns[key]["groupby"] == ["leiden_R"]
    written = computed_on.uns[key]
    sc.pl.dotplot(computed_on, ["NKG7", "GNLY", "CD3E", "IL7R"], groupby="leiden_R", dendrogram=True, show=False)
    # Read, not computed again: scanpy writes a dendrogram it computes under the key.
    assert computed_on.uns[key] is written
    order = [computed_on.obs["leiden_R"].cat.categories[at] for at in written["categories_idx_ordered"]]
    assert order == written["dendrogram_info"]["ivl"]
    rungs = [name.partition("/")[2] for result in COMPUTED["record"] if result["method"] == "leiden" for name in result["keys"] if name.startswith("obs/leiden_r")]
    assert rungs == ["leiden_r0.25", "leiden_r0.75", "leiden_r1.5"]
    assert computed_on.obs["phase"].cat.categories.tolist() == COMPUTED["elements"]["obs/phase"]["categories"]
    for column in ("S_score", "G2M_score", "NK markers"):
        assert computed_on.obs[column].dtype == np.float32 and computed_on.obs[column].notna().all(), column
    # Gene signature's score is of every cell, so the cells outside the clusterings hold one too.
    assert adata.obs["NK markers"].notna().all()
    sc.pl.embedding(computed_on, basis="umap_2", color=["leiden_R", *rungs, "phase", "S_score", "G2M_score", "NK markers"], show=False)
    sc.pl.violin(computed_on, keys=["NK markers"], groupby="phase", show=False)
    # The cut's tip after it, with overwrite: leiden_R holds the cut's categories, and the dendrogram of the
    # sub-clustering's is gone, so the dot plot draws from the object as it is (scanpy computes its own tree).
    golden.apply(adata, branch="Cut", dry_run=False, overwrite=OVERWRITE["Cut"])
    assert key not in adata.uns
    cut_on = adata[adata.obs["leiden_R"].notna()].copy()
    assert cut_on.obs["leiden_R"].cat.categories.size == 13
    # scanpy's own dendrogram averages X by group in a pandas frame, which takes dense values.
    cut_on.X = cut_on.X.toarray()
    sc.pl.dotplot(cut_on, ["NKG7", "GNLY", "CD3E", "IL7R"], groupby="leiden_R", dendrogram=True, show=False)
    assert len(cut_on.uns[key]["categories_ordered"]) == 13
    plt.close("all")


def test_scanpy_reads_the_quality_checks_the_apply_wrote(golden: CellucidSession) -> None:
    """The tip of "Quality" applied: scanpy's score distribution reads the doublets' record by sample, the sample
    whose scores found no threshold drawn with none and its cells left uncalled; its plots read every quality
    check and graph tool's column, and the agreement's and the enrichment's records and index cells are scanpy's
    plain values."""
    import scanpy as sc

    plt = pytest.importorskip("matplotlib.pyplot")
    adata = golden_adata()
    for name in BRANCHES:
        golden.apply(adata, branch=name, dry_run=False, overwrite=OVERWRITE[name])
    keys = {result["method"]: [name.partition("/")[2] for name in result["keys"]] for result in COMPUTED["record"]}
    score, predicted, record = keys["scrublet"]
    assert (score, predicted, record) == ("doublet_score", "predicted_doublet", "scrublet")
    scrublet = adata.uns[record]
    samples = adata.obs["sample"].cat.categories.tolist()
    assert scrublet["batched_by"] == "sample" and sorted(scrublet["batches"]) == sorted(samples)
    # The sample of six cells found no threshold: its record holds none, and its cells a score and no call.
    small = adata.obs["sample"] == samples[-1]
    assert scrublet["batches"][samples[-1]].get("threshold") is None
    assert all(isinstance(scrublet["batches"][sample]["threshold"], float) for sample in samples[:-1])
    assert adata.obs[predicted].dtype == "boolean"
    assert adata.obs.loc[small, predicted].isna().all() and adata.obs.loc[~small, predicted].notna().all()
    assert adata.obs[score].notna().all()
    axes = sc.pl.scrublet_score_distribution(adata, show=False)
    assert np.asarray(axes).shape == (len(samples), 2)
    # The rest is of the T and NK cells; t-SNE's quality travels as its recipe alone, so it is not on the object.
    computed_on = adata[adata.obs["leiden_R"].notna()].copy()
    carried = {result["id"] for result in COMPUTED["results"] if result["carried"]}
    numbers = [name for result in COMPUTED["record"] if result["id"] in carried and result["method"] in {"layout-quality", "label-purity", "batch-mixing"}
               for name in (key.partition("/")[2] for key in result["keys"])]
    numbers += [keys["label-propagation"][1], keys["condition-enrichment"][0]]
    for column in numbers:
        assert computed_on.obs[column].dtype == np.float32, column
    propagated = keys["label-propagation"][0]
    assert computed_on.obs[propagated].dtype == "category" and computed_on.obs[propagated].notna().all()
    agreement, agreement_record = keys["label-agreement"]
    significant = keys["condition-enrichment"][1]
    for flag in (agreement, significant):
        assert computed_on.obs[flag].dtype in ("boolean", bool), flag
    # A record's numbers are numpy's, its names text, and the enrichment's index cells are the cells' names.
    assert 0 <= float(adata.uns[agreement_record]["ari"]) <= 1
    index = adata.uns[keys["condition-enrichment"][3]]
    assert len(index) > 0 and set(index) <= set(computed_on.obs_names)
    sc.pl.embedding(computed_on, basis="umap_2", color=[score, *numbers, propagated], show=False)
    sc.pl.violin(computed_on, keys=[keys["batch-mixing"][0]], groupby="cell_type", show=False)
    plt.close("all")


def test_the_corrections_the_apply_wrote_are_read_and_the_tables_rebuild_the_corrected_values(golden: CellucidSession) -> None:
    """The tip of "Integration" applied: Harmony's record says each batch's cells and how far they moved from the
    components it corrected, and scanpy's neighbors read the space beside it; ComBat's two tables rebuild the values its
    components were computed of, as the guide's lines do (a gene's value times its batch's scale, plus its stratum's
    shift); and scanpy draws a layout of BBKNN's graph by the record beside it, colored by the clusters of that graph and
    by how the batches mix, and one of the graph of two latent spaces, in which each cell has the neighbors asked for,
    colored by its weight of the first."""
    import scanpy as sc

    plt = pytest.importorskip("matplotlib.pyplot")
    adata = golden_adata()
    # The columns name the categories as they were when ComBat ran; the apply renames one of them after.
    kinds = adata.obs["cell_type"].astype(str)
    golden.apply(adata, branch="Integration", dry_run=False)
    said = adata.uns["pca_combat"]["combat"]
    assert (said["batch_key"], list(said["covariates"])) == ("sample", ["cell_type"])
    assert list(adata.varm["combat_scale"].columns) == list(said["batches"]) and list(adata.varm["combat_shift"].columns) == list(said["strata"])
    target = next(result for result in COMPUTED["record"] if result["method"] == "combat")["recipe"]["params"]["target_sum"]
    on = adata.obs["leiden_bbknn"].notna().to_numpy()
    genes = adata.varm["combat_scale"].notna().all(axis=1).to_numpy()
    counts = np.asarray(adata.X[on].todense(), dtype=np.float64)
    values = np.log1p(counts / counts.sum(axis=1, keepdims=True) * target)[:, genes]
    batch = adata.obs["sample"].astype(str)[on]
    stratum = batch + " & " + kinds[on]
    corrected = values * adata.varm["combat_scale"].loc[genes, batch].to_numpy().T + adata.varm["combat_shift"].loc[genes, stratum].to_numpy().T
    components = (corrected - corrected.mean(axis=0)) @ adata.varm["PCs_combat"][genes]
    np.testing.assert_allclose(components, adata.obsm["X_pca_combat"][on], atol=1e-4)

    # How far a batch moved is its cells' mean distance as a share of the space's spread, their root mean square distance from its mean.
    before, moved = adata.obsm["X_pca"][on], adata.obsm["X_pca_harmony"][on]
    batches = pd.DataFrame(adata.uns["harmony"]["batches"]).set_index("name")
    distance = pd.Series(np.linalg.norm(moved - before, axis=1)).groupby(batch.to_numpy())
    assert batches["cells"].to_dict() == distance.size().to_dict()
    spread = np.sqrt(np.square(before - before.mean(axis=0)).sum(axis=1).mean())
    np.testing.assert_allclose(batches["moved"], (distance.mean() / spread)[batches.index], rtol=1e-4)

    computed_on = adata[on].copy()
    sc.pp.neighbors(computed_on, use_rep="X_pca_harmony", key_added="neighbors_harmony", random_state=0)
    sc.tl.umap(computed_on, neighbors_key="bbknn", random_state=0)
    sc.pl.umap(computed_on, color=["leiden_bbknn", "sample_lisi_combat", "sample_lisi_before_combat"], show=False)

    joined = next(result for result in COMPUTED["record"] if result["method"] == "weighted-neighbors")["recipe"]["params"]
    assert set(np.diff(computed_on.obsp["wnn_distances"].tocsr().indptr)) == {joined["n_neighbors"]}
    assert computed_on.obs["RNA.weight"].between(0, 1).all() and adata.obs.loc[~on, "RNA.weight"].isna().all()
    sc.tl.umap(computed_on, neighbors_key="wnn", random_state=0)
    sc.pl.umap(computed_on, color="RNA.weight", show=False)
    plt.close("all")


def test_scanpy_reads_the_reference_mapping_the_apply_wrote(golden: CellucidSession) -> None:
    """The tip of "Quality" applied, its last step the T and NK cells mapped onto a reference: the labels carried are a
    categorical of the reference's cell types on the cells mapped, their confidence float32 shares, the projection and
    the placement arrays of those cells that scanpy's plots draw, and the record scanpy's plain values, the two density
    grids of the placement 64 by 64."""
    import scanpy as sc

    plt = pytest.importorskip("matplotlib.pyplot")
    adata = golden_adata()
    for name in BRANCHES:
        golden.apply(adata, branch=name, dry_run=False, overwrite=OVERWRITE[name])
    mapping = next(result for result in COMPUTED["record"] if result["method"] == "ingest")
    labels, confidence, projection, placement, record = (name.partition("/")[2] for name in mapping["keys"])
    mapped = adata.obs[labels].notna()
    assert mapped.sum() == len(COMPUTED["scope"]["cells"])
    computed_on = adata[mapped].copy()
    assert computed_on.obs[labels].cat.categories.tolist() == COMPUTED["elements"][f"obs/{labels}"]["categories"]
    assert computed_on.obs[confidence].dtype == np.float32 and computed_on.obs[confidence].between(0, 1).all()
    assert adata.obs.loc[~mapped, confidence].isna().all()
    assert computed_on.obsm[projection].shape == (computed_on.n_obs, mapping["recipe"]["params"]["n_pcs"])
    assert computed_on.obsm[placement].shape == (computed_on.n_obs, 2) and np.isfinite(computed_on.obsm[placement]).all()
    written = adata.uns[record]
    assert dict(written["labels"]) == {labels: "cell_type"} and written["embedding"]["key"] == placement
    # Each density grid a matrix of 64 rows of the second axis's bins, row by row as the session holds it.
    for side in ("reference", "query"):
        grid = COMPUTED["elements"][f"uns/{record}"]["value"]["density"][side]
        assert np.asarray(written["density"][side]).shape == tuple(grid["shape"]) == (64, 64), side
        assert np.asarray(written["density"][side]).ravel().tolist() == grid["values"], side
    sc.pl.embedding(computed_on, basis=placement, color=[labels, confidence], show=False)
    sc.pl.violin(computed_on, keys=[confidence], groupby=labels, show=False)
    plt.close("all")


# =============================================================================
# The MuData golden
# =============================================================================


@pytest.mark.core
def test_a_modalitys_results_are_written_into_the_modality_on_its_own_rows() -> None:
    session = read_session(MUDATA_GOLDEN)
    mdata = golden_mudata()
    tip, again = MUDATA_EXPECTED["apply"]["sequence"]
    plan = session.apply(mdata, history=tip["history"], branch=tip["branch"], step=tip["step"], overwrite=tip["overwrite"])
    assert (plan.history, plan.branch, plan.step) == (tip["expect"]["history"], tip["expect"]["branch"], tip["expect"]["step"])
    assert _rows(plan) == tip["rows"]
    assert plan.apply().applied is tip["applied"]
    elements = MUDATA_EXPECTED["computed"]["elements"]
    _assert_elements(mdata, {name: {key: value for key, value in want.items() if key != "modality"} for name, want in elements.items()})
    # Nothing of a modality's computation is global.
    assert "total_counts" not in mdata.obs and "X_pca" not in mdata.obsm and "pca" not in mdata.uns
    assert computed_applied(mdata) == MUDATA_EXPECTED["computed"]["record"]
    second = session.apply(mdata, history=again["history"], branch=again["branch"], step=again["step"], dry_run=False)
    assert _rows(second.plan) == again["rows"] and second.applied is again["applied"]


@pytest.mark.core
def test_a_modalitys_graph_of_groups_is_held_to_the_modalitys_own_column() -> None:
    """The MuData golden's follows cases: PAGA by ``rna``'s own cell types, applied where the object's ``rna``
    column has other categories, or none, is not written, nor its sizes; the browser's copy plans the same rows."""
    session = read_session(MUDATA_GOLDEN)
    assert MUDATA_EXPECTED["apply"]["follows"]
    for case in MUDATA_EXPECTED["apply"]["follows"]:
        mdata = golden_mudata()
        if case["column"] is None:
            del mdata.mod["rna"].obs["cell_type"]
        else:
            column = case["column"]
            mdata.mod["rna"].obs["cell_type"] = pd.Categorical.from_codes(column["codes"], categories=column["categories"])
        plan = session.apply(mdata)
        assert [row for row in _rows(plan) if row["kind"] == "computed"] == case["rows"], case["name"]


@pytest.mark.core
@pytest.mark.parametrize("pulled", [False, True], ids=["the modality alone", "a pulled copy"])
def test_a_modalitys_own_column_is_renamed_relabeled_and_recolored_in_the_modality(tmp_path: Path, pulled: bool) -> None:
    """The MuData golden's branch "Names" (``apply.columns``): the column changes where it lies, with its colors and the
    modality's records by it, a copy mudata pulled into the global obs with it; again, and on the file read back,
    nothing is written."""
    session = read_session(MUDATA_GOLDEN)
    want = MUDATA_EXPECTED["apply"]["columns"]
    mdata = golden_mudata()
    modality, was, key = mdata.mod[want["modality"]], want["was"], want["key"]
    shown = f"{want['modality']}:{key}"
    if pulled:
        mdata.pull_obs(columns=[was], mods=[want["modality"]])
        assert f"{want['modality']}:{was}" in mdata.obs
    globally = list(mdata.obs.columns)
    plan = session.apply(mdata, branch=want["branch"])
    assert plan.step == want["step"] and _rows(plan) == want["rows"]
    report = plan.apply()
    assert [{"kind": entry.kind, "column": entry.column, "from": entry.from_, "to": entry.to} for entry in report.provenance.renamed] == want["renamed"]
    frames = [(modality.obs, key), *([(mdata.obs, shown)] if pulled else [])]
    for obs, name in frames:
        assert obs[name].cat.categories.tolist() == want["column"]["categories"] and obs[name].cat.codes.tolist() == want["column"]["codes"]
    assert was not in modality.obs and list(mdata.obs.columns) == [name if name != f"{want['modality']}:{was}" else shown for name in globally]
    colors = modality.uns[f"{key}_colors"]
    assert colors[want["column"]["categories"].index(want["color"]["category"])] == want["color"]["color"]
    assert {name: value for name, value in mdata.uns.items() if name.startswith(want["modality"])} == ({f"{shown}_colors": colors} if pulled else {})
    assert modality.uns["paga"]["groups"] == key
    listed = [name for each in computed_applied(mdata) for name in each["keys"]]
    for now, before in want["computed"].items():
        assert now in listed and before not in listed
        assert now.partition("/")[2] in modality.uns and before.partition("/")[2] not in modality.uns
    path = tmp_path / "applied.h5mu"
    mdata.write_h5mu(path)
    for held in (mdata, md.read_h5mu(path)):
        again = session.apply(held, branch=want["branch"], dry_run=False)
        assert _rows(again.plan) == want["again"] and not again.applied


@pytest.mark.core
def test_an_element_of_a_modality_the_object_lacks_is_not_applied() -> None:
    session = read_session(MUDATA_GOLDEN)
    mdata = golden_mudata(modalities=("rna",))
    rows = _computed_rows(session.apply(mdata))
    adt = {name: row for name, row in rows.items() if name.startswith("adt:")}
    assert adt and all(row == ("not-applied", absent_modality_note(*_slot_key(name), "adt")) for name, row in adt.items())
    assert all(row[0] == "write" for name, row in rows.items() if name.startswith("rna:"))
    assert absent_modality_note("var", "highly_variable", "adt") == (
        "mod['adt'].var['highly_variable'] is an element of the modality 'adt', which this object does not have; apply the "
        "session to the MuData (or the object) it was made on."
    )


def _slot_key(name: str) -> tuple[str, str]:
    slot, _, key = name.rpartition(":")[2].partition("/")
    return slot, key


# =============================================================================
# The analysis result codec
# =============================================================================

_SPECIAL = {"NaN": math.nan, "Infinity": math.inf, "-Infinity": -math.inf, "-0": -0.0}


def _from_fixture(value: Any, *, numbers: bool) -> Any:
    """A value of ``analysis_codec.json`` as a session holds it: ``{$array, values}`` a numpy array of that
    type, ``{$undefined}`` undefined, and (``numbers``: a value, not its encoding) a number JSON cannot hold
    by its name."""
    if isinstance(value, str) and numbers and value in _SPECIAL:
        return _SPECIAL[value]
    if isinstance(value, list):
        return [_from_fixture(item, numbers=numbers) for item in value]
    if not isinstance(value, dict):
        return value
    if value.get("$undefined") is True:
        return UNDEFINED
    if isinstance(value.get("$array"), str):
        return np.asarray([_SPECIAL.get(item, item) if isinstance(item, str) else item for item in value["values"]], dtype=value["$array"])
    return {key: _from_fixture(item, numbers=numbers) for key, item in value.items()}


def _same(have: Any, want: Any) -> bool:
    """One decoded value: the same keys, items and types; numbers alike (NaN as NaN, -0 as -0); arrays of one type."""
    if isinstance(want, np.ndarray):
        return isinstance(have, np.ndarray) and have.dtype == want.dtype and np.array_equal(have, want, equal_nan=want.dtype.kind == "f")
    if isinstance(want, dict):
        return isinstance(have, dict) and list(have) == list(want) and all(_same(have[key], want[key]) for key in want)
    if isinstance(want, list):
        return isinstance(have, list) and len(have) == len(want) and all(_same(a, b) for a, b in zip(have, want, strict=True))
    if isinstance(want, float) and isinstance(have, float):
        return (math.isnan(want) and math.isnan(have)) or (have == want and math.copysign(1, have) == math.copysign(1, want))
    return bool(have is want or (type(have) is type(want) and have == want) or (isinstance(have, float) and isinstance(want, int) and have == want))


@pytest.mark.core
def test_the_analysis_codec_decodes_each_value_the_web_app_encodes() -> None:
    assert CODEC["cases"]
    for case in CODEC["cases"]:
        decoded = decode_analysis_result(_from_fixture(case["encoded"], numbers=False), case["name"])
        assert _same(decoded, _from_fixture(case["value"], numbers=True)), case["name"]
    # A value reached twice is one object, as it was encoded.
    twice = next(case for case in CODEC["cases"] if case["name"] == "one value reached twice")
    decoded = decode_analysis_result(_from_fixture(twice["encoded"], numbers=False))
    assert decoded["first"] is decoded["second"] and decoded["list"][0] is decoded["list"][1] is decoded["first"]["values"]


@pytest.mark.parametrize(
    ("encoded", "code"),
    [
        ({"$": "spline"}, "apply-result-node"),
        ({"$": "ref", "id": 0}, "apply-result-reference"),
        ({"$": "typed", "type": "Float32Array", "values": np.zeros(2, dtype=np.float64)}, "apply-result-array"),
        ({"$": "typed", "type": "Int8Array", "values": np.array([200], dtype=np.int32)}, "apply-result-array-value"),
        ({"$": "number", "value": "Inf"}, "apply-result-number"),
        ({"$": "labels", "labels": ["a"], "codes": np.array([1], dtype=np.uint8)}, "apply-result-labels"),
        ({"$": "object", "keys": ["a"], "values": []}, "apply-result-keys"),
        ({"$": "records", "length": 2, "keys": ["a"], "present": [None], "columns": [{"$": "counts", "values": np.array([1], dtype=np.uint32)}]},
         "apply-result-records"),
        (float("nan"), "apply-result-number"),
    ],
)
def test_a_node_the_codec_does_not_write_is_refused(encoded: Any, code: str) -> None:
    with refused(code):
        decode_analysis_result(encoded, "result")


@pytest.mark.parametrize(
    ("provenance", "code"),
    [
        ({"code": "markers"}, "apply-result-provenance"),
        ({"code": "markers:12"}, "apply-result-provenance"),
        ({"code": None}, "apply-result-provenance"),
        ({"arrays": ...}, "apply-result-keys"),
        ({"names": ["T cells"]}, "apply-result-provenance"),
    ],
)
def test_a_result_that_does_not_say_what_it_was_computed_on_is_refused(golden: CellucidSession, provenance: dict[str, Any], code: str) -> None:
    history = golden.history()
    result = history.step(history.head_id).state()["analysis"]["docked"]["modes"]["genesPanel"]["result"]
    said = {key: value for key, value in {**result["provenance"], **provenance}.items() if value is not ...}
    assert read_result(result, "markers")
    renamed = {**result["provenance"], "names": {"fields": {"cell_type": {"categories": {"T cells": "0"}}}}}
    assert read_result({**result, "provenance": renamed}, "markers"), "a group named since its run"
    with refused(code):
        read_result({**result, "provenance": said}, "markers")


# =============================================================================
# The rules, on small sessions
# =============================================================================

N = 6
RESULT = "a" * 64
OTHER = "b" * 64


#: The map of the objects below, by which a session tells their cells.
DRAWN = np.arange(2 * N, dtype=np.float32).reshape(N, 2)


def _fingerprint(mapping: dict[str, Any] | None = None) -> dict[str, Any]:
    """The fingerprint of an object drawn on ``DRAWN``, by default with that map alone enabled."""
    return files.fingerprint(
        cell_count=N, var_count=2, embedding="X_draw", digest=cell_order_digest(DRAWN),
        data_mapping=mapping or files.mapping(
            embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}], "defaults": {"1d": None, "2d": {"key": "X_draw", "columns": [0, 1]}, "3d": None}},
        ),
    )


def _small(*, raw: bool = False) -> ad.AnnData:
    adata = ad.AnnData(
        X=np.zeros((N, 2), dtype=np.float32),
        obs=pd.DataFrame({"batch": pd.Categorical(["x", "y"] * 3)}, index=pd.Index([f"c{i}" for i in range(N)])),
        var=pd.DataFrame(index=pd.Index(["g0", "g1"])),
    )
    adata.obsm["X_draw"] = DRAWN.copy()
    if raw:
        adata.raw = ad.AnnData(X=np.zeros((N, 3), dtype=np.float32), var=pd.DataFrame(index=pd.Index(["g0", "g1", "g2"])))
    return adata


def _result(result_id: str, elements: list[dict[str, Any]], *, method: str = "leiden", n: int = N, scope: str | None = None,
            code: str = "") -> dict[str, Any]:
    """A result as a ``computed`` value mounts it, its values by ``code``."""
    return {
        "id": result_id, "code": code, "method": method, "asked": {"type": f"compute.{method}", "v": 1, "params": {}},
        "recipe": {"method": method, "params": {}, "inputs": [], "scope": {"cells": scope, "n": n}, "seed": 0, "keys": {}},
        "elements": [
            {"slot": element["slot"], "key": element["key"], "modality": element.get("modality"), "role": element.get("role", "final"),
             "structure": element["structure"], "digest": "d" * 64, "about": element.get("about", {})}
            for element in elements
        ],
        "summary": {"cells": n},
    }


LABELS = {"slot": "obs", "key": "clusters", "structure": "obs.labels",
          "literals": {"form": "column", "kind": "categorical", "categories": ["0", "1"], "ordered": False}}
EMBEDDING = {"slot": "obsm", "key": "X_made", "structure": "obsm.embedding", "literals": {"form": "array", "shape": [N, 2]}}
GRAPH = {"slot": "obsp", "key": "connectivities", "structure": "obsp.connectivities", "role": "intermediate",
         "literals": {"form": "sparse", "format": "csr", "shape": [N, N]}}
RECORD = {"slot": "uns", "key": "neighbors", "structure": "uns.record", "role": "intermediate",
          "literals": {"form": "value", "value": {"connectivities_key": "connectivities", "params": {"n_neighbors": 2, "method": "umap"}}}}
#: Means of the raw matrix's three genes: a gene-axis element of a computation that read raw.X.
RAW_MEANS = {"slot": "raw.var", "key": "means", "structure": "var.numbers", "literals": {"form": "column", "kind": "numbers"}}
RAW_LOADINGS = {"slot": "raw.varm", "key": "PCs", "structure": "varm.loadings", "role": "intermediate", "literals": {"form": "array", "shape": [3, 2]}}
#: A table of the raw matrix's three genes (a gene trend of a computation that read raw.X).
RAW_TRENDS = {"slot": "raw.varm", "key": "gene_trends_all", "structure": "varm.table",
              "literals": {"form": "frame", "shape": [3, 2], "columns": ["0.0", "1.0"]},
              "parts": {"values": files.typed("Float32Array", np.arange(6) / 4)}}


def _parts(element: dict[str, Any], n: int = N) -> dict[str, Any]:
    if "parts" in element:
        return dict(element["parts"])
    if element["slot"] == "obs" and element["structure"] == "obs.numbers":
        return {"values": files.typed("Float32Array", np.arange(n))}
    if element["slot"] == "obs":
        return {"codes": files.typed("Int8Array", [index % 2 for index in range(n)])}
    if element["slot"] == "obsm":
        return {"values": files.typed("Float32Array", np.arange(2 * n) / 4)}
    if element["slot"] == "obsp":
        # A ring: each cell joined to the next.
        return {"indptr": files.typed("Int32Array", np.arange(n + 1) * 2),
                "indices": files.typed("Int32Array", [value for row in range(n) for value in sorted(((row - 1) % n, (row + 1) % n))]),
                "data": files.typed("Float32Array", np.full(2 * n, 0.5))}
    if element["slot"] == "var":
        return {"values": files.typed("Uint8Array", [1, 0])}
    if element["slot"] == "raw.var":
        return {"values": files.typed("Float32Array", [0.5, 1.5, 2.5])}
    if element["key"] == "outlier_thresholds":
        return {"cells": files.typed("BigInt64Array", [400, 3]), "upper": files.typed("Float64Array", [6.5, 0.25])}
    if element["slot"] == "raw.varm":
        return {"values": files.typed("Float32Array", np.arange(6) / 2)}
    return {}


def _writes(plan: ApplyPlan) -> list[tuple[str, str]]:
    """The rows an apply writes something for: each its kind and name."""
    return [(row.kind, row.name) for row in plan.rows if row.status not in ("unchanged", "not-applied")]


#: What each branch's tip writes on the object every one was applied to: nothing, but the first, which later ones go on
#: from, calls a cluster by its own number that they named.
AGAIN = {name: [("categories-renamed", "7")] if name == "Computed" else [] for name in BRANCHES}


def _session(tmp_path: Path, results: list[tuple[dict[str, Any], list[dict[str, Any]], Any, bool]], *, mapping: dict[str, Any] | None = None,
             view: dict[str, Any] | None = None, opening: dict[str, Any] | None = None,
             name: str = "computed.cellucid-session", history: str = "one", inputs: dict[str, Any] | None = None) -> CellucidSession:
    """A session of one step of ``history`` that lands ``results``: each ``(mounted result,
    elements, cells or None, carried)``, with the recipes of the results they read that
    another took the place of (``inputs``); the step also sets ``view``, and
    the dataset opens with ``opening`` beside the usual values."""
    value = {"results": [mounted for mounted, _, _, _ in results], "inputs": inputs or {}}
    carried = []
    for mounted, elements, cells, with_values in results:
        n = N if cells is None else len(cells)
        carried.append({
            "id": mounted["id"], "code": mounted["code"], "cells": cells,
            "elements": [
                {"slot": element["slot"], "key": element["key"], "modality": element.get("modality"), "role": element.get("role", "final"),
                 **({"literals": {**element["literals"], **({"shape": [n, *element["literals"]["shape"][1:]]} if element["slot"] == "obsm" else {}),
                                  **({"shape": [n, n]} if element["slot"] == "obsp" else {})},
                     "parts": _parts(element, n)} if with_values else {})}
                for element in elements
            ],
        })
    return read_session(files.session_file(
        tmp_path / name,
        fingerprint_record=_fingerprint(mapping),
        histories=[{"id": history, "name": "Computed", "root": files.state(**(opening or {})),
                   "steps": [{"type": "compute.leiden", "set": {"computed": value, **(view or {})}}]}],
        computed=carried, intermediates="include", genes={"X": ["g0", "g1"], "raw": ["g0", "g1", "g2"], "mod/rna": ["g0", "g1"], "mod/prot": ["CD3", "CD19"]},
    ))


def test_a_result_on_every_cell_and_one_on_some_of_them(tmp_path: Path) -> None:
    some = [1, 2, 4]
    session = _session(tmp_path, [
        (_result(RESULT, [LABELS, EMBEDDING]), [LABELS, EMBEDDING], None, True),
        (_result(OTHER, [{**GRAPH, "key": "sub"}, {**LABELS, "key": "sub_clusters"}], method="neighbors", n=3, scope="0" * 16),
         [{**GRAPH, "key": "sub"}, {**LABELS, "key": "sub_clusters"}], some, True),
    ])
    adata = _small()
    report = session.apply(adata, dry_run=False)
    assert [(row.name, row.status, row.cells) for row in report.plan.rows if row.kind == "computed"] == [
        ("obs/clusters", "write", N), ("obsm/X_made", "write", N), ("obsp/sub", "write", 3), ("obs/sub_clusters", "write", 3),
    ]
    # Every cell: no cell is missing.
    assert adata.obs["clusters"].tolist() == ["0", "1"] * 3
    assert adata.obsm["X_made"].tolist() == (np.arange(2 * N, dtype=np.float32).reshape(N, 2) / 4).tolist()
    # Some cells: the others have no category and no edge; an edge names its cells by their rows in the object.
    assert adata.obs["sub_clusters"].cat.codes.tolist() == [-1, 0, 1, -1, 0, -1]
    graph = adata.obsp["sub"]
    assert graph.shape == (N, N) and graph.format == "csr"
    assert sorted(zip(*graph.nonzero(), strict=True)) == [(1, 2), (1, 4), (2, 1), (2, 4), (4, 1), (4, 2)]


def test_values_stored_by_gene_are_written_only_on_the_genes_they_are_of(tmp_path: Path) -> None:
    # Two files of as many genes can list others, or the same ones in another order: a value would land on another gene.
    selection = {"slot": "var", "key": "selected", "structure": "var.selection", "literals": {"form": "column", "kind": "booleans"}}
    means = {"slot": "raw.var", "key": "means", "structure": "var.numbers", "literals": {"form": "column", "kind": "numbers"}}
    result = [(_result(RESULT, [LABELS, selection, means]), [LABELS, selection, means], None, True)]
    session = _session(tmp_path, result)

    def rows_on(genes: list[str], raw_genes: list[str]) -> list[tuple[str, str, str | None]]:
        adata = _small(raw=True)
        adata.var_names = genes
        adata.raw = ad.AnnData(X=np.zeros((N, 3), dtype=np.float32), var=pd.DataFrame(index=pd.Index(raw_genes)))
        report = session.apply(adata, dry_run=False)
        rows = [(row.name, row.status, row.note) for row in report.plan.rows if row.kind == "computed"]
        assert [name for name, status, _ in rows if status == "write"] == [
            f"{slot}/{key}" for slot, key, frame in (("obs", "clusters", adata.obs), ("var", "selected", adata.var), ("raw.var", "means", adata.raw.var))
            if key in frame
        ]
        return rows

    written = [("obs/clusters", "write", None), ("var/selected", "write", None), ("raw.var/means", "write", None)]
    assert rows_on(["g0", "g1"], ["g0", "g1", "g2"]) == written
    other = lambda name: (name, "not-applied", OTHER_GENES_NOTE)  # noqa: E731
    assert rows_on(["g1", "g0"], ["g0", "g1", "g2"]) == [written[0], other("var/selected"), written[2]]
    assert rows_on(["g0", "g1"], ["g0", "g1", "h2"]) == [written[0], written[1], other("raw.var/means")]
    # Named as an R object names them, and made unique, they are the same genes.
    assert gene_order_digest(["HLA_A", "TBCE", "TBCE"]) == gene_order_digest(["HLA-A", "TBCE", "TBCE-1"])


def _two_modalities() -> md.MuData:
    """A MuData of six cells: ``rna`` measured every one, ``prot`` cells 1, 2, 4 and 5 (rows 0 to 3)."""
    names = [f"c{i}" for i in range(N)]
    rna = ad.AnnData(X=np.zeros((N, 2), dtype=np.float32), obs=pd.DataFrame(index=pd.Index(names)), var=pd.DataFrame(index=pd.Index(["g0", "g1"])))
    measured = [names[i] for i in (1, 2, 4, 5)]
    prot = ad.AnnData(X=np.zeros((4, 3), dtype=np.float32), obs=pd.DataFrame(index=pd.Index(measured)), var=pd.DataFrame(index=pd.Index(["p0", "p1", "p2"])))
    mdata = md.MuData({"rna": rna, "prot": prot})
    mdata.obsm["X_draw"] = DRAWN.copy()
    return mdata


def test_a_partial_modalitys_per_cell_elements_go_to_its_own_rows(tmp_path: Path) -> None:
    # A computation of `prot` on the cells it measured, written into the modality on its rows.
    total = {"slot": "obs", "key": "total", "modality": "prot", "structure": "obs.numbers", "literals": {"form": "column", "kind": "numbers"}}
    latent = {**EMBEDDING, "key": "X_pca", "modality": "prot", "structure": "obsm.latent"}
    measured = [1, 2, 4, 5]
    mapping = files.mapping(
        embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}], "defaults": {"1d": None, "2d": {"key": "X_draw", "columns": [0, 1]}, "3d": None}},
        modality="rna",
    )

    def session(name: str, cells: list[int]) -> CellucidSession:
        mounted = _result(RESULT, [total, latent], method="pca", n=len(cells), scope="0" * 16)
        return _session(tmp_path, [(mounted, [total, latent], cells, True)], mapping=mapping, name=name)

    applied = session("prot.cellucid-session", measured)
    mdata = _two_modalities()
    report = applied.apply(mdata, dry_run=False)
    assert [(row.name, row.status, row.cells) for row in report.plan.rows if row.kind == "computed"] == [
        ("prot:obs/total", "write", 4), ("prot:obsm/X_pca", "write", 4),
    ]
    assert mdata.mod["prot"].obs["total"].tolist() == [0.0, 1.0, 2.0, 3.0]
    assert mdata.mod["prot"].obsm["X_pca"].tolist() == (np.arange(8, dtype=np.float32).reshape(4, 2) / 4).tolist()
    assert "total" not in mdata.obs and "X_pca" not in mdata.obsm and "total" not in mdata.mod["rna"].obs
    # The viewer presents them as the dataset's `prot:total` and `prot:X_pca`: a global element of that name is another, never written over.
    other = _two_modalities()
    other.obs["prot:total"] = 1.0
    assert _computed_rows(applied.apply(other))["prot:obs/total"] == (
        "not-applied", "The object already has obs['prot:total'] that Cellucid did not write; it is never replaced.")
    # A cell of the scope the modality did not measure is a defect of the session, refused before anything is written.
    with refused("apply-computed-unmeasured"):
        session("unmeasured.cellucid-session", [0, 1, 2, 4]).apply(_two_modalities())


#: The three ways an AnnData of six cells keeps two proteins beside its genes, as the web app finds them.
PROTEINS = np.arange(2 * N, dtype=np.int64).reshape(N, 2)
PROTEIN_TABLES: dict[str, Any] = {
    "obsm-frame": lambda adata: adata.obsm.update({"protein_expression": pd.DataFrame(PROTEINS, index=adata.obs_names, columns=["CD3", "CD19"])}),
    "obsm-array": lambda adata: (adata.obsm.update({"protein_expression": PROTEINS}), adata.uns.update({"protein_names": np.array(["CD3", "CD19"], dtype=object)})),
    "uns": lambda adata: adata.uns.update({"antibody_features": pd.DataFrame(index=pd.Index(["CD3", "CD19"])), "antibody_raw.X": sp.csr_matrix(PROTEINS.astype(np.float32))}),
}


@pytest.mark.parametrize("kept", PROTEIN_TABLES)
def test_a_session_of_an_anndata_with_a_table_of_proteins_is_written_where_the_web_app_reads_it_back(tmp_path: Path, kept: str) -> None:
    """The viewer shows its genes as the modality ``rna`` and the table as ``prot``: a value a cell and a record go under
    a name with the modality's after it, a value a gene to the object's genes, a value a protein beside the table; what the
    session says of a column by the viewer's name (a new name, a protein's copy) is said of the one written."""
    def loadings(modality: str) -> dict[str, Any]:
        return {"slot": "varm", "key": "PCs", "modality": modality, "structure": "varm.loadings", "role": "intermediate",
                "literals": {"form": "array", "shape": [2, 2]}, "parts": {"values": files.typed("Float32Array", np.arange(4) / 2)}}

    def pca(modality: str) -> list[dict[str, Any]]:
        latent = {**EMBEDDING, "key": "X_pca", "modality": modality, "structure": "obsm.latent", "about": {"shape": [N, 2]}}
        record = {**RECORD, "key": "pca", "modality": modality, "literals": {"form": "value", "value": {"params": {"n_comps": 2}}}}
        chosen = {"slot": "var", "key": "highly_variable", "modality": modality, "structure": "var.selection", "literals": {"form": "column", "kind": "booleans"}}
        return [latent, loadings(modality), record, chosen]

    def total(key: str) -> dict[str, Any]:
        return {"slot": "obs", "key": key, "modality": "rna", "structure": "obs.numbers", "literals": {"form": "column", "kind": "numbers"}}

    counted = [total("total_counts"), total("n_genes")]
    copies = [files.user_copy("protein", "CD19 kept", "var", "prot:CD19", source_index=7)]
    mapping = files.mapping(
        embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}], "defaults": {"1d": None, "2d": {"key": "X_draw", "columns": [0, 1]}, "3d": None}},
        modality="rna",
    )
    results = [(RESULT, pca("rna")), (OTHER, pca("prot")), ("e" * 64, counted)]
    session = _session(tmp_path, [(_result(id_, elements, method="pca"), elements, None, True) for id_, elements in results],
                       mapping=mapping, opening={"colors": {"views": [[]]}}, view={
                           "field-overlays": files.overlays(user_fields=copies, renamed_fields=[{"source": "obs", "key": "rna:total_counts", "name": "UMIs"}]),
                           "colors": {"views": [[{"field": {"source": "var", "key": "prot:CD3"}}]]},
                       })
    adata = _small()
    PROTEIN_TABLES[kept](adata)
    report = session.apply(adata, dry_run=False)
    assert [(row.name, row.status) for row in report.plan.rows if row.kind == "computed"] == [
        ("obsm/X_pca_rna", "write"), ("varm/PCs", "write"), ("uns/pca_rna", "write"), ("var/highly_variable", "write"),
        ("obsm/X_pca_prot", "write"), ("prot:varm/PCs", "write"), ("uns/pca_prot", "write"), ("prot:var/highly_variable", "write"),
        ("obs/total_counts_rna", "write"), ("obs/n_genes_rna", "write"),
    ]
    assert adata.obs["CD19 kept"].tolist() == PROTEINS[:, 1].tolist()
    assert "total_counts_rna" not in adata.obs and adata.obs["UMIs"].tolist() == adata.obs["n_genes_rna"].tolist()
    assert adata.varm["PCs"].tolist() == [[0.0, 0.5], [1.0, 1.5]] and adata.var["highly_variable"].tolist() == [True, False]
    assert adata.uns["prot_varm"]["PCs"].tolist() == [[0.0, 0.5], [1.0, 1.5]]
    of_proteins = adata.uns["prot_var"]
    assert of_proteins.index.tolist() == ["CD3", "CD19"] and of_proteins["highly_variable"].tolist() == [True, False]
    # The file read back holds all of it, and the session applied to that changes nothing.
    adata.write_h5ad(tmp_path / "proteins.h5ad")
    read = ad.read_h5ad(tmp_path / "proteins.h5ad")
    assert read.uns["prot_var"]["highly_variable"].tolist() == [True, False] and read.obsm["X_pca_prot"].shape == (N, 2)
    assert not session.apply(read, dry_run=False).applied
    # An object whose table is gone has no `prot`, and one that lacks the protein colored by is refused by its name.
    other = _small()
    other.obsm["protein_expression"] = pd.DataFrame(PROTEINS, index=other.obs_names, columns=["CD4", "CD19"])
    with refused("apply-field-missing"):
        session.apply(other)


@pytest.mark.parametrize("kept", PROTEIN_TABLES)
def test_a_matrix_made_of_an_anndatas_proteins_or_of_its_genes_is_made_from_the_object(tmp_path: Path, kept: str) -> None:
    """The proteins normalized by dsb go beside the table, the genes without their ambient RNA into the object's own
    ``layers``; what each is made by is found under the names the object gives it."""
    def numbers(slot: str, key: str, modality: str, values: list[float]) -> dict[str, Any]:
        return {"slot": slot, "key": key, "modality": modality, "structure": f"{slot}.numbers", "literals": {"form": "column", "kind": "numbers"},
                "parts": {"values": files.typed("Float32Array", values)}}

    def made(key: str, modality: str, structure: str, parts: dict[str, str]) -> dict[str, Any]:
        return {"slot": "layers", "key": key, "modality": modality, "structure": structure, "parts": {},
                "literals": {"form": "matrix", "matrix": {"of": {"slot": "X", "key": None}, **parts}}}

    noise, mean, sd, slope = [0.5, -0.5, 1.0, 0.0, 2.0, float("nan")], [2.5, 2.25], [0.5, 0.25], [1.5, 0.0]
    dsb = [
        numbers("obs", "dsb_noise", "prot", noise), numbers("var", "dsb_mean", "prot", mean), numbers("var", "dsb_sd", "prot", sd),
        numbers("var", "dsb_slope", "prot", slope),
        made("dsb", "prot", "layers.normalized", {"noise": "dsb_noise", "mean": "dsb_mean", "sd": "dsb_sd", "slope": "dsb_slope"}),
    ]
    ambient = [
        numbers("obs", "share", "rna", [0.5] * N), {**LABELS, "modality": "rna"},
        {"slot": "varm", "key": "ratio", "modality": "rna", "structure": "varm.table", "literals": {"form": "frame", "shape": [2, 2], "columns": ["0", "1"]},
         "parts": {"values": files.typed("Float32Array", [1.0, 1.0, 3.0, 3.0])}},
        made("corrected", "rna", "layers.corrected", {"share": "share", "groups": "clusters", "ratio": "ratio"}),
    ]
    mapping = files.mapping(
        embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}], "defaults": {"1d": None, "2d": {"key": "X_draw", "columns": [0, 1]}, "3d": None}},
        modality="rna",
    )
    session = _session(tmp_path, [(_result(RESULT, dsb, method="dsb"), dsb, None, True), (_result(OTHER, ambient, method="decontx"), ambient, None, True)], mapping=mapping)
    adata = _small()
    adata.X[:] = 4
    PROTEIN_TABLES[kept](adata)
    report = session.apply(adata, dry_run=False)
    assert [(row.name, row.status) for row in report.plan.rows if row.kind == "computed" and "layers" in row.name] == [("prot:layers/dsb", "write"), ("layers/corrected", "write")]
    value = (np.log(PROTEINS + 10.0) - np.array(mean)) / np.array(sd) - np.array(slope) * np.array(noise)[:, None]
    np.testing.assert_array_equal(adata.uns["prot_layers"]["dsb"], value.astype(np.float32))
    assert adata.layers["corrected"].tolist() == [[2.0, 1.0]] * N
    assert adata.obs["dsb_noise_prot"].tolist()[:5] == noise[:5] and adata.uns["prot_var"].index.tolist() == ["CD3", "CD19"]
    adata.write_h5ad(tmp_path / "proteins.h5ad")
    assert not session.apply(ad.read_h5ad(tmp_path / "proteins.h5ad"), dry_run=False).applied
    # A table that no longer holds the counts: the layer is not made, and the row says of what.
    other = _small()
    other.obsm["protein_expression"] = pd.DataFrame(PROTEINS / 3, index=other.obs_names, columns=["CD3", "CD19"])
    assert _computed_rows(session.apply(other))["prot:layers/dsb"] == ("not-applied", base_not_counts_note("the table of prot"))


def test_the_raw_matrixs_genes_are_written_to_raw_and_have_no_place_without_it(tmp_path: Path) -> None:
    # A gene-axis result of a computation that read raw.X: on raw's genes, its row on the cells it was computed on.
    session = _session(tmp_path, [(_result(RESULT, [RAW_MEANS, RAW_LOADINGS], method="pca", n=3, scope="0" * 16), [RAW_MEANS, RAW_LOADINGS], [0, 2, 4], True)])
    adata = _small(raw=True)
    report = session.apply(adata, dry_run=False)
    assert [(row.name, row.status, row.cells) for row in report.plan.rows if row.kind == "computed"] == [
        ("raw.var/means", "write", 3), ("raw.varm/PCs", "write", 3),
    ]
    # A table of raw's genes: a data frame indexed by raw's gene names.
    trends = _session(tmp_path, [(_result(OTHER, [RAW_TRENDS], method="gene-trends"), [RAW_TRENDS], None, True)], name="trends.cellucid-session")
    trends.apply(adata, dry_run=False)
    table = adata.raw.varm["gene_trends_all"]
    assert isinstance(table, pd.DataFrame) and table.index.equals(adata.raw.var_names) and table.columns.tolist() == ["0.0", "1.0"]
    assert table.to_numpy().tolist() == (np.arange(6, dtype=np.float32).reshape(3, 2) / 4).tolist()
    assert "gene_trends_all" not in adata.varm
    assert adata.raw.var["means"].tolist() == [0.5, 1.5, 2.5] and adata.raw.var["means"].dtype == np.float32
    assert adata.raw.varm["PCs"].tolist() == (np.arange(6, dtype=np.float32).reshape(3, 2) / 2).tolist()
    assert "means" not in adata.var and "PCs" not in adata.varm
    assert [entry["keys"] for entry in computed_applied(adata)] == [["raw.var/means", "raw.varm/PCs"], ["raw.varm/gene_trends_all"]]
    assert not session.apply(adata, dry_run=False).applied
    # anndata keeps the raw matrix's new column and array through .h5ad and Zarr.
    adata.write_h5ad(tmp_path / "raw.h5ad")
    adata.write_zarr(tmp_path / "raw.zarr")
    for read in (ad.read_h5ad(tmp_path / "raw.h5ad"), ad.read_zarr(tmp_path / "raw.zarr")):
        assert read.raw.var["means"].tolist() == [0.5, 1.5, 2.5] and read.raw.varm["PCs"].shape == (3, 2)
        assert read.raw.varm["gene_trends_all"].columns.tolist() == ["0.0", "1.0"]
        assert not session.apply(read, dry_run=False).applied
    # An object with no raw matrix has no place for them.
    rows = _computed_rows(session.apply(_small()))
    assert rows == {
        "raw.var/means": ("not-applied", absent_raw_note("raw.var", "means", None)),
        "raw.varm/PCs": ("not-applied", absent_raw_note("raw.varm", "PCs", None)),
    }
    assert absent_raw_note("raw.var", "means", None) == "raw.var['means'] is on the genes of the raw matrix, which this object does not have."


def test_a_records_arrays_keep_the_type_the_session_carries(tmp_path: Path) -> None:
    # A record's whole numbers (QC flags' cells a threshold was taken over) stay whole numbers of the
    # session's type: an int64 array stays int64, a float64 one float64, in the object and through .h5ad.
    value = {"thresholds": {"cells": {"$part": "cells", "shape": [2]}, "upper": {"$part": "upper", "shape": [2]}}}
    record = {"slot": "uns", "key": "outlier_thresholds", "structure": "uns.record", "literals": {"form": "value", "value": value}}
    session = _session(tmp_path, [(_result(RESULT, [record], method="qc-flags"), [record], None, True)])
    carried = session.computed[RESULT, ""].elements
    assert carried is not None
    adata = _small()
    parts = carried[("uns", "outlier_thresholds", None)].parts
    session.apply(adata, dry_run=False)
    written = adata.uns["outlier_thresholds"]["thresholds"]
    assert (written["cells"].dtype, written["upper"].dtype) == (parts["cells"].dtype, parts["upper"].dtype) == (np.dtype("<i8"), np.dtype("<f8"))
    assert written["cells"].tolist() == [400, 3] and written["upper"].tolist() == [6.5, 0.25]
    adata.write_h5ad(tmp_path / "record.h5ad")
    read = ad.read_h5ad(tmp_path / "record.h5ad").uns["outlier_thresholds"]["thresholds"]
    assert (read["cells"].dtype, read["upper"].dtype) == (np.dtype("int64"), np.dtype("float64"))


def test_a_key_the_object_holds_of_its_own_is_never_replaced_and_an_earlier_applys_only_with_overwrite(tmp_path: Path) -> None:
    session = _session(tmp_path, [(_result(RESULT, [LABELS, EMBEDDING, RECORD]), [LABELS, EMBEDDING, RECORD], None, True)])
    own = _small()
    own.obs["clusters"] = pd.Categorical(["mine"] * N)
    own.uns["neighbors"] = {"mine": True}
    for overwrite in (False, True):
        rows = _computed_rows(session.apply(own, overwrite=overwrite))
        assert rows["obs/clusters"] == ("not-applied", "The object already has obs['clusters'] that Cellucid did not write; it is never replaced.")
        assert rows["uns/neighbors"] == ("not-applied", "The object already has uns['neighbors'] that Cellucid did not write; it is never replaced.")
        assert rows["obsm/X_made"] == ("write", None)
    report = session.apply(own, dry_run=False)
    assert own.obs["clusters"].tolist() == ["mine"] * N and own.uns["neighbors"] == {"mine": True}
    # The record names what the object holds of the result, and nothing it does not.
    assert [(entry["id"], entry["keys"]) for entry in computed_applied(own)] == [(RESULT, ["obsm/X_made"])]
    assert report.provenance is not None
    assert {(entry.kind, entry.name) for entry in report.provenance.skipped} >= {("computed", "obs/clusters"), ("computed", "uns/neighbors")}

    # Another session computed other values under the same keys: kept without overwrite, replaced with it.
    adata = _small()
    session.apply(adata, dry_run=False)
    later = _session(tmp_path, [(_result(OTHER, [EMBEDDING], method="umap"), [EMBEDDING], None, True)], name="later.cellucid-session")
    kept = later.apply(adata)
    assert _computed_rows(kept)["obsm/X_made"] == (
        "not-applied", "An earlier apply wrote obsm['X_made'] from another computation; overwrite replaces it.")
    assert not kept.writes_anything
    replaced = later.apply(adata, overwrite=True, dry_run=False)
    assert _computed_rows(replaced.plan)["obsm/X_made"] == ("replace", "Written by an earlier apply from another computation; replaced.")
    assert [(entry["id"], entry["keys"]) for entry in computed_applied(adata)] == [
        (RESULT, ["obs/clusters", "uns/neighbors"]), (OTHER, ["obsm/X_made"]),
    ]


def test_the_same_result_by_another_version_of_a_method_is_other_values(tmp_path: Path) -> None:
    # A method mended between two saves: the id says what was asked and stays, the code says what answered.
    before, after = f"umap:{'0' * 16}", f"umap:{'1' * 16}"
    values = np.arange(2 * N, dtype=np.float32).reshape(N, 2) / 4

    def saved(code: str, name: str) -> CellucidSession:
        return _session(tmp_path, [(_result(RESULT, [EMBEDDING], method="umap", code=code), [EMBEDDING], None, True)], name=name)

    old, new = saved(before, "old.cellucid-session"), saved(after, "new.cellucid-session")
    adata = _small()
    old.apply(adata, dry_run=False)
    assert [(entry["id"], entry["code"]) for entry in computed_applied(adata)] == [(RESULT, before)]
    assert _computed_rows(old.apply(adata)) == {"obsm/X_made": ("unchanged", None)}
    adata.obsm["X_made"] = np.zeros((N, 2), dtype=np.float32)
    # The values the object holds are not the ones the new session names: said, and replaced only when asked.
    assert _computed_rows(new.apply(adata))["obsm/X_made"] == (
        "not-applied", "An earlier apply wrote obsm['X_made'] from another computation; overwrite replaces it.")
    replaced = new.apply(adata, overwrite=True, dry_run=False)
    assert _computed_rows(replaced.plan)["obsm/X_made"] == ("replace", "Written by an earlier apply from another computation; replaced.")
    assert adata.obsm["X_made"].tolist() == values.tolist()
    assert [(entry["id"], entry["code"], entry["keys"]) for entry in computed_applied(adata)] == [(RESULT, after, ["obsm/X_made"])]


def test_a_session_carries_one_result_by_each_code_its_steps_name(tmp_path: Path) -> None:
    before, after = f"umap:{'0' * 16}", f"umap:{'1' * 16}"
    elsewhere = f"umap:{'2' * 16}"

    def value(code: str) -> dict[str, Any]:
        return {"results": [_result(RESULT, [EMBEDDING], method="umap", code=code)], "inputs": {}}

    def held(code: str, at: float) -> dict[str, Any]:
        return {"id": RESULT, "code": code, "cells": None, "elements": [
            {"slot": "obsm", "key": "X_made", "literals": {"form": "array", "shape": [N, 2]}, "parts": {"values": files.typed("Float32Array", [at] * (2 * N))}},
        ]}

    session = read_session(files.session_file(
        tmp_path / "mended.cellucid-session",
        fingerprint_record=_fingerprint(),
        histories=[{"id": "one", "name": "Mended", "root": files.state(),
                    "steps": [{"type": "compute.umap", "set": {"computed": value(code)}} for code in (before, after, elsewhere)]}],
        computed=[held(after, 2.0), held(before, 1.0)], intermediates="include",
    ))
    assert list(session.computed) == [(RESULT, before), (RESULT, after)]
    # Each step is written with the values it names; one whose values the file holds only by another code, with those,
    # recorded as what they are.
    for step, at, code in [("s1", 1.0, before), ("s2", 2.0, after), ("s3", 1.0, before)]:
        adata = _small()
        session.apply(adata, step=step, dry_run=False)
        assert np.unique(adata.obsm["X_made"]).tolist() == [at], step
        assert [entry["code"] for entry in computed_applied(adata)] == [code], step


def test_a_recipe_only_result_is_reported_with_how_to_get_its_values(tmp_path: Path) -> None:
    session = _session(tmp_path, [
        (_result(RESULT, [LABELS]), [LABELS], None, True),
        (_result(OTHER, [GRAPH, RECORD], method="neighbors"), [GRAPH, RECORD], None, False),
    ])
    assert session.computed[OTHER, ""].elements is None
    adata = _small()
    report = session.apply(adata, dry_run=False)
    rows = _computed_rows(report.plan)
    assert rows["obs/clusters"] == ("write", None)
    assert rows["obsp/connectivities"] == ("not-applied", RECIPE_ONLY_NOTES["intermediate"])
    assert rows["uns/neighbors"] == ("not-applied", RECIPE_ONLY_NOTES["intermediate"])
    assert "connectivities" not in adata.obsp and "neighbors" not in adata.uns
    assert [entry["id"] for entry in computed_applied(adata)] == [RESULT]


def test_clusters_refined_twice_are_written_though_the_refinement_they_replaced_is_shown_no_more(tmp_path: Path) -> None:
    refined = {**LABELS, "key": "clusters_R"}
    replaced = "c" * 64

    def reads(result: dict[str, Any], key: str, result_id: str) -> dict[str, Any]:
        result["recipe"]["inputs"] = [{"role": "restrict", "slot": "obs", "key": key, "modality": None, "from": {"result": result_id}, "columns": None}]
        return result

    first = reads(_result(replaced, [refined]), "clusters", RESULT)
    second = reads(_result(OTHER, [refined]), "clusters_R", replaced)
    for carried, wrote in ((True, ("write", None)), (False, ("not-applied", RECIPE_ONLY_NOTES["final"]))):
        session = _session(tmp_path, [(_result(RESULT, [LABELS]), [LABELS], None, True), (second, [refined], None, carried)],
                           inputs={replaced: first["recipe"]}, name=f"refined-{carried}.cellucid-session")
        adata = _small()
        assert _computed_rows(session.apply(adata, dry_run=False).plan) == {"obs/clusters": ("write", None), "obs/clusters_R": wrote}
        assert ("clusters_R" in adata.obs) is carried
    # Applied over the refinement it replaced, it takes the name there too.
    adata = _small()
    _session(tmp_path, [(first, [refined], None, True)], name="once.cellucid-session").apply(adata, dry_run=False)
    session = _session(tmp_path, [(second, [refined], None, True)], inputs={replaced: first["recipe"]})
    assert _computed_rows(session.apply(adata, dry_run=False, overwrite=True).plan) == {"obs/clusters_R": ("replace", REPLACED_ELEMENT_NOTE)}
    assert [entry["id"] for entry in computed_applied(adata)] == [OTHER]


def test_an_array_a_notebook_pushed_is_written_by_its_structure_and_one_not_in_the_file_says_why(tmp_path: Path) -> None:
    # No method is looked up: an embedding and a graph a notebook pushed into the viewer are written as any
    # result of their structures, on the cells they were pushed for.
    pushed_graph = {**GRAPH, "key": "given_graph", "role": "final"}
    session = _session(tmp_path, [
        (_result(RESULT, [EMBEDDING], method="pushed"), [EMBEDDING], None, True),
        (_result(OTHER, [{**pushed_graph, "key": "sub"}], method="pushed", n=3, scope="0" * 16), [{**pushed_graph, "key": "sub"}], [1, 2, 4], True),
        (_result("c" * 64, [pushed_graph], method="pushed"), [pushed_graph], None, False),
    ])
    adata = _small()
    report = session.apply(adata, dry_run=False)
    rows = _computed_rows(report.plan)
    assert rows["obsm/X_made"] == ("write", None) and rows["obsp/sub"] == ("write", None)
    assert adata.obsm["X_made"].tolist() == (np.arange(2 * N, dtype=np.float32).reshape(N, 2) / 4).tolist()
    assert sorted(zip(*adata.obsp["sub"].nonzero(), strict=True)) == [(1, 2), (1, 4), (2, 1), (2, 4), (4, 1), (4, 2)]
    # Nothing computes a pushed array again: the row says to push it again.
    assert rows["obsp/given_graph"] == ("not-applied", RECIPE_ONLY_NOTES["pushed"])
    assert "given_graph" not in adata.obsp
    assert [(entry["method"], entry["keys"]) for entry in computed_applied(adata)] == [("pushed", ["obsm/X_made"]), ("pushed", ["obsp/sub"])]


def test_a_key_the_sessions_own_results_present_is_not_asked_of_the_dataset(tmp_path: Path) -> None:
    # The session's data mapping enables the embedding it computed, maps the graph it computed and names its
    # gene selection as the highly variable genes; its view is colored by its clusters.
    selection = {"slot": "var", "key": "selected", "structure": "var.selection", "literals": {"form": "column", "kind": "booleans"}}
    mapping = files.mapping(
        embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}, {"key": "X_made", "columns": [0, 1]}],
                    "defaults": {"1d": None, "2d": {"key": "X_made", "columns": [0, 1]}, "3d": None}},
        knn="connectivities", highlyVariable="selected",
    )
    results = [(_result(RESULT, [LABELS, EMBEDDING, GRAPH, selection]), [LABELS, EMBEDDING, GRAPH, selection], None, True)]
    session = _session(tmp_path, results, mapping=mapping, opening={"active_field": {"views": [None]}},
                       view={"active-field": {"views": [{"source": "obs", "key": "clusters"}]}})
    adata = _small()
    plan = session.apply(adata)
    # The column its state is colored by is the session's own: not among the fields the dataset is asked for.
    assert list(plan.requires.obs) == []
    plan.apply()
    assert {"clusters"} <= set(adata.obs.columns) and "X_made" in adata.obsm and "connectivities" in adata.obsp
    assert adata.var["selected"].tolist() == [True, False]
    # The same mapping in a session that computed none of it is refused: the dataset does not have those keys.
    plain = read_session(files.session_file(
        tmp_path / "plain.cellucid-session", fingerprint_record=_fingerprint(mapping),
        histories=[{"id": "one", "name": "Plain", "root": files.state(), "steps": []}],
    ))
    with refused("apply-mapping-missing"):
        plain.apply(_small())
    # A column of an obsm element the session computed is its own too (X_diffmap[1], by the obsm column name rule),
    # as is a column of a table it computed; a column past the element's width is the dataset's to have.
    diffmap = {**DIFFMAP, "about": {"encoding": "array", "dtype": "float32", "shape": [N, 2]}}
    fates = {**_fates(N), "about": {"encoding": "dataframe", "dtype": "float32", "shape": [N, 2], "columns": ["Alpha", "Beta"]}}

    def colored_by(key: str) -> CellucidSession:
        return _session(tmp_path, [(_result(RESULT, [diffmap, fates], method="palantir"), [diffmap, fates], None, True)],
                        opening={"active_field": {"views": [None]}}, view={"active-field": {"views": [{"source": "obs", "key": key}]}},
                        name="colored.cellucid-session")

    for key in ("X_diffmap[1]", "palantir_fate_probabilities[Beta]"):
        assert list(colored_by(key).apply(_small()).requires.obs) == [], key
    with refused("apply-field-missing"):
        colored_by("X_diffmap[2]").apply(_small())


def test_a_computed_column_is_renamed_and_relabeled_as_the_objects_own(tmp_path: Path) -> None:
    # What names a column's numbered clusters, or orders them, says of which clusters it is (``of``), a highlight of one too.
    of = "0" * 64
    overlays = files.overlays(
        renamed_fields=[{"source": "obs", "key": "clusters", "name": "groups"}],
        renamed_categories=[{"source": "obs", "field": "clusters", "category": "1", "name": "one", "of": of}],
    )
    overlays["categoryOrders"] = [{"source": "obs", "field": "clusters", "categories": ["1", "0"], "of": of}]
    marked = files.highlights(files.page("page_1", "QC", files.group(
        "highlight_1", "clusters: 1", [1, 3, 5], kind="category", field={"source": "obs", "key": "clusters", "of": of}, category="1",
    )))
    session = _session(tmp_path, [(_result(RESULT, [LABELS]), [LABELS], None, True)], view={"field-overlays": overlays, "highlights": marked})
    adata = _small()
    report = session.apply(adata, dry_run=False)
    assert [(row.kind, row.name, row.status) for row in report.plan.rows if row.domain in ("computed", "field-overlays")] == [
        ("computed", "obs/clusters", "write"), ("column-renamed", "groups", "write"), ("categories-renamed", "one", "write"),
        ("categories-ordered", "clusters", "not-applied"),
    ]
    assert "clusters" not in adata.obs and adata.obs["groups"].tolist() == ["0", "one"] * 3
    assert adata.obs["cellucid_highlight__QC__clusters_1"].tolist() == [False, True] * 3


def test_a_file_that_lies_about_what_it_carries_is_refused(tmp_path: Path) -> None:
    session = _session(tmp_path, [(_result(RESULT, [LABELS, EMBEDDING]), [LABELS, EMBEDDING], [0, 2, 3], True)])
    manifest, chunks = files.unframe(session.path.read_bytes())

    def file_refused(change: Any, code: str) -> None:
        changed = json.loads(json.dumps(manifest))
        change(changed["computed"])
        target = tmp_path / "changed.cellucid-session"
        target.write_bytes(files.frame(changed, chunks))
        with refused(code, cellucid.SessionFileError):
            read_session(target)

    scope = next(iter(manifest["computed"]["scopes"]))
    file_refused(lambda computed: computed["results"][0]["elements"][0]["arrays"].update(extra="Float32Array:1:" + "0" * 64), "session-computed-array-missing")
    file_refused(lambda computed: computed["results"][0]["elements"][0].update(arrays=None), "history-computed-values")
    file_refused(lambda computed: computed.update(scopes={}), "history-computed-scope-held")

    def other_scope(computed: dict[str, Any]) -> None:
        computed["scopes"] = {"f" * 16: computed["scopes"][scope]}
        computed["results"][0]["scope"] = "f" * 16

    file_refused(other_scope, "session-computed-scope-cells")
    file_refused(lambda computed: computed.update(genes={"X": "0" * 16}), "history-computed-genes")
    # Values that do not fit the cells they were computed on are refused when they are applied, before anything is written.
    wrong = _session(tmp_path, [(_result(RESULT, [LABELS]), [LABELS], None, True)], name="wrong.cellucid-session")
    short = ad.AnnData(X=np.zeros((N, 2), dtype=np.float32), obs=pd.DataFrame(index=pd.Index([f"c{i}" for i in range(N)])))
    short.obsm["X_draw"] = DRAWN.copy()
    bad_manifest, bad_chunks = files.unframe(wrong.path.read_bytes())
    assert bad_manifest["computed"]["results"][0]["scope"] is None
    wrong.apply(short, dry_run=False)
    assert short.obs["clusters"].notna().all()


# =============================================================================
# Tables, cells and what follows a labeling
# =============================================================================

#: Palantir's fate probabilities: a table of the cells, its columns the terminal states.
FATES = {"slot": "obsm", "key": "palantir_fate_probabilities", "structure": "obsm.table",
         "literals": {"form": "frame", "shape": [N, 2], "columns": ["Alpha", "Beta"]}}
#: A gene trend: a table of the genes, its columns the pseudotime grid as Python writes a float.
TRENDS = {"slot": "varm", "key": "gene_trends_Alpha", "structure": "varm.table",
          "literals": {"form": "frame", "shape": [2, 3], "columns": ["0.0", "0.5", "1.0"]},
          "parts": {"values": files.typed("Float32Array", np.arange(6) / 2)}}
#: scanpy's root cell, by original position.
ROOT = {"slot": "uns", "key": "iroot", "structure": "uns.cell", "literals": {"form": "cell", "cell": 4}, "parts": {}}
#: Palantir's waypoints, by original position, in Palantir's order.
WAYPOINTS = {"slot": "uns", "key": "palantir_waypoints", "structure": "uns.cells", "literals": {"form": "cells"},
             "parts": {"values": files.typed("Uint32Array", [5, 0, 3])}}
DIFFMAP = {"slot": "obsm", "key": "X_diffmap", "structure": "obsm.components", "role": "intermediate",
           "literals": {"form": "array", "shape": [N, 2]}}
EIGENVALUES = {"slot": "uns", "key": "diffmap_evals", "structure": "uns.eigenvalues", "role": "intermediate",
               "literals": {"form": "value", "value": {"$part": "values", "shape": [2]}},
               "parts": {"values": files.typed("Float32Array", [1.0, 0.5])}}


def _fates(rows: int) -> dict[str, Any]:
    return {**FATES, "parts": {"values": files.typed("Float32Array", np.arange(2 * rows) / 8)}}


def _paga(groups: str, categories: list[str], *, modality: str | None = None) -> list[dict[str, Any]]:
    """PAGA's two elements by the categories of ``groups``: its graph of groups and each group's size."""
    about = {"encoding": "dict", "groups": groups, "categories": categories}
    k = len(categories)
    graph = {"slot": "uns", "key": "paga", "modality": modality, "structure": "uns.abstraction", "about": about,
             "literals": {"form": "value", "value": {"groups": groups, "pos": {"$part": "pos", "shape": [k, 2]},
                                                     "connectivities": {"$part": "connectivities", "shape": [k, k]}}},
             "parts": {"pos": files.typed("Float32Array", np.arange(2 * k)), "connectivities": files.typed("Float64Array", np.ones(k * k))}}
    sizes = {"slot": "uns", "key": f"{groups}_sizes", "modality": modality, "structure": "uns.sizes",
             "about": {"encoding": "array", "groups": groups, "categories": categories},
             "literals": {"form": "value", "value": {"$part": "values", "shape": [k]}},
             "parts": {"values": files.typed("Float64Array", [3.0] * k)}}
    return [graph, sizes]


@pytest.mark.core
def test_a_table_a_cell_and_cells_are_written_on_the_objects_rows(tmp_path: Path) -> None:
    some = [1, 2, 4]
    fates = _fates(len(some))
    session = _session(tmp_path, [
        (_result(RESULT, [fates, ROOT, WAYPOINTS], method="palantir", n=3, scope="0" * 16), [fates, ROOT, WAYPOINTS], some, True),
        (_result(OTHER, [TRENDS], method="gene-trends"), [TRENDS], None, True),
    ])
    adata = _small()
    report = session.apply(adata, dry_run=False)
    # A table's row counts the cells it was computed on; a cell and cells are on no axis.
    assert [(row.name, row.status, row.cells) for row in report.plan.rows if row.kind == "computed"] == [
        ("obsm/palantir_fate_probabilities", "write", 3), ("uns/iroot", "write", None), ("uns/palantir_waypoints", "write", None),
        ("varm/gene_trends_Alpha", "write", N),
    ]
    # The fates: a data frame on every cell, its columns named, NaN outside the cells it was computed on.
    table = adata.obsm["palantir_fate_probabilities"]
    assert isinstance(table, pd.DataFrame) and table.index.equals(adata.obs_names)
    assert table.columns.tolist() == ["Alpha", "Beta"] and table.dtypes.tolist() == [np.float32, np.float32]
    assert table.iloc[[1, 2, 4]].to_numpy().tolist() == (np.arange(6, dtype=np.float32).reshape(3, 2) / 8).tolist()
    assert table.iloc[[0, 3, 5]].isna().all(axis=None)
    # The trend: a data frame on every gene, its columns the grid.
    trends = adata.varm["gene_trends_Alpha"]
    assert isinstance(trends, pd.DataFrame) and trends.index.equals(adata.var_names)
    assert trends.columns.tolist() == ["0.0", "0.5", "1.0"] and trends.to_numpy().tolist() == (np.arange(6, dtype=np.float32).reshape(2, 3) / 2).tolist()
    # The root as its row (scanpy's iroot), the waypoints as the object's names of them, in Palantir's order.
    assert type(adata.uns["iroot"]) is np.int64 and adata.uns["iroot"] == 4
    waypoints = adata.uns["palantir_waypoints"]
    assert waypoints.dtype == object and waypoints.tolist() == ["c5", "c0", "c3"]
    # anndata keeps each through .h5ad and Zarr, and the apply of the read-back object writes nothing.
    adata.write_h5ad(tmp_path / "trajectory.h5ad")
    adata.write_zarr(tmp_path / "trajectory.zarr")
    for read in (ad.read_h5ad(tmp_path / "trajectory.h5ad"), ad.read_zarr(tmp_path / "trajectory.zarr")):
        assert read.obsm["palantir_fate_probabilities"].columns.tolist() == ["Alpha", "Beta"]
        assert read.varm["gene_trends_Alpha"].columns.tolist() == ["0.0", "0.5", "1.0"]
        assert int(read.uns["iroot"]) == 4 and list(read.uns["palantir_waypoints"]) == ["c5", "c0", "c3"]
        assert not session.apply(read, dry_run=False).applied


@pytest.mark.core
def test_a_modalitys_cell_and_cells_are_its_own_rows_and_names(tmp_path: Path) -> None:
    # A computation of `prot`, which measured cells 1, 2, 4 and 5 (its rows 0 to 3).
    root = {**ROOT, "modality": "prot"}
    waypoints = {**WAYPOINTS, "modality": "prot", "parts": {"values": files.typed("Uint32Array", [5, 1])}}
    mapping = files.mapping(
        embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}], "defaults": {"1d": None, "2d": {"key": "X_draw", "columns": [0, 1]}, "3d": None}},
        modality="rna",
    )
    measured = [1, 2, 4, 5]
    session = _session(tmp_path, [(_result(RESULT, [root, waypoints], method="palantir", n=4, scope="0" * 16), [root, waypoints], measured, True)],
                       mapping=mapping)
    mdata = _two_modalities()
    session.apply(mdata, dry_run=False)
    assert mdata.mod["prot"].uns["iroot"] == 2
    assert mdata.mod["prot"].uns["palantir_waypoints"].tolist() == ["c5", "c1"]
    assert "iroot" not in mdata.uns and "iroot" not in mdata.mod["rna"].uns
    # A cell the modality did not measure is a defect of the session, refused before anything is written.
    unmeasured = {**root, "literals": {"form": "cell", "cell": 0}}
    lies = _session(tmp_path, [(_result(RESULT, [unmeasured], method="palantir", n=4, scope="0" * 16), [unmeasured], measured, True)],
                    mapping=mapping, name="unmeasured.cellucid-session")
    with refused("apply-computed-unmeasured"):
        lies.apply(_two_modalities())


def _pairs(*, names: list[str] | None = None, codes: list[int] | None = None) -> dict[str, Any]:
    """A table of two rows, a column of numbers and one of two texts, named and coded as given."""
    score, ligand = names or ["score", "ligand"]
    return {
        "slot": "uns", "key": "pairs", "structure": "uns.table", "about": {"encoding": "dataframe", "labels": [], "groups": "batch", "categories": ["x", "y"]},
        "literals": {"form": "table", "columns": [{"name": score, "kind": "numbers"}, {"name": ligand, "kind": "text", "texts": ["CCL5", "MIF"]}]},
        "parts": {score: files.typed("Float32Array", [0.5, 1.0]), ligand: files.typed("Int8Array", codes or [0, 1])},
    }


@pytest.mark.core
@pytest.mark.parametrize(
    ("element", "code"),
    [
        ({**FATES, "literals": {**FATES["literals"], "columns": ["Alpha", "_index"]}}, "apply-computed-column-index"),
        ({**FATES, "literals": {**FATES["literals"], "columns": ["Beta", "beta"]}}, "apply-computed-column-name"),
        ({**FATES, "literals": {**FATES["literals"], "columns": ["Alpha"]}}, "apply-computed-column-count"),
        ({**FATES, "literals": {**FATES["literals"], "columns": ["Alpha", "a/b"]}}, "apply-computed-column-name"),
        ({**ROOT, "literals": {"form": "cell", "cell": N}}, "apply-cell-outside"),
        ({**ROOT, "literals": {"form": "cell", "cell": -1}}, "apply-computed-no-cell"),
        ({**WAYPOINTS, "parts": {"values": files.typed("Uint32Array", [0, N, N + 1])}}, "apply-cell-outside"),
        (_pairs(names=["ligand", "Ligand"]), "apply-computed-column-name"),
        (_pairs(names=["ligand", "_index"]), "apply-computed-column-index"),
        (_pairs(codes=[0, 2]), "apply-computed-table-text"),
        (_pairs(codes=[0, -1]), "apply-computed-table-text"),
        (_pairs(codes=[0, 1, 1]), "apply-computed-table-rows"),
    ],
)
def test_a_table_or_a_cell_the_object_cannot_hold_is_the_sessions_defect(tmp_path: Path, element: dict[str, Any], code: str) -> None:
    element = element if element["structure"] != "obsm.table" else {**element, "parts": {"values": files.typed("Float32Array", np.zeros(2 * N))}}
    session = _session(tmp_path, [(_result(RESULT, [element], method="palantir"), [element], None, True)])
    adata = _small()
    with refused(code):
        session.apply(adata)
    assert "cellucid" not in adata.uns and not adata.uns


@pytest.mark.core
def test_eigenvalues_are_written_only_with_their_eigenvectors(tmp_path: Path) -> None:
    session = _session(tmp_path, [(_result(RESULT, [DIFFMAP, EIGENVALUES], method="diffmap"), [DIFFMAP, EIGENVALUES], None, True)])
    adata = _small()
    session.apply(adata, dry_run=False)
    assert adata.uns["diffmap_evals"].tolist() == [1.0, 0.5] and adata.obsm["X_diffmap"].shape == (N, 2)
    # An object holding a diffusion map of its own gets neither: scanpy would pair its eigenvectors with these eigenvalues.
    own = _small()
    own.obsm["X_diffmap"] = np.zeros((N, 2))
    assert _computed_rows(session.apply(own)) == {
        "obsm/X_diffmap": ("not-applied", "The object already has obsm['X_diffmap'] that Cellucid did not write; it is never replaced."),
        "uns/diffmap_evals": ("not-applied", "Written with obsm['X_diffmap'], which is not applied."),
    }


def _paga_session(tmp_path: Path, groups: str, categories: list[str], *, name: str, view: dict[str, Any] | None = None,
                  clustering: bool = False, modality: str | None = None, mapping: dict[str, Any] | None = None) -> CellucidSession:
    """A session whose step lands PAGA by ``groups`` (``categories``), after the clustering that made it when ``clustering``."""
    results = []
    if clustering:
        labels = {**LABELS, "key": groups}
        results.append((_result(OTHER, [labels]), [labels], None, True))
    paga = _paga(groups, categories, modality=modality)
    result = _result(RESULT, paga, method="paga")
    result["recipe"]["inputs"] = [{"role": "groups", "slot": "obs", "key": groups, "modality": modality, "from": {"result": OTHER} if clustering else "dataset", "columns": None}]
    results.append((result, paga, None, True))
    return _session(tmp_path, results, view=view, name=name, mapping=mapping)


@pytest.mark.core
def test_a_graph_of_groups_is_written_only_where_its_grouping_holds_its_categories(tmp_path: Path) -> None:
    # By a clustering of the same apply: written with it, on its categories.
    with_clusters = _paga_session(tmp_path, "clusters", ["0", "1"], name="clustered.cellucid-session", clustering=True)
    adata = _small()
    with_clusters.apply(adata, dry_run=False)
    assert adata.uns["paga"]["groups"] == "clusters" and adata.uns["clusters_sizes"].tolist() == [3.0, 3.0]
    # A grouping the object holds of its own: the clustering is not applied, and neither is the graph by it.
    own = _small()
    own.obs["clusters"] = pd.Categorical(["a", "b", "c"] * 2)
    assert _computed_rows(with_clusters.apply(own)) == {
        "obs/clusters": ("not-applied", "The object already has obs['clusters'] that Cellucid did not write; it is never replaced."),
        "uns/paga": ("not-applied", "Computed by the groups of obs['clusters'], which is not applied."),
        "uns/clusters_sizes": ("not-applied", "Computed by the groups of obs['clusters'], which is not applied."),
    }

    def rows(categories: list[str], overlays: dict[str, Any] | None = None, adata: ad.AnnData | None = None,
             name: str = "paga.cellucid-session") -> dict[str, tuple[str, str | None]]:
        view = None if overlays is None else {"field-overlays": overlays}
        plan = _paga_session(tmp_path, "batch", categories, name=name, view=view).apply(_small() if adata is None else adata)
        return {key: value for key, value in _computed_rows(plan).items()}

    applied = {"uns/paga": ("write", None), "uns/batch_sizes": ("write", None)}
    # By a stored column holding its categories, in order: written. A category renamed counts as itself.
    assert rows(["x", "y"]) == applied
    assert rows(["x", "y"], files.overlays(renamed_categories=[{"source": "obs", "field": "batch", "category": "x", "name": "ex"}])) == applied

    def unapplied(note: str | None) -> dict[str, tuple[str, str | None]]:
        assert note is not None
        return {"uns/paga": ("not-applied", note), "uns/batch_sizes": ("not-applied", note)}

    def stale(recorded: list[str], now: list[str]) -> dict[str, tuple[str, str | None]]:
        """Not applied, each row saying why by the categories it recorded and those the column holds now (the
        one rule's words, which the history golden compares across the three languages)."""
        return unapplied(unaligned_note("paga", "batch", recorded, now))

    # Two categories merged by the apply: fewer than it was computed by.
    merged = files.overlays(renamed_categories=[{"source": "obs", "field": "batch", "category": "x", "name": "y"}])
    assert rows(["x", "y"], merged) == stale(["x", "y"], ["y"])
    # Other categories, or the same in another order.
    assert rows(["y", "x"]) == stale(["y", "x"], ["x", "y"])
    assert rows(["x", "y", "z"]) == stale(["x", "y", "z"], ["x", "y"])
    # The column renamed by the apply takes them along: written, scanpy's record naming it by its new name, the sizes
    # under the key of that name, and the record of computed results naming both so.
    away = files.overlays(renamed_fields=[{"source": "obs", "key": "batch", "name": "donor"}])
    assert rows(["x", "y"], away) == applied
    renamed = _small()
    _paga_session(tmp_path, "batch", ["x", "y"], name="renamed.cellucid-session", view={"field-overlays": away}).apply(renamed, dry_run=False)
    assert renamed.uns["paga"]["groups"] == "donor" and "batch_sizes" not in renamed.uns and renamed.uns["donor_sizes"].tolist() == [3.0, 3.0]
    [entry] = computed_applied(renamed)
    assert entry["keys"] == ["uns/paga", "uns/donor_sizes"]
    assert [(follower["key"], follower["groups"]) for follower in entry["follows"]] == [("uns/paga", "donor"), ("uns/donor_sizes", "donor")]
    # Not there at all.
    none = _small()
    none.obs = none.obs.drop(columns=["batch"])
    assert rows(["x", "y"], adata=none) == unapplied("Computed by the groups of obs['batch'], which this object does not have.")
    # Another column renamed to the key is the column under it.
    other = _small()
    other.obs = other.obs.rename(columns={"batch": "donor"})
    back = files.overlays(renamed_fields=[{"source": "obs", "key": "donor", "name": "batch"}])
    assert rows(["x", "y"], back, adata=other) == applied
    numbers = _small()
    numbers.obs["batch"] = np.arange(N, dtype=np.float32)
    # A column of numbers holds no categories: each element says so of itself.
    assert rows(["x", "y"], adata=numbers) == {
        "uns/paga": ("not-applied", "uns['paga'] is by the groups of obs['batch'], which this dataset does not hold as categories."),
        "uns/batch_sizes": ("not-applied", "uns['batch_sizes'] is by the groups of obs['batch'], which this dataset does not hold as categories."),
    }


#: The shared table (``computed_table.json``) as an element of a session, its arrays by column.
TABLE_ELEMENT = {**{key: value for key, value in TABLE["element"].items() if key != "modality"},
                 "parts": {name: files.typed(part["type"], [np.nan if value is None else value for value in part["values"]])
                           for name, part in TABLE["element"]["parts"].items()}}


def _table_held(adata: ad.AnnData) -> list[dict[str, Any]]:
    """The table an object holds, as the shared fixture says one: a list a column."""
    table = adata.uns["liana_res"]
    assert isinstance(table, pd.DataFrame) and [str(label) for label in table.index] == [str(row) for row in range(len(table))]
    return [{"name": name, "values": [None if isinstance(value, float) and np.isnan(value) else value for value in table[name].tolist()]} for name in table.columns]


def _of_cell_types() -> ad.AnnData:
    """The small object with the table's grouping."""
    adata = _small()
    adata.obs["cell_type"] = pd.Categorical.from_codes([0, 1, 2, 0, 1, 2], categories=TABLE["element"]["about"]["categories"])
    return adata


@pytest.mark.core
def test_a_table_names_its_categories_as_its_column_does_through_every_apply(tmp_path: Path) -> None:
    """``computed_table.json``: a table of rows of its own that names a labeling's categories, written as the shared
    fixture says, with the categories the apply renames under their new names, and named anew by a later apply."""
    names = itertools.count()

    # Each a session of a history of its own: the names an object holds of one are not taken back by another.
    def apply(adata: ad.AnnData, renames: Mapping[str, str], *, mounted: bool = True) -> dict[str, tuple[str, str | None]]:
        results = [(_result(RESULT, [TABLE_ELEMENT], method="liana"), [TABLE_ELEMENT], None, True)] if mounted else []
        view = {"field-overlays": files.overlays(renamed_categories=[
            {"source": "obs", "field": "cell_type", "category": category, "name": name} for category, name in renames.items()
        ])}
        number = next(names)
        session = _session(tmp_path, results, view=view, name=f"table-{number}.cellucid-session", history=f"table-{number}")
        return _computed_rows(session.apply(adata, dry_run=False).plan)

    adata = _of_cell_types()
    assert apply(adata, {}) == {"uns/liana_res": ("write", None)}
    assert _table_held(adata) == TABLE["written"]
    table = adata.uns["liana_res"]
    assert table["ligand_complex"].dtype == object and table["lr_means"].dtype == np.float32 and table["magnitude_rank"].dtype == np.float64
    [entry] = computed_applied(adata)
    follows = [{"key": "uns/liana_res", "groups": "cell_type", "categories": TABLE["element"]["about"]["categories"], "columns": ["source", "target"]}]
    assert entry["follows"] == follows

    # One category given the name another gives up: written so at once, and by a later apply over the table it holds,
    # whether or not its step mounts the result, and whatever a person made of a column's text.
    renamed = [*TABLE["renamed"], *TABLE["written"][2:]]
    fresh = _of_cell_types()
    assert apply(fresh, TABLE["renames"]) == {"uns/liana_res": ("write", None)}
    assert _table_held(fresh) == renamed
    for mounted in (True, False):
        later = adata.copy()
        later.uns["liana_res"]["source"] = later.uns["liana_res"]["source"].astype("category")
        assert apply(later, TABLE["renames"], mounted=mounted) == ({"uns/liana_res": ("unchanged", None)} if mounted else {})
        assert _table_held(later) == renamed
        assert isinstance(later.uns["liana_res"]["source"].dtype, pd.CategoricalDtype)
        assert computed_applied(later)[0]["follows"] == follows
        # Renamed once more, from the names it has now.
        apply(later, {"T": "T zelle"}, mounted=mounted)
        assert _table_held(later)[:2] == [{**column, "values": ["T zelle" if value == "T" else value for value in column["values"]]} for column in TABLE["renamed"]]
    assert _table_held(adata) == TABLE["written"], "a later apply on a copy leaves the object it was copied from"

    # Two categories made one are no longer the groups it was computed by.
    merged = adata.copy()
    assert apply(merged, {"T cell": "NK cell"})["uns/liana_res"][0] == "remove"
    assert "liana_res" not in merged.uns

    # anndata keeps it through .h5ad and Zarr, and applying the same state to what it reads back writes nothing.
    adata.write_h5ad(tmp_path / "table.h5ad")
    adata.write_zarr(tmp_path / "table.zarr")
    for read in (ad.read_h5ad(tmp_path / "table.h5ad"), ad.read_zarr(tmp_path / "table.zarr")):
        assert _table_held(read) == TABLE["written"]
        assert apply(read, {}) == {"uns/liana_res": ("unchanged", None)}
        apply(read, TABLE["renames"])
        assert _table_held(read) == renamed


@pytest.mark.core
def test_a_program_a_person_named_is_named_so_in_every_table_of_its_result(tmp_path: Path) -> None:
    """``computed_column_names.json``: gene programs named by one apply after another, in the usages of the cells and
    the scores of the genes, and what each leaves of the names the object has, an enrichment's of the programs too."""
    elements = [
        {**element, "parts": {name: files.typed(part["type"], part["values"]) for name, part in element["parts"].items()}} for element in COLUMN_NAMES["elements"]
    ]
    places = [(element["slot"], element["key"]) for element in elements]
    run = elements[0]["about"]["columns"]

    def typed_members(value: Any) -> Any:
        """A domain's value as the shared file holds it, its typed arrays as a session holds them."""
        if isinstance(value, dict):
            return files.typed(value["$typed"], value["values"]) if "$typed" in value else {key: typed_members(item) for key, item in value.items()}
        return [typed_members(item) for item in value] if isinstance(value, list) else value


    def session_of(apply: dict[str, Any], number: int) -> CellucidSession:
        view = {"analysis": analysis, "field-overlays": files.overlays(renamed_fields=[
            {"source": "obs", "key": f"X_cnmf[{column}]", "name": f"X_cnmf[{name}]", "of": "d" * 64} for column, name in apply["renamed"].items()
        ])}
        return _session(tmp_path, [(_result(COLUMN_NAMES["result"], elements, method="gene-programs"), elements, None, True)], view=view, name=f"names-{number}.cellucid-session",
                        history=apply["history"], opening={"analysis": {"windows": [], "docked": None}})

    enrichment, analysis = COLUMN_NAMES["enrichment"], typed_members(COLUMN_NAMES["analysis"])

    def values_held(adata: ad.AnnData) -> list[list[float]]:
        return [getattr(adata, slot)[key].to_numpy().ravel().tolist() for slot, key in places]

    adata = _small()
    for number, apply in enumerate(COLUMN_NAMES["applies"]):
        name = apply["name"]
        if apply["fresh"] or apply.get("held", ()) is None:
            adata = _small()
        if "held" in apply:
            for slot, key in places:
                index = adata.obs_names if slot == "obsm" else adata.var_names
                held = pd.DataFrame({"mine": np.zeros(len(index), dtype=np.float32)}, index=index) if apply["held"] is None else getattr(adata, slot)[key].iloc[:, :len(apply["held"])]
                getattr(adata, slot)[key] = held if apply["held"] is None else held.set_axis(apply["held"], axis=1)
        plan = session_of(apply, number).apply(adata)
        assert isinstance(plan, ApplyPlan)
        rows = [{"name": row.name, "from": row.from_[0], "status": row.status, "note": row.note} for row in plan.rows if row.kind == "column-renamed"]
        assert rows == apply["rows"], name
        # What the step uses of the object names no column a computation made.
        assert not [key for key in plan.requires.obs if key.startswith("X_cnmf")]
        assert [row.status for row in plan.rows if row.kind == "analysis-result"] == [apply["enriched"]["status"]], name
        plan.apply()
        enriched = adata.uns[enrichment["key"]]
        assert {key: enriched["params"][key] for key in enrichment["params"]} == enrichment["params"]
        assert enriched["table"]["group"].tolist() == apply["enriched"]["groups"], name
        assert sorted({*enriched["table"]["set"]}) == sorted(enrichment["sets"])
        if apply["columns"] is None:
            continue
        for slot, key in places:
            assert list(getattr(adata, slot)[key].columns) == apply["columns"], f"{name}: {slot}['{key}']"
        if len(apply["columns"]) == len(run):
            assert values_held(adata) == [element["parts"]["values"]["values"] for element in COLUMN_NAMES["elements"]], name
        # The object keeps the names through a file, and the same step finds nothing to do there.
        if apply["rows"] and all(row["status"] == "write" for row in apply["rows"]) and "/" not in apply["renamed"].get(run[1], ""):
            adata.write_h5ad(tmp_path / f"names-{number}.h5ad")
            read = ad.read_h5ad(tmp_path / f"names-{number}.h5ad")
            assert not session_of(apply, number).apply(read, dry_run=False).applied, name
            for slot, key in places:
                assert list(getattr(read, slot)[key].columns) == apply["columns"], name


def _own_paga_session(
    tmp_path: Path, name: str, *, categories: list[str], codes: list[int], key: str = "mine", cells: list[int] | None = None, others: tuple[dict[str, Any], ...] = (),
) -> CellucidSession:
    """A session whose step lands PAGA by a field of the person's own, run when it was called "mine", its categories
    "a", "b" and "c", with the codes 0, 1, 2, 0, 1, 2 (255: none); the step shows it as ``key``, ``categories`` and ``codes``."""
    ran = np.array([0, 1, 2, 0, 1, 2], dtype="<i4")[slice(None) if cells is None else cells]
    paga = _paga("mine", ["a", "b", "c"])
    result = _result(RESULT, paga, method="paga", n=ran.size, scope=None if cells is None else cell_set_digest(N, np.array(cells)))
    result["recipe"]["inputs"] = [{"role": "groups", "slot": "obs", "key": "mine", "modality": None, "from": {"own": "e" * 64}, "columns": None}]
    result["own"] = {"groups": {"field": "user_cat_1", "values": hashlib.sha256(ran.tobytes()).hexdigest(), "categories": ["a", "b", "c"]}}
    fields = [files.user_category("user_cat_1", key, categories, codes), *others]
    return _session(tmp_path, [(result, paga, cells, True)], view={"field-overlays": files.overlays(user_fields=fields)}, name=name)


@pytest.mark.core
def test_a_graph_by_a_field_of_the_persons_own_follows_that_field(tmp_path: Path) -> None:
    ran = [0, 1, 2, 0, 1, 2]

    def rows(name: str, adata: ad.AnnData | None = None, *, overwrite: bool = False, **state: Any) -> dict[str, tuple[str, str | None]]:
        session = _own_paga_session(tmp_path, f"{name}.cellucid-session", **state)
        return _computed_rows(session.apply(_small() if adata is None else adata, overwrite=overwrite))

    written = {"uns/paga": ("write", None), "uns/mine_sizes": ("write", None)}

    def unapplied(note: str) -> dict[str, tuple[str, str | None]]:
        return {"uns/paga": ("not-applied", note), "uns/mine_sizes": ("not-applied", note)}

    assert rows("as-it-ran", categories=["a", "b", "c"], codes=ran) == written
    # The field and a category renamed since: written under the names of now, in scanpy's record and in Cellucid's.
    named = _own_paga_session(tmp_path, "named.cellucid-session", key="types", categories=["a", "B", "c"], codes=ran)
    adata = _small()
    assert _computed_rows(named.apply(adata, dry_run=False).plan) == written
    assert list(adata.obs["types"].cat.categories) == ["a", "B", "c"]
    assert adata.uns["paga"]["groups"] == "types" and "mine_sizes" not in adata.uns and adata.uns["types_sizes"].tolist() == [3.0] * 3
    [entry] = computed_applied(adata)
    assert entry["follows"] == [{"key": key, "groups": "types", "categories": ["a", "B", "c"]} for key in ("uns/paga", "uns/types_sizes")]
    # Applied again it leaves the object as it is, the sizes held under the field's name of now.
    again = named.apply(adata, dry_run=False)
    assert not again.applied and _computed_rows(again.plan) == {name: ("unchanged", None) for name in written}
    assert computed_applied(adata) == [entry] and "mine_sizes" not in adata.uns and list(adata.uns["types_sizes"]) == [3.0] * 3
    # A category merged into another, and the same names over other cells.
    merged = unaligned_note("paga", "mine", ["a", "b", "c"], ["a", "b"])
    assert merged is not None
    assert rows("merged", categories=["a", "b"], codes=[0, 1, 1, 0, 1, 1]) == unapplied(merged)
    changed = grouping_changed_note("obs['mine']")
    assert rows("changed", categories=["a", "b", "c"], codes=[1, 0, 2, 0, 1, 2]) == unapplied(changed)
    # Computed on some of the cells, it is by those: a cell outside them may have any group.
    some = [1, 2, 3]
    assert rows("some", categories=["a", "b", "c"], codes=[2, 1, 2, 0, 0, 255], cells=some) == written
    assert rows("some-changed", categories=["a", "b", "c"], codes=[0, 2, 2, 0, 1, 2], cells=some) == unapplied(changed)
    # The object's own column of the field's name: the field is not applied, nor the graph by it.
    own = _small()
    own.obs["mine"] = pd.Categorical(["a", "b", "c"] * 2)
    assert rows("taken", own, categories=["a", "b", "c"], codes=ran) == unapplied("Computed by the groups of obs['mine'], which is not applied.")
    # Another field called now what this one was called at the run: nothing says which of the two a record would mean.
    other = files.user_category("user_cat_2", "mine", ["x"], [0] * N)
    assert rows("two", key="types", categories=["a", "b", "c"], codes=ran, others=(other,)) == unapplied(grouping_name_note("obs['types']", "mine"))


@pytest.mark.core
def test_a_graph_an_earlier_apply_wrote_by_a_field_of_the_persons_own_stays_while_each_cell_keeps_its_group(tmp_path: Path) -> None:
    ran = [0, 1, 2, 0, 1, 2]
    adata = _small()
    _own_paga_session(tmp_path, "first.cellucid-session", categories=["a", "b", "c"], codes=ran).apply(adata, dry_run=False)
    names = ("uns/paga", "uns/mine_sizes")

    def again(name: str, categories: list[str], codes: list[int], *, overwrite: bool = True) -> tuple[dict[str, tuple[str, str | None]], list[dict[str, Any]]]:
        held = adata.copy()
        plan = _own_paga_session(tmp_path, f"{name}.cellucid-session", categories=categories, codes=codes).apply(held, dry_run=False, overwrite=overwrite).plan
        assert ("paga" in held.uns) == any(status == "unchanged" for status, _ in _computed_rows(plan).values())
        return _computed_rows(plan), [follower for entry in computed_applied(held) for follower in entry["follows"]]

    def by(categories: list[str]) -> list[dict[str, Any]]:
        return [{"key": key, "groups": "mine", "categories": categories} for key in names]

    unchanged = {name: ("unchanged", None) for name in names}
    assert again("same", ["a", "b", "c"], ran) == (unchanged, by(["a", "b", "c"]))
    assert again("renamed", ["a", "B", "c"], ran) == (unchanged, by(["a", "B", "c"]))
    # Not replaced, the column is the earlier apply's.
    swapped = [1, 0, 2, 0, 1, 2]
    assert again("kept", ["a", "b", "c"], swapped, overwrite=False) == (unchanged, by(["a", "b", "c"]))
    assert again("swapped", ["a", "b", "c"], swapped) == ({name: ("remove", grouping_changed_note("obs['mine']")) for name in names}, [])


def _encoded(value: Any) -> Any:
    """A value as the web app's codec writes it in a result's payload."""
    if isinstance(value, dict):
        return {"$": "object", "keys": list(value), "values": [_encoded(each) for each in value.values()], "nullPrototype": False}
    if isinstance(value, list):
        return {"$": "array", "items": [_encoded(each) for each in value]}
    return {"$": "number", "value": "NaN"} if isinstance(value, float) and math.isnan(value) else value


@pytest.mark.core
def test_what_was_computed_by_numbered_clusters_stands_only_beside_those_clusters(tmp_path: Path) -> None:
    """Another run gives its clusters the same numbers, so their values say which they are (the web app's test of the same subject)."""
    changed = grouping_changed_note("obs['clusters']")
    names = ("uns/paga", "uns/clusters_sizes", "uns/umap_density_params", "uns/rank_genes_groups")

    def clusters(result_id: str, of: str) -> tuple[Any, ...]:
        result = _result(result_id, [LABELS])
        result["elements"][0]["digest"] = of
        return result, [LABELS], None, True

    def by_clusters(result_id: str, elements: list[dict[str, Any]], method: str, of: str | None = "first") -> tuple[Any, ...]:
        result = _result(result_id, elements, method=method)
        result["recipe"]["inputs"] = [{"role": "groups", "slot": "obs", "key": "clusters", "modality": None, "from": {"result": OTHER}, "columns": None}]
        result["clusters"] = {"groups": {"of": of}}
        return result, elements, None, True

    def markers(of: str) -> dict[str, Any]:
        result = _markers_result("ttest", "bh")
        result["stats"]["groups"] = [{"groupName": "0", "tested": True, "cellCount": 3}, {"groupName": "1", "tested": False, "cellCount": 3}]
        result["metadata"] |= {
            "groupBy": "clusters", "values": None, "matrix": "mapped", "groupCategories": [0, 1], "foldChange": {"mode": "log1p", "base": None, "by": "run"},
            "grouping": {"field": "clusters", "columns": [{"key": "clusters", "modality": None, "made": True, "of": of}], "categories": ["0", "1"]},
        }
        provenance = dict.fromkeys(("arrays", "cells", "dataset", "genesBy", "genesReadFor", "mapping", "options", "pages", "values", "visible"))
        return {"kind": "markers", "version": 2, "payload": _encoded(result), "provenance": {**provenance, "code": MARKERS_CODE}}

    # A record that names the column and not its categories: where the cells of each group lie densest.
    density = {"slot": "uns", "key": "umap_density_params", "structure": "uns.record",
               "literals": {"form": "value", "value": {"covariate": "clusters", "components": ["1", "2"]}}}

    def step(name: str, results: list[tuple[Any, ...]], analysis: dict[str, Any] | None = None) -> CellucidSession:
        none: dict[str, Any] = {"windows": [], "docked": None}
        value = none if analysis is None else {**none, "docked": {"modes": {"genesPanel": {"settings": {}, "result": analysis}}}}
        return _session(tmp_path, results, view={"analysis": value}, opening={"analysis": none}, name=f"{name}.cellucid-session")

    def rows(plan: ApplyPlan) -> dict[str, tuple[str, str | None]]:
        return {row.name: (row.status, row.note) for row in plan.rows if row.kind in ("computed", "analysis-result")}

    read = [by_clusters(RESULT, _paga("clusters", ["0", "1"]), "paga"), by_clusters("e" * 64, [density], "embedding-density")]
    first, second = clusters(OTHER, "first"), clusters("c" * 64, "second")
    mine = step("first", [first, *read], markers("first"))

    # Beside the clusters they were computed by: written, and the object's record says of each by which it is.
    adata = _small()
    assert rows(mine.apply(adata, dry_run=False).plan) == {"obs/clusters": ("write", None), **dict.fromkeys(names, ("write", None))}
    assert [(follower["groups"], follower["of"]) for entry in computed_applied(adata) for follower in entry["follows"]] == [("clusters", "first")] * 2
    assert [entry["clusters"] for entry in analyses_applied(adata)] == [{"groups": "clusters", "of": "first"}]
    assert rows(mine.apply(adata, overwrite=True)) == {name: ("unchanged", None) for name in ("obs/clusters", *names)}
    # The clusters of another run stand under the name, as many and with the same numbers: none is written, and why.
    theirs = step("second", [second, *read], markers("first"))
    other = _small()
    assert rows(theirs.apply(other, dry_run=False).plan) == {"obs/clusters": ("write", None), **dict.fromkeys(names, ("not-applied", changed))}
    assert not {"paga", "clusters_sizes", "umap_density_params", "rank_genes_groups"} & set(other.uns)
    # A column of the object's own is no clusters of the session's: those not applied over it, or removed there.
    own = _small()
    own.obs["clusters"] = pd.Categorical(["0", "1"] * 3)
    left = dict.fromkeys(names, ("not-applied", grouping_not_applied_note("obs['clusters']")))
    assert rows(mine.apply(own)) == {"obs/clusters": ("not-applied", taken_element_note("obs", "clusters", None)), **left}
    assert rows(step("alone", read, markers("first")).apply(own)) == left
    # Which clusters were read not known: by their names, as a column of names is.
    unknown = step("unknown", [second, by_clusters(RESULT, _paga("clusters", ["0", "1"]), "paga", None)])
    assert rows(unknown.apply(_small())) == dict.fromkeys(("obs/clusters", *names[:2]), ("write", None))

    # In the object already: taken off by the apply that writes others over them, whether or not the step holds the results.
    replaced = ("replace", REPLACED_ELEMENT_NOTE)
    for name, session, taken in (("bare", step("bare", [second]), (*names[:2], names[3])), ("all", theirs, names)):
        later = adata.copy()
        plan = session.apply(later, dry_run=False, overwrite=True).plan
        kept = [(row.name, row.status, row.note) for row in plan.rows if row.kind in ("computed", "analysis-result") and row.status != "not-applied"]
        assert sorted(kept) == sorted([("obs/clusters", *replaced), *((each, "remove", changed) for each in taken)]), name
        assert not {each.removeprefix("uns/") for each in taken} & set(later.uns), name
        assert analyses_applied(later) == [], name
    # The same values by the new clusters are theirs from then on.
    later = adata.copy()
    assert rows(step("equal", [second], markers("second")).apply(later, dry_run=False, overwrite=True).plan)["uns/rank_genes_groups"] == ("unchanged", None)
    assert [entry["clusters"]["of"] for entry in analyses_applied(later)] == ["second"]


@pytest.mark.core
def test_a_category_renamed_is_named_anew_wherever_a_record_names_it_in_its_form() -> None:
    """The web app's rule (``grouping-names.js``), on the forms scanpy, anndata and an apply hold a record's names in."""
    # The column's categories as the object holds them, as a run before an earlier rename had them, and after the apply.
    of_now = CategoryNames(lists=[["B", "NK", "T"], ["B", "NK cell", "T"]], after=["B", "Natural killer", "T"])

    def renamed(record: dict[str, Any], names: CategoryNames = of_now) -> Any:
        return renamed_grouping(record, {}, {"type": names})

    def fields(*names: str, kind: str = "O") -> np.recarray:
        return np.rec.fromarrays([np.array(["g1", "g2"], dtype=kind) for _ in names], dtype=[(name, kind) for name in names])

    for was in ("NK", "NK cell"):
        for names in (fields("T", was), fields("T", was, kind="<U2"), np.asarray(fields("T", was, kind="<U2")).view(np.ndarray)):
            record = {"params": {"groupby": "type", "reference": "rest"}, "names": names, "pts": pd.DataFrame({"T": [0.5], was: [0.25]}, index=["g1"])}
            out = renamed(record)
            assert out["names"].dtype.names == ("T", "Natural killer") and type(out["names"]) is type(names)
            assert out["names"]["Natural killer"].tolist() == ["g1", "g2"] and out["names"].dtype["T"] == names.dtype["T"]
            assert out["pts"].columns.tolist() == ["T", "Natural killer"] and out["pts"].index.tolist() == ["g1"]
            assert names.dtype.names == ("T", was) and record["pts"].columns.tolist() == ["T", was], "the object's own is not changed under it"
        for listed in (["T", was, "B"], np.array(["T", was, "B"], dtype=object), np.array(["T", was, "B"]), pd.array(["T", was, "B"], dtype="string")):
            out = renamed({"groupby": ["type"], "linkage": [0.5], "categories_ordered": listed, "dendrogram_info": {"ivl": listed, "leaves": [2, 1, 0]}})
            for held in (out["categories_ordered"], out["dendrogram_info"]["ivl"]):
                assert type(held) is type(listed) and list(held) == ["T", "Natural killer", "B"]
        assert list(renamed({"batched_by": "type", "batches": {"B": {}, was: {}}})["batches"]) == ["B", "Natural killer"]
        # An enrichment's table: a group stands in as many rows as it has sets, and a set of its name keeps it.
        for kind in (object, "string", "category"):
            table = pd.DataFrame({"group": pd.Series([was, was, "T"], index=["0", "1", "2"], dtype=kind), "set": ["NK", "b", "NK"]})
            out = renamed({"params": {"groupby": "type"}, "table": table})["table"]
            assert out["group"].tolist() == ["Natural killer", "Natural killer", "T"] and out["group"].dtype.kind == table["group"].dtype.kind
            assert out["set"].tolist() == ["NK", "b", "NK"] and out.index.tolist() == ["0", "1", "2"] and table["group"].tolist() == [was, was, "T"]
            assert renamed({"params": {"groupby": "type"}, "table": table}, CategoryNames(lists=[["T", was]], after=["T", "NK/T"]))["table"]["group"].tolist() == ["NK/T", "NK/T", "T"]
    # The group compared with, which is no field of the record; "rest" is every other cell, never a category.
    against = {"params": {"groupby": "type", "reference": "NK"}, "names": fields("B", "T")}
    assert renamed(against)["params"]["reference"] == "Natural killer"
    rest = {"params": {"groupby": "type", "reference": "rest"}, "names": fields("a", "rest")}
    assert renamed(rest, CategoryNames(lists=[["a", "rest"]], after=["a", "others"]))["params"]["reference"] == "rest"
    # Two categories that took each other's names are told by the order the record has them in.
    assert category_names_after(["a", "b"], CategoryNames(lists=[["a", "b"]], after=["b", "a"])) == {"a": "b", "b": "a"}
    assert category_names_after(["b", "a"], CategoryNames(lists=[["a", "b"], ["b", "a"]], after=["a", "c"])) == {"b": "a", "a": "c"}
    # Doublet scores hold each sample under its category's name as a store can name it: read by that key or by the
    # category's own name (as scanpy holds it in memory), and left as it is while the category is.
    for key, was, now, to in (
        ("NK", "NK", "NK/T", "NK_T"), ("NK_T", "NK/T", "NKT", "NKT"), ("NK/T", "NK/T", "NKT", "NKT"),
        ("NK_T", "NK/T", "NK/T cells", "NK_T cells"), ("NK", "NK", "b", "b_2"),
    ):
        out = renamed({"batched_by": "type", "batches": {"B": {"threshold": 0.5}, key: {"threshold": 0.25}}}, CategoryNames(lists=[["B", was]], after=["B", now]))
        assert out["batches"] == {"B": {"threshold": 0.5}, to: {"threshold": 0.25}}
    for key in ("NK_T", "NK/T"):
        out = renamed({"batched_by": "type", "batches": {"B": {}, key: {}}}, CategoryNames(lists=[["B", "NK/T"]], after=["Plasma", "NK/T"]))
        assert list(out["batches"]) == ["Plasma", key]
    # PAGA holds a group by its place; names no list holds, categories made one, two groups of one name, and a data
    # frame's column no store can name: the record as it is, whole.
    samples = {"batched_by": "type", "batches": {"B": {}, "NK": {}}}
    for record, names in (
        ({"groups": "type", "connectivities": [1]}, of_now),
        (samples, CategoryNames(lists=[["x", "y"]], after=["x", "z"])),
        (samples, CategoryNames(lists=[["B", "NK"]], after=[])),
        (samples, CategoryNames(lists=[["NK", "T"]], after=["B", "T"])),
        ({"params": {"groupby": "type", "reference": "rest"}, "names": fields("T", "NK"), "pts": pd.DataFrame({"T": [0.5], "NK": [0.25]}, index=["g1"])},
         CategoryNames(lists=[["NK", "T"]], after=["NK/T", "T"])),
        ({"params": {"groupby": "type"}, "table": {"group": ["NK", "gone", "NK"]}}, CategoryNames(lists=[["B", "NK"]], after=["B", "gone"])),
    ):
        assert renamed(record, names) is record


def _carried(slot: str, key: str, structure: str, value: Any, about: dict[str, Any] | None = None) -> dict[str, Any]:
    """An element of ``uns`` as a session carries it: ``value`` (as scanpy made it), its arrays of numbers apart."""
    parts: dict[str, Any] = {}

    def split(item: Any) -> Any:
        if isinstance(item, Mapping):
            return {str(name): split(member) for name, member in item.items()}
        if isinstance(item, np.ndarray) and item.dtype.kind in "fiu":
            name = f"part{len(parts)}"
            parts[name] = files.typed("Float64Array", item.ravel())
            return {"$part": name, "shape": list(item.shape)}
        if sp.issparse(item):
            name = f"graph{len(parts)}"
            parts.update({f"{name}/indptr": files.typed("Int32Array", item.indptr), f"{name}/indices": files.typed("Int32Array", item.indices),
                          f"{name}/data": files.typed("Float64Array", item.data)})
            return {"$sparse": name, "format": "csr", "shape": list(item.shape)}
        if isinstance(item, (list, tuple, np.ndarray)):
            return [split(member) for member in item]
        return item.item() if isinstance(item, np.generic) else item

    return {"slot": slot, "key": key, "structure": structure, "about": {"encoding": "dict", **(about or {})},
            "literals": {"form": "value", "value": split(value)}, "parts": parts}


@pytest.mark.parametrize("own", [False, True], ids=["a column of the object", "a field of the person's own"])
def test_scanpy_reads_and_draws_each_of_its_records_once_a_category_is_renamed(tmp_path: Path, own: bool) -> None:
    """Every record of scanpy's that says how the cells were grouped, computed by three groups, applied once a category
    and the column are called otherwise, and the object's own beside them: scanpy finds each group by the name it has now."""
    import scanpy as sc

    groups, was, now = "mine" if own else "batch", ["a", "b", "c"], ["a", "B cells", "c"]
    codes = [0, 1, 2, 0, 1, 2]

    def fresh() -> ad.AnnData:
        adata = _small()
        adata.X = np.random.default_rng(1).random((N, 2), dtype=np.float32)
        adata.obsm["X_rep"] = np.random.default_rng(2).random((N, 4))
        adata.obs["batch"] = pd.Categorical.from_codes(codes, was)
        return adata

    # What scanpy makes by the names of the run.
    ran = fresh()
    ran.obs[groups] = pd.Categorical.from_codes(codes, was)
    sc.tl.dendrogram(ran, groups, use_rep="X_rep")
    sc.tl.rank_genes_groups(ran, groups, groups=["b", "c"], reference="a", pts=True, method="t-test")
    about = {"groups": groups, "categories": was}
    scores = np.linspace(0, 1, 8)
    doublets = {"batched_by": groups, "batches": {name: {"threshold": 0.5, "doublet_scores_sim": scores} for name in was}}
    numbers = {"slot": "obs", "structure": "obs.numbers", "literals": {"form": "column", "kind": "numbers"},
               "parts": {"values": files.typed("Float32Array", np.linspace(0, 1, N))}}
    elements = [
        _carried("uns", f"dendrogram_{groups}", "uns.hierarchy", ran.uns[f"dendrogram_{groups}"], about),
        _carried("uns", "paga", "uns.abstraction", {"groups": groups, "pos": np.eye(3, 2), "connectivities": sp.csr_matrix(np.ones((3, 3)))}, about),
        _paga(groups, was)[1],
        {**numbers, "key": f"draw_density_{groups}"},
        _carried("uns", f"draw_density_{groups}_params", "uns.record", {"covariate": groups, "components": [1, 2]}),
        {**numbers, "key": "doublet_score"},
        _carried("uns", "scrublet", "uns.record", doublets),
    ]
    result = _result(RESULT, elements, method="paga")
    result["recipe"]["inputs"] = [{"role": "groups", "slot": "obs", "key": groups, "modality": None, "from": {"own": "e" * 64} if own else "dataset", "columns": None}]
    if own:
        values = hashlib.sha256(np.array(codes, dtype="<i4").tobytes()).hexdigest()
        result["own"] = {"groups": {"field": "user_cat_1", "values": values, "categories": was}}
        overlays = files.overlays(user_fields=[files.user_category("user_cat_1", "types", now, codes)])
    else:
        overlays = files.overlays(renamed_fields=[{"source": "obs", "key": "batch", "name": "types"}],
                                  renamed_categories=[{"source": "obs", "field": "batch", "category": "b", "name": "B cells"}])
    session = _session(tmp_path, [(result, elements, None, True)], view={"field-overlays": overlays})

    adata = fresh()
    if not own:
        # The object's own records by the column, one under a key it chose: named anew with it.
        adata.uns["markers"] = ran.uns["rank_genes_groups"]
    session.apply(adata, dry_run=False)
    assert list(adata.obs["types"].cat.categories) == now
    # As the apply left it, and as anndata reads it back.
    adata.write_h5ad(tmp_path / "applied.h5ad")
    for held in (adata, ad.read_h5ad(tmp_path / "applied.h5ad")):
        drawn = {key: sorted(names) for key, names in draw_groupings(held).items()}
        assert drawn == {
            "dendrogram_types": sorted(now), "paga": [], f"draw_density_{groups}_params": [], "scrublet": sorted(now),
            **({} if own else {"markers": sorted(now)}),
        }
        # The same session again: nothing changes, whatever form the names were read back in.
        again = session.apply(held, dry_run=False)
        assert not again.applied and {status for status, _ in _computed_rows(again.plan).values()} == {"unchanged"}

    if own:
        return
    # A column whose categories the object holds in another order since: what is by their places is not written, and
    # what is by their names is, and is read.
    reordered = fresh()
    reordered.obs["batch"] = reordered.obs["batch"].cat.reorder_categories(["c", "a", "b"])
    rows = _computed_rows(session.apply(reordered, dry_run=False).plan)
    assert {name: status for name, (status, _) in rows.items() if name.startswith("uns/")} == {
        "uns/dendrogram_batch": "not-applied", "uns/paga": "not-applied", "uns/batch_sizes": "not-applied",
        "uns/draw_density_batch_params": "write", "uns/scrublet": "write",
    }
    assert {key: sorted(names) for key, names in draw_groupings(reordered).items()} == {"draw_density_batch_params": [], "scrublet": sorted(now)}


def test_a_record_follows_the_categories_through_every_apply_that_renamed_them(tmp_path: Path) -> None:
    """A dendrogram by the names of a run, on an object other applies renamed the categories of since: a copy opened again
    and computed on, the first run's session applied later, and two categories that took each other's names in one apply."""
    def session(name: str, categories: list[str], renames: dict[str, str]) -> CellucidSession:
        ordered = [categories[1], categories[0]]
        tree = _carried("uns", "dendrogram_batch", "uns.hierarchy", {"groupby": ["batch"], "linkage": np.ones((1, 4)), "categories_ordered": ordered},
                        {"groups": "batch", "categories": categories})
        result = _result(RESULT, [tree], method="dendrogram")
        result["recipe"]["inputs"] = [{"role": "groupby", "slot": "obs", "key": "batch", "modality": None, "from": "dataset", "columns": None}]
        view = files.overlays(renamed_categories=[{"source": "obs", "field": "batch", "category": old, "name": new} for old, new in renames.items()])
        # Each of a history of its own: the names an object holds of one are not taken back by another.
        return _session(tmp_path, [(result, [tree], None, True)], view={"field-overlays": view}, name=f"{name}.cellucid-session", history=name)

    def applied(adata: ad.AnnData, of: CellucidSession) -> tuple[dict[str, tuple[str, str | None]], list[str]]:
        rows = _computed_rows(of.apply(adata, dry_run=False).plan)
        return rows, list(adata.uns["dendrogram_batch"]["categories_ordered"])

    written, unchanged = {"uns/dendrogram_batch": ("write", None)}, {"uns/dendrogram_batch": ("unchanged", None)}
    adata = _small()
    first = session("first", ["x", "y"], {"x": "ex"})
    assert applied(adata, first) == (written, ["y", "ex"])
    assert applied(adata, session("then", ["x", "y"], {"y": "why"})) == (unchanged, ["why", "ex"])

    def opened_again() -> ad.AnnData:
        again = adata.copy()
        del again.uns["dendrogram_batch"]
        again.uns["cellucid"] = {key: value for key, value in again.uns["cellucid"].items() if key != "computed"}
        return again

    # Computed on the object as it is now, on what it was between the two applies, and before both.
    assert applied(opened_again(), session("now", ["ex", "why"], {})) == (written, ["why", "ex"])
    assert applied(opened_again(), session("between", ["ex", "y"], {})) == (written, ["why", "ex"])
    assert applied(opened_again(), session("before", ["x", "y"], {})) == (written, ["why", "ex"])
    swapped = _small()
    swap = session("swapped", ["x", "y"], {"x": "y", "y": "x"})
    assert applied(swapped, swap) == (written, ["x", "y"])
    assert _computed_rows(swap.apply(swapped)) == unchanged


def _names_step(columns: dict[str, str], categories: list[tuple[str, str, str]] | None = None, **changes: Any) -> dict[str, Any]:
    """What a step calls the dataset's columns and categories."""
    return files.overlays(
        renamed_fields=[{"source": "obs", "key": key, "name": name} for key, name in columns.items()],
        renamed_categories=[{"source": "obs", "field": field, "category": category, "name": name} for field, category, name in categories or []],
        **changes,
    )


def _made(plan: ApplyPlan) -> list[tuple[str, str | None, str, str | None]]:
    """Each row of an apply but presentation: its name, the first name it is from, its status and note."""
    return [(row.name, row.from_[0] if row.from_ else None, row.status, row.note) for row in plan.rows if row.kind != "presentation"]


def test_what_a_result_was_computed_by_is_found_by_the_sessions_name_whatever_earlier_applies_called_it(tmp_path: Path) -> None:
    """A computed column and what follows it renamed again, two columns that exchanged names, and a column the object
    holds of its own: the web app's own cases (``history-anndata-copy.test.mjs``)."""
    def made(name: str, view: dict[str, Any], *, clustering: bool = True) -> CellucidSession:
        return _paga_session(tmp_path, "clusters", ["0", "1"], name=f"{name}.cellucid-session", view={"field-overlays": view}, clustering=clustering)

    # A computed column the apply writes and renames, renamed again by the next: found where it is, with what follows it.
    adata = _small()
    made("once", _names_step({"clusters": "types"}, [("clusters", "0", "T")])).apply(adata, dry_run=False)
    assert list(adata.obs.columns) == ["batch", "types"] and adata.uns["paga"]["groups"] == "types"
    again = made("again", _names_step({"clusters": "states"}, [("clusters", "0", "T cells")])).apply(adata, dry_run=False)
    assert _made(again.plan) == [
        ("obs/clusters", None, "unchanged", None), ("uns/paga", None, "unchanged", None), ("uns/clusters_sizes", None, "unchanged", None),
        ("states", "types", "write", RENAMED_COLUMN_NOTE), ("T cells", "T", "write", None),
    ]
    assert list(adata.obs.columns) == ["batch", "states"] and list(adata.obs["states"].cat.categories) == ["T cells", "1"]
    assert adata.uns["paga"]["groups"] == "states" and "states_sizes" in adata.uns and "types_sizes" not in adata.uns
    # A step before the result says nothing of the column it made: its names stay.
    before = _session(tmp_path, [], name="before.cellucid-session").apply(adata, dry_run=False)
    assert not before.applied and list(adata.obs["states"].cat.categories) == ["T cells", "1"]

    # Two columns that exchanged names in an earlier apply: a result by one of them is by the session's, and is not
    # written under a name the other has now.
    exchanged = _small()
    exchanged.obs["clusters"] = pd.Categorical(["0", "1"] * 3)
    swap = _names_step({"clusters": "batch", "batch": "clusters"})
    _session(tmp_path, [], view={"field-overlays": swap}, name="swap.cellucid-session").apply(exchanged, dry_run=False)
    assert list(exchanged.obs["batch"]) == ["0", "1"] * 3
    later = _made(made("later", swap, clustering=False).apply(exchanged))
    assert [(name, was, status) for name, was, status, _ in later] == [
        ("uns/paga", None, "not-applied"), ("uns/clusters_sizes", None, "not-applied"), ("batch", "clusters", "unchanged"), ("clusters", "batch", "unchanged"),
    ]
    assert later[0][3] == later[1][3] == grouping_name_note("obs['batch']", "clusters")

    # A computed column that is not applied (the object holds another of its own under the key): what the session calls
    # it and its categories, a copy of it, and its colors, are not that other column's.
    own = _small()
    own.obs["clusters"] = pd.Categorical(["a", "b"] * 3)
    kept = _made(made("kept", _names_step({"clusters": "types"}, [("clusters", "0", "T")])).apply(own))
    assert [row for row in kept if not row[0].startswith(("obs/", "uns/"))] == [
        ("types", "clusters", "not-applied", unapplied_column_note("clusters")), ("T", "0", "not-applied", unapplied_column_note("clusters")),
    ]

    # The session opened on the copy, a name of it renamed there: the two renames are of one category, applied once or again.
    opened = _small()
    _session(tmp_path, [], view={"field-overlays": _names_step({}, [("batch", "x", "T")])}, name="open.cellucid-session").apply(opened, dry_run=False)
    chained = _session(tmp_path, [], view={"field-overlays": _names_step({}, [("batch", "x", "T"), ("batch", "T", "T cells")])}, name="chained.cellucid-session")
    assert _made(chained.apply(opened, dry_run=False).plan) == [("T cells", "T", "write", None)]
    assert [status for _, _, status, _ in _made(chained.apply(opened))] == ["unchanged", "unchanged"]


@pytest.mark.core
def test_a_copy_of_what_may_change_brings_its_own_numbers_and_one_without_reads_only_the_dataset(tmp_path: Path) -> None:
    """A copy of a computed or a pushed field holds its numbers itself, whatever result, field or column has the name
    it was made from; one that holds none names a column of the dataset, and never what a result or the person made."""
    score = {"slot": "obs", "key": "score", "structure": "obs.numbers", "literals": {"form": "column", "kind": "numbers"},
             "parts": {"values": files.typed("Float32Array", np.arange(N) / 10)}}
    numbers = np.arange(N) / 3
    fields = [
        files.user_values("user_1", "my score", numbers, dtype="Float64Array"), files.user_values("user_2", "depth", np.arange(N) * 2),
        files.user_copy("user_3", "of depth", "obs", "depth"), files.user_copy("user_4", "of score", "obs", "score"),
        files.user_copy("user_5", "of pushed", "obs", "pushed"), files.user_values("user_6", "pushed", np.arange(N)),
    ]
    view = {"field-overlays": files.overlays(user_fields=fields, renamed_fields=[{"source": "obs", "key": "depth", "name": "depth of the file"}])}
    for name, values in (("values", True), ("recipes", False)):
        session = _session(tmp_path, [(_result(RESULT, [score], method="pca"), [score], None, values)], view=view, name=f"{name}.cellucid-session")
        for own_score in (False, True):
            adata = _small()
            adata.obs["depth"] = np.arange(N, dtype=np.float32) + 100
            if own_score:
                adata.obs["score"] = np.full(N, 7.0)
            pulled = adata.copy()
            plan = session.apply(adata)
            left_out = {"of score": copy_absent_note("score"), "of pushed": copy_absent_note("pushed")}
            assert {row.name: row.note for row in plan.rows if row.kind == "user-field" and row.status == "not-applied"} == left_out
            with pytest.warns(UserWarning) as said:
                summary = pull(pulled, tmp_path / f"{name}.cellucid-session", on_conflict="suffix")
            assert summary.skipped.items() >= left_out.items()
            assert len(said) == 1 and all(field in str(said[0].message) for field in summary.skipped)
            plan.apply()
            for written in (adata, pulled):
                assert written.obs["my score"].dtype == np.float64 and written.obs["my score"].tolist() == numbers.tolist()
                assert written.obs["of depth"].tolist() == [100.0, 101.0, 102.0, 103.0, 104.0, 105.0], (name, own_score)


def test_a_copy_whose_field_the_object_no_longer_has_is_left_out_alone(tmp_path: Path) -> None:
    adata = _small()
    adata.obs["words"], adata.obs["depth"] = ["a", "b"] * 3, np.arange(N, dtype=np.float32)
    fields = [
        files.user_copy("user_1", "of gone", "obs", "gone"), files.user_copy("user_2", "of words", "obs", "words"),
        files.user_copy("user_3", "of a gene", "var", "g9"), files.user_copy("user_4", "of a gene moved", "var", "g1", source_index=0),
        files.user_copy("user_5", "of depth", "obs", "depth"), files.user_copy("user_6", "of g1", "var", "g1", source_index=1),
        # The copy of a copy names what the first is of: no field of the person's own is a source.
        files.user_copy("user_7", "ring a", "obs", "ring b"), files.user_copy("user_8", "ring b", "obs", "ring a"),
    ]
    plan = _session(tmp_path, [], view={"field-overlays": files.overlays(user_fields=fields)}).apply(adata)
    assert {row.name: row.note for row in plan.rows if row.kind == "user-field"} == {
        "of gone": copy_absent_note("gone"), "of words": copy_not_numbers_note("words"), "of a gene": copy_gene_note("g9"),
        "of a gene moved": copy_gene_note("g1"), "of depth": None, "of g1": None,
        "ring a": copy_absent_note("ring b"), "ring b": copy_absent_note("ring a"),
    }
    plan.apply()
    assert adata.obs["of depth"].tolist() == adata.obs["depth"].tolist() and "of gone" not in adata.obs


def test_what_a_step_uses_is_found_under_the_name_an_earlier_apply_gave_it(tmp_path: Path) -> None:
    """A column the step reads, copies, or chose its cells by, which the object calls otherwise since an earlier apply."""
    columns = {"batch": "donor", "score": "quality"}
    adata = _small()
    adata.obs["score"] = np.arange(N, dtype=np.float32)
    _session(tmp_path, [], view={"field-overlays": _names_step(columns)}, name="first.cellucid-session").apply(adata, dry_run=False)
    assert list(adata.obs.columns) == ["donor", "quality"]

    copied = {"field-overlays": _names_step(columns, user_fields=[files.user_copy("user_1", "score (copy)", "obs", "score", source_index=1)])}
    _session(tmp_path, [], view=copied, name="copied.cellucid-session").apply(adata, dry_run=False)
    assert adata.obs["score (copy)"].tolist() == adata.obs["quality"].tolist()

    spec = {"method": "stratified", "k": 4, "seed": 0, "field": "batch", "allocation": "proportional", "minPerCategory": 1}
    shown = _small()
    shown.obs = shown.obs.rename(columns={"batch": "donor"})
    chosen = known_cells(saved_on=None, cells_value={"open": spec, "genes": None}, shown=shown, n_obs=N, step="s1", column_of={"batch": "donor"}.get)
    assert chosen is not None
    assert chosen.tolist() == known_cells(saved_on=None, cells_value={"open": spec, "genes": None}, shown=_small(), n_obs=N, step="s1", column_of=lambda key: key).tolist()


@pytest.mark.core
@pytest.mark.parametrize("kind", ["markers", "enrichment"])
def test_an_analysiss_groups_are_named_as_their_categories_are_called_now(kind: str) -> None:
    groups, places = ("b", "a", "small groups"), [1, 0, -1]

    def grouped(columns: list[dict[str, Any]]) -> GroupedBy:
        grouping = {"field": "shown", "columns": columns, "categories": ["a", "b"]}
        if kind == "markers":
            return groups_of_markers({
                "stats": {"groups": [{"groupName": name} for name in groups]},
                "metadata": {"groupBy": "shown", "grouping": grouping, "groupCategories": places},
            })
        of = groups_of_enrichment({
            "source": {"analysis": "markers", "of": "shown", "grouping": grouping},
            "columns": [{"name": name, "category": place} for name, place in zip(groups, places, strict=True)],
        })
        assert isinstance(of, GroupedBy)
        return of

    def names_of(columns: list[dict[str, Any]], fields: dict[str, OwnField] | None = None) -> tuple[str | None, list[str]]:
        return group_names_of(
            grouped(columns), rename={"batch": "donor"}, source_of=lambda key: key if key == "batch" else None,
            categories_of=lambda column: CategoryNames(lists=[["b", "a"]], after=["b", "A"]), fields=fields or {}, tables={},
        )

    # The dataset's column, its categories in another order now, by the names it had at the run; one it lacks as it ran.
    assert names_of([{"key": "batch", "modality": None}]) == ("donor", ["b", "A", "small groups"])
    assert names_of([{"key": "gone", "modality": None}]) == ("gone", ["b", "a", "small groups"])
    # A field of the person's own, by its categories' places while it says the same of each cell.
    codes = [0, 1, 0]
    values = hashlib.sha256(np.array(codes, dtype="<i4").tobytes()).hexdigest()
    field = OwnField(key="types", status="write", values=pd.Series(pd.Categorical.from_codes(codes, ["A", "B"])))
    own = {"key": "shown", "modality": None, "user": "user_1"}
    assert names_of([{**own, "values": values}], {"user_1": field}) == ("types", ["B", "A", "small groups"])
    for said, fields in (({"values": "of other cells"}, {"user_1": field}), ({}, {"user_1": field})):
        assert names_of([{**own, **said}], fields) == ("types", ["b", "a", "small groups"])
    assert names_of([{**own, "values": values}]) == ("shown", ["b", "a", "small groups"])


@pytest.mark.core
def test_an_enrichments_programs_are_named_as_the_columns_of_the_table_of_that_very_result() -> None:
    """By the result and the column's name at its run, whatever the enrichment called it then; as then where the step has
    that result no more, though another has a table of the same name."""
    result = {
        "source": {"analysis": "programs", "of": "X_cnmf", "result": RESULT, "grouping": None},
        "columns": [{"id": "Program 2", "name": "NK"}, {"id": "Program 1", "name": "Program 1"}],
    }
    grouped = groups_of_enrichment(result)
    assert grouped is not None

    def names_of(tables: dict[str, dict[str, str]]) -> tuple[str | None, list[str]]:
        return group_names_of(grouped, rename={}, source_of=lambda key: None, categories_of=lambda column: None, fields={}, tables=tables)

    named = {"Program 1": "Interferon", "Program 2": "NK/T"}
    assert names_of({RESULT: named}) == (None, ["NK/T", "Interferon"])
    assert names_of({OTHER: named}) == names_of({}) == (None, ["NK", "Program 1"])
    for wrong in ({"source": {**result["source"], "result": None}}, {"columns": [{"name": "NK"}]}):
        with refused("apply-result-content"):
            groups_of_enrichment({**result, **wrong})


@pytest.mark.core
def test_a_modalitys_graph_of_groups_needs_its_modalitys_column(tmp_path: Path) -> None:
    mapping = files.mapping(
        embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}], "defaults": {"1d": None, "2d": {"key": "X_draw", "columns": [0, 1]}, "3d": None}},
        modality="rna",
    )
    session = _paga_session(tmp_path, "clusters", ["0", "1"], name="modality.cellucid-session", modality="prot", mapping=mapping)
    note = "Computed by the groups of mod['prot'].obs['clusters'], which this object does not have."
    assert _computed_rows(session.apply(_two_modalities())) == {
        "prot:uns/paga": ("not-applied", note), "prot:uns/clusters_sizes": ("not-applied", note),
    }
    held = _two_modalities()
    held.mod["prot"].obs["clusters"] = pd.Categorical(["0", "1", "0", "1"])
    assert set(_computed_rows(session.apply(held)).values()) == {("write", None)}


@pytest.mark.core
def test_a_graph_of_groups_that_does_not_say_its_grouping_is_the_sessions_defect(tmp_path: Path) -> None:
    paga = [{**element, "about": {}} for element in _paga("batch", ["x", "y"])]
    session = _session(tmp_path, [(_result(RESULT, paga, method="paga"), paga, None, True)])
    with refused("copy-labeling-unnamed"):
        session.apply(_small())


# =============================================================================
# The structure table and the shared files
# =============================================================================


@pytest.mark.parametrize(
    ("ours", "theirs"),
    [
        ("src/cellucid/computed_structures.json", "tests/fixtures/computed-structures.json"),
        ("src/cellucid/enrichment_record.json", "tests/fixtures/enrichment-record.json"),
        ("src/cellucid/rank_genes_groups_names.json", "tests/fixtures/rank-genes-groups-names.json"),
        ("tests/fixtures/analysis_codec.json", "tests/fixtures/analysis-codec.json"),
        ("tests/fixtures/computed_folded_row.json", "tests/fixtures/computed-folded-row.json"),
        ("tests/fixtures/computed_table.json", "tests/fixtures/computed-table.json"),
        ("tests/fixtures/history_golden/history_golden_mudata.cellucid-session", "tests/fixtures/history-golden-mudata.cellucid-session"),
        ("tests/fixtures/history_golden/history_golden_mudata.expected.json", "tests/fixtures/history-golden-mudata.expected.json"),
        ("tests/fixtures/history_golden/history_golden_categoricals.cellucid-session", "tests/fixtures/history-golden-categoricals.cellucid-session"),
        ("tests/fixtures/history_golden/history_golden_categoricals.expected.json", "tests/fixtures/history-golden-categoricals.expected.json"),
        ("tests/fixtures/history_golden/history_golden_names.cellucid-session", "tests/fixtures/history-golden-names.cellucid-session"),
        ("tests/fixtures/history_golden/history_golden_names.expected.json", "tests/fixtures/history-golden-names.expected.json"),
    ],
)
def test_the_shared_files_are_the_web_apps_byte_for_byte(ours: str, theirs: str) -> None:
    assert_shared_file(ours, theirs)


@pytest.mark.core
def test_every_structure_a_method_writes_has_a_writer() -> None:
    document = computed_structures()
    assert document["schema"] == 5
    for name, structure in document["structures"].items():
        assert (structure["form"], structure["axis"]) in _WRITERS, (
            f"{name}: cellucid.anndata_session._computed writes no {structure['form']} on {structure['axis']}"
        )
        assert name.startswith(f"{structure['slot']}.")
    # The golden histories and the shared table hold a result of every one, so each writer above is run on real values.
    held = {element["structure"] for elements in [COMPUTED["elements"], MUDATA_EXPECTED["computed"]["elements"], *COMPUTED["replaced"].values(), *COMPUTED["removed"].values()] for element in elements.values()}
    assert held | {TABLE["element"]["structure"]} == set(document["structures"])
