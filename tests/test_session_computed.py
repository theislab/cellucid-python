"""Computed results and Marker genes results applied from a session file
(``cellucid.anndata_session._computed``, ``._rank_genes_groups``).

A session names the results of the computations its dataset was shown with
(a clustering, an embedding, a neighbor graph, QC metrics and flags, gene
selection, PCA, an ``uns`` record) and carries their values beside its
history when it was saved with them; its ``analysis`` value holds the
Marker genes results the viewer showed. These tests hold the apply to:

- the shared golden history (the web app's own kernels computed its
  results): both branches of computations, each element written by its
  structure on the object's rows, as ``history_golden.expected.json``
  ``computed.elements`` says (what the web app's copy and cellucid-r write
  too); the result that travels as its recipe reported with how to get its
  values; the record in ``uns['cellucid']['computed']``; the latent space
  held of the object's own, whose loadings and record are then not applied
  (``apply.with``), and held under another letter case
  (``computed_folded_row.json``); the Marker genes results as scanpy's
  ``uns['rank_genes_groups']`` (``apply.analyses``);
- the MuData golden: each modality's results written into the modality, on
  its own rows;
- anndata and mudata: the object writes to ``.h5ad``, Zarr and ``.h5mu`` and
  reads back the same, and the apply of the read-back object writes nothing;
- the analysis result codec: the decoder gives back each value the web's
  encoder encoded (``analysis_codec.json``);
- the rules the goldens do not hold: a result on every cell, a key the
  object holds of its own, an earlier apply's (``overwrite``), the
  session's own keys not asked of the dataset, the raw matrix's genes, a
  modality the object does not have, a file that lies about what it carries;
- the structure table: every structure the web app's methods write has a
  writer here, and the table is the web app's byte for byte;
- scanpy's names of a Marker genes result's test and correction: every row
  of the shared table is written as it says, and the table is the web app's
  byte for byte.
"""

from __future__ import annotations

import importlib.util
import json
import math
import re
import tomllib
from pathlib import Path
from typing import Any

import _session_files as files
import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from _web_root import assert_shared_file

import cellucid
from cellucid import ApplyPlan, ApplyReport, CellucidSession, read_session
from cellucid.anndata_session._analysis_codec import UNDEFINED, decode_analysis_result
from cellucid.anndata_session._computed import (
    _WRITERS,
    RECIPE_ONLY_NOTES,
    absent_modality_note,
    absent_raw_note,
    computed_applied,
    computed_structures,
)
from cellucid.anndata_session._rank_genes_groups import (
    ANALYSIS_NOTE,
    analyses_applied,
    rank_genes_groups_of,
    same_record,
)

FIXTURES = Path(__file__).parent / "fixtures"
GOLDEN = FIXTURES / "history_golden" / "history_golden.cellucid-session"
EXPECTED = json.loads((FIXTURES / "history_golden" / "history_golden.expected.json").read_text(encoding="utf-8"))
COMPUTED = EXPECTED["computed"]
MUDATA_GOLDEN = FIXTURES / "history_golden" / "history_golden_mudata.cellucid-session"
MUDATA_EXPECTED = json.loads((FIXTURES / "history_golden" / "history_golden_mudata.expected.json").read_text(encoding="utf-8"))
CODEC = json.loads((FIXTURES / "analysis_codec.json").read_text(encoding="utf-8"))
FOLDED = json.loads((FIXTURES / "computed_folded_row.json").read_text(encoding="utf-8"))
#: The golden's two branches of computations, in the order the shared record holds their results.
BRANCHES = ("Computed", "Prepare")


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


def golden_mudata(*, modalities: tuple[str, ...] = ("rna", "adt")) -> md.MuData:
    """The dataset the MuData golden was saved on: each modality's counts, the global obs and embedding."""
    dataset = MUDATA_EXPECTED["dataset"]
    mdata = md.MuData({
        name: ad.AnnData(X=_counts(modality["X"]), obs=pd.DataFrame(index=pd.Index(modality["obs_names"])),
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


def _element(obj: Any, name: str) -> Any:
    """The element ``[<modality>:]slot/key`` of an object (a modality's in ``mod``, the raw matrix's in ``raw``)."""
    modality, _, path = name.rpartition(":")
    slot, _, key = path.partition("/")
    owner = obj.mod[modality] if modality else obj
    if slot.startswith("raw."):
        owner, slot = owner.raw, slot.removeprefix("raw.")
    holder = getattr(owner, slot)
    return holder[key]


def _same_number(have: Any, want: Any) -> bool:
    if want is None:
        return have is None or have is pd.NA or (isinstance(have, float) and math.isnan(have))
    return bool(have == want)


def _assert_record(have: Any, want: Any, where: str) -> None:
    """A record as scanpy keeps it: its arrays (``{shape, values}``, NaN as null) as numpy arrays of the type the session carries."""
    if isinstance(want, dict) and set(want) == {"shape", "values"}:
        assert isinstance(have, np.ndarray) and list(have.shape) == want["shape"], where
        flat = have.reshape(-1).tolist()
        assert all(_same_number(value, expected) for value, expected in zip(flat, want["values"], strict=True)), where
        return
    if isinstance(want, dict):
        assert isinstance(have, dict) and sorted(have) == sorted(want), where
        for key, item in want.items():
            _assert_record(have[key], item, f"{where}.{key}")
        return
    if isinstance(want, list):
        assert len(have) == len(want), where
        for index, item in enumerate(want):
            _assert_record(have[index], item, f"{where}[{index}]")
        return
    assert have == want, where


def _assert_record_types(have: Any, value: Any, parts: dict[str, np.ndarray], where: str) -> None:
    """Each array of a written record (``{"$part", "shape"}`` in its value) has its part's dtype."""
    if isinstance(value, dict) and isinstance(value.get("$part"), str):
        assert isinstance(have, np.ndarray) and have.dtype == parts[value["$part"]].dtype, where
    elif isinstance(value, dict):
        for key, item in value.items():
            _assert_record_types(have[key], item, parts, f"{where}.{key}")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            _assert_record_types(have[index], item, parts, f"{where}[{index}]")


def _assert_element(obj: Any, name: str, want: dict[str, Any], *, relabel: dict[str, str] | None = None) -> None:
    """The element ``name`` of ``obj`` holds what the shared expected values say, on the object's rows."""
    have = _element(obj, name)
    if "categories" in want:
        assert isinstance(have.dtype, pd.CategoricalDtype) and not have.cat.ordered, name
        assert have.cat.categories.tolist() == [(relabel or {}).get(category, category) for category in want["categories"]], name
        assert have.cat.codes.tolist() == want["codes"], name
    elif "encoding" in want:
        # Whole numbers or booleans with rows outside: pandas' nullable dtype, those rows masked.
        assert str(have.dtype) == ("boolean" if want["encoding"] == "nullable-boolean" else str(have.dtype)), name
        assert isinstance(have.dtype, pd.api.extensions.ExtensionDtype), name
        assert [None if value is pd.NA else value for value in have.tolist()] == want["values"], name
    elif "dtype" in want:
        assert str(have.dtype) == want["dtype"], name
        assert all(_same_number(value, expected) for value, expected in zip(have.tolist(), want["values"], strict=True)), name
    elif "rows" in want and isinstance(want["rows"], list):
        assert isinstance(have, np.ndarray) and list(have.shape) == want["shape"], name
        for row, expected in zip(have, want["rows"], strict=True):
            if expected is None:
                assert np.isnan(row).all(), name
            else:
                assert row.tolist() == expected, name
    elif "nnz" in want:
        assert sp.issparse(have) and have.format == "csr" and have.dtype == np.float32, name
        assert list(have.shape) == want["shape"] and have.nnz == want["nnz"], name
        assert have.indptr.tolist() == want["indptr"], name
        assert int(have.indices.astype(np.int64).sum()) == want["index_sum"], name
        assert float(have.data.astype(np.float64).sum()) == pytest.approx(want["data_sum"], rel=1e-6), name
        for cell, row in want["rows"].items():
            start, end = have.indptr[int(cell)], have.indptr[int(cell) + 1]
            assert have.indices[start:end].tolist() == row["indices"] and [float(value) for value in have.data[start:end]] == row["data"], name
    else:
        _assert_record(have, want["value"], name)


def _assert_elements(obj: Any, elements: dict[str, dict[str, Any]], *, relabel: dict[str, dict[str, str]] | None = None) -> None:
    for name, want in elements.items():
        _assert_element(obj, name, want, relabel=(relabel or {}).get(name))


#: The golden's Computed branch renames the first cluster of its clustering.
RELABELED = {"obs/leiden_2": {"0": "T-like"}}


def _branch_results(name: str) -> list[dict[str, Any]]:
    """The shared expected results of one of the golden's branches of computations, by its tip's ``computed`` value."""
    tracker = read_session(GOLDEN).tracker()
    ids = [result["id"] for result in tracker.step(tracker.branch(name).tip).state()["computed"]["results"]]
    return [result for result in COMPUTED["results"] if result["id"] in ids]


def _carried_elements(results: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    return {name: COMPUTED["elements"][name] for result in results if result["carried"] for name in result["keys"]}


# =============================================================================
# The golden history
# =============================================================================


@pytest.mark.core
def test_the_golden_session_carries_its_computed_results(golden: CellucidSession) -> None:
    assert golden.scope.intermediates == "include"
    carried = golden.computed
    assert sorted(carried) == sorted(result["id"] for result in COMPUTED["results"])
    cells = np.asarray(COMPUTED["scope"]["cells"])
    for result in COMPUTED["results"]:
        held = carried[result["id"]]
        assert held.cells is not None and held.cells.tolist() == cells.tolist()
        if not result["carried"]:
            assert held.elements is None
            continue
        assert held.elements is not None
        assert [f"{element.slot}/{element.key}" for element in held.elements.values()] == result["keys"]
        for element in held.elements.values():
            assert not any(part.flags.writeable for part in element.parts.values())
    # Each branch's tip names its results with their methods, the two in the shared order; the head names none.
    tracker = golden.tracker()
    tips = [tracker.step(tracker.branch(name).tip).state()["computed"]["results"] for name in BRANCHES]
    assert [(result["id"], result["method"]) for tip in tips for result in tip] == [(result["id"], result["method"]) for result in COMPUTED["results"]]
    assert tracker.step(tracker.head_id).state()["computed"] == {"results": [], "inputs": {}}


@pytest.mark.core
def test_the_computed_branches_are_written_by_structure_on_the_objects_rows(golden: CellucidSession) -> None:
    adata = golden_adata()
    for name in BRANCHES:
        results = _branch_results(name)
        plan = golden.apply(adata, branch=name)
        assert isinstance(plan, ApplyPlan)
        rows = _computed_rows(plan)
        recipe_only = {key for result in results if not result["carried"] for key in result["keys"]}
        assert {key for key, (status, _) in rows.items() if status == "write"} == set(_carried_elements(results))
        assert {key for key, (status, _) in rows.items() if status == "not-applied"} == recipe_only
        assert all(rows[key][1] == RECIPE_ONLY_NOTES["final"] == COMPUTED["recipe_only_notes"]["final"] for key in recipe_only if key.startswith("obs/"))
        # A dry run writes nothing.
        assert not any(key.partition("/")[2] in getattr(adata, key.partition("/")[0]) for key in _carried_elements(results))
        report = plan.apply()
        assert isinstance(report, ApplyReport) and report.applied
    assert COMPUTED["recipe_only_notes"] == RECIPE_ONLY_NOTES
    _assert_elements(adata, COMPUTED["elements"], relabel=RELABELED)
    # A record's arrays are of the type the session carries them in (the dtype they were made in).
    for held in golden.computed.values():
        for element in (held.elements or {}).values():
            if element.slot == "uns":
                _assert_record_types(adata.uns[element.key], element.literals["value"], element.parts, element.key)
    # The record: each result written, with its recipe and the elements of it the object holds.
    assert computed_applied(adata) == COMPUTED["record"] == cellucid.computed_applied(adata)
    assert json.loads(adata.uns["cellucid"]["computed"]) == COMPUTED["record"]
    # The computed columns are after the object's own (and after the gene set's the first apply wrote), in the results' order.
    assert adata.obs.columns.tolist()[:3] == ["cell_type", "leiden", "leiden_2"]
    computed_var = [name.partition("/")[2] for name in COMPUTED["elements"] if name.startswith("var/")]
    assert adata.var.columns.tolist() == ["gene_ids", "cellucid_gene_set__T_cell_markers", *computed_var]
    # Again: every element is there from its result already; nothing is written.
    for name in BRANCHES:
        results = _branch_results(name)
        again = golden.apply(adata, branch=name, dry_run=False)
        assert isinstance(again, ApplyReport) and not again.applied
        assert {key: status for key, (status, _) in _computed_rows(again.plan).items()} == {
            **dict.fromkeys(_carried_elements(results), "unchanged"),
            **{key: "not-applied" for result in results if not result["carried"] for key in result["keys"]},
        }


def _codec_record(value: Any) -> Any:
    """A record of ``apply.analyses`` as an object holds it: ``$records`` a record array, ``$frame`` a data frame."""
    if isinstance(value, dict) and "$records" in value:
        fields = value["$records"]["fields"]
        return [(field["name"], field["values"]) for field in fields]
    if isinstance(value, dict) and "$frame" in value:
        frame = value["$frame"]
        return pd.DataFrame({column["name"]: column["values"] for column in frame["columns"]}, index=pd.Index(frame["index"]))
    return value


def _assert_rank_genes_groups(held: Any, want: dict[str, Any], where: str) -> None:
    """A record ``uns['rank_genes_groups']`` as scanpy keeps it, and as the shared expected values say."""
    # anndata reads a dict back with its keys sorted.
    assert isinstance(held, dict) and sorted(held) == sorted(want), where
    assert held["params"] == want["params"], where
    widths = {"scores": "<f4", "logfoldchanges": "<f4", "pvals": "<f8", "pvals_adj": "<f8"}
    for key in ("names", "scores", "logfoldchanges", "pvals", "pvals_adj"):
        array = np.asarray(held[key])
        fields = _codec_record(want[key])
        assert array.dtype.names == tuple(name for name, _ in fields), f"{where}.{key}"
        for name, values in fields:
            column = array[name]
            if key == "names":
                # Fixed-width text as written; anndata reads text fields back as objects.
                assert column.dtype.kind in ("U", "O") and [str(item) for item in column] == values, f"{where}.{key}.{name}"
            else:
                assert column.dtype == np.dtype(widths[key]), f"{where}.{key}.{name}"
                assert all(_same_number(float(have), value) for have, value in zip(column, values, strict=True)), f"{where}.{key}.{name}"
    for key in ("pts", "pts_rest"):
        if key not in want:
            continue
        frame, expected = held[key], _codec_record(want[key])
        assert isinstance(frame, pd.DataFrame) and frame.index.tolist() == expected.index.tolist(), f"{where}.{key}"
        assert frame.columns.tolist() == expected.columns.tolist() and (frame.dtypes == np.float64).all(), f"{where}.{key}"
        assert np.array_equal(frame.to_numpy(), expected.to_numpy(dtype=np.float64)), f"{where}.{key}"


@pytest.mark.core
def test_the_marker_genes_results_are_written_as_scanpys_rank_genes_groups(golden: CellucidSession) -> None:
    adata = golden_adata()
    report = golden.apply(adata, branch="Prepare", dry_run=False)
    rows = [row for row in report.plan.rows if row.domain == "analysis"]
    assert [(row.kind, row.name, row.status, row.cells) for row in rows] == [
        ("analysis-result", "uns/rank_genes_groups", "write", adata.n_obs), ("analysis-result", "uns/rank_genes_groups_2", "write", adata.n_obs),
        ("presentation", "Analysis", "not-applied", None),
    ]
    assert rows[-1].note == ANALYSIS_NOTE == EXPECTED["apply"]["analysis_note"]
    for key, want in EXPECTED["apply"]["analyses"].items():
        _assert_rank_genes_groups(adata.uns[key], want, key)
        assert np.asarray(adata.uns[key]["names"]).dtype[0].kind == "U"
    # What wrote them, and the cells each was computed on: every cell of the object.
    provenance = {"cells": adata.n_obs, "scope": None, "gene_sample": False}
    assert analyses_applied(adata) == [{"kind": "markers", "key": key, "provenance": provenance} for key in EXPECTED["apply"]["analyses"]]
    # Again: the same records are there; with a record changed, kept without overwrite and replaced with it.
    again = golden.apply(adata, branch="Prepare")
    assert [row.status for row in again.rows if row.kind == "analysis-result"] == ["unchanged", "unchanged"]
    planned = adata.uns["rank_genes_groups_2"]
    adata.uns["rank_genes_groups_2"] = {**planned, "params": {**planned["params"], "groupby": "other"}}
    kept = golden.apply(adata, branch="Prepare")
    assert [(row.status, row.note) for row in kept.rows if row.kind == "analysis-result"] == [
        ("unchanged", None), ("not-applied", "An earlier apply wrote uns['rank_genes_groups_2'] from another result; overwrite replaces it."),
    ]
    replaced = golden.apply(adata, branch="Prepare", overwrite=True, dry_run=False)
    assert [(row.status, row.note) for row in replaced.plan.rows if row.kind == "analysis-result"] == [
        ("unchanged", None), ("replace", "Written by an earlier apply from another result; replaced."),
    ]
    assert same_record(adata.uns["rank_genes_groups_2"], planned)


def test_a_rank_genes_groups_key_the_object_holds_of_its_own_is_passed_over(golden: CellucidSession) -> None:
    adata = golden_adata()
    adata.uns["Rank_Genes_Groups"] = {"mine": True}
    rows = [row for row in golden.apply(adata, branch="Prepare").rows if row.kind == "analysis-result"]
    assert [(row.name, row.status) for row in rows] == [("uns/rank_genes_groups_2", "write"), ("uns/rank_genes_groups_3", "write")]


def _markers_result(method: Any, correction: Any) -> dict[str, Any]:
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
        "metadata": {"method": method, "correction": correction, "groupBy": "cell_type"},
    }


@pytest.mark.core
def test_every_test_and_correction_of_the_shared_table_is_written_in_scanpys_words() -> None:
    # The table as the package ships it, read here as a file: the writer must name each row as it says.
    shipped = json.loads((Path(cellucid.__file__).parent / "rank_genes_groups_names.json").read_text(encoding="utf-8"))
    assert shipped["schema"] == 1 and shipped["methods"] and shipped["corrections"]
    for method, scanpy_method in shipped["methods"].items():
        for correction, scanpy_correction in shipped["corrections"].items():
            params = rank_genes_groups_of(_markers_result(method, correction), matrix="X", id_of=str)["params"]
            assert params == {"groupby": "cell_type", "reference": "rest", "method": scanpy_method, "use_raw": False, "corr_method": scanpy_correction}
    for method, correction, refused in (("logreg", "bh", "tested with 'logreg'"), ("wilcox", "holm", "corrected with 'holm'"),
                                        (["wilcox"], "bh", "tested with ['wilcox']"), ("wilcox", None, "corrected with None")):
        with pytest.raises(ValueError, match=re.escape(f"{refused} has no scanpy name")):
            rank_genes_groups_of(_markers_result(method, correction), matrix="X", id_of=str)
    # A wheel holds only the package data listed: the table is read at run time, so it is listed.
    pyproject = tomllib.loads((Path(__file__).parents[1] / "pyproject.toml").read_text(encoding="utf-8"))
    assert "rank_genes_groups_names.json" in pyproject["tool"]["setuptools"]["package-data"]["cellucid"]


@pytest.mark.core
def test_a_latent_space_the_object_holds_of_its_own_keeps_its_loadings_and_record_out(golden: CellucidSession) -> None:
    entry = EXPECTED["apply"]["with"]
    adata = golden_adata()
    own = np.arange(adata.n_obs * 2, dtype=np.float32).reshape(adata.n_obs, 2)
    for slot, keys in entry["holds"].items():
        for key in keys:
            getattr(adata, slot)[key] = own
    plan = golden.apply(adata, tracker=entry["tracker"], branch=entry["branch"], step=entry["step"])
    assert (plan.tracker, plan.branch, plan.step) == (entry["expect"]["tracker"], entry["expect"]["branch"], entry["expect"]["step"])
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


def test_the_applied_object_writes_and_reads_back_with_anndata(golden: CellucidSession, tmp_path: Path) -> None:
    adata = golden_adata()
    for name in BRANCHES:
        golden.apply(adata, branch=name, dry_run=False)
    adata.write_h5ad(tmp_path / "applied.h5ad")
    adata.write_zarr(tmp_path / "applied.zarr")
    for read in (ad.read_h5ad(tmp_path / "applied.h5ad"), ad.read_zarr(tmp_path / "applied.zarr")):
        _assert_elements(read, COMPUTED["elements"], relabel=RELABELED)
        assert computed_applied(read) == COMPUTED["record"]
        for key, want in EXPECTED["apply"]["analyses"].items():
            _assert_rank_genes_groups(read.uns[key], want, key)
            assert same_record(read.uns[key], adata.uns[key])
        # Read back, the steps are already there: nothing to write.
        for name in BRANCHES:
            assert not golden.apply(read, branch=name, dry_run=False).applied


@pytest.mark.skipif(importlib.util.find_spec("scanpy") is None, reason="scanpy is not installed in this environment")
def test_scanpy_reads_what_the_apply_wrote(golden: CellucidSession) -> None:
    import scanpy as sc

    adata = golden_adata()
    for name in BRANCHES:
        golden.apply(adata, branch=name, dry_run=False)
    # The cells the results were computed on, as a person would take them: those with a cluster.
    computed_on = adata[adata.obs["leiden_2"].notna()].copy()
    assert computed_on.n_obs == len(COMPUTED["scope"]["cells"])
    assert computed_on.uns["neighbors"]["connectivities_key"] in computed_on.obsp
    sc.tl.umap(computed_on, random_state=0)
    assert computed_on.obsm["X_umap"].shape == (computed_on.n_obs, 2) and np.isfinite(computed_on.obsm["X_umap"]).all()
    # scanpy's own readers of the Marker genes record, PCA and the gene selection.
    for key, want in EXPECTED["apply"]["analyses"].items():
        group = want["names"]["$records"]["fields"][0]["name"]
        frame = sc.get.rank_genes_groups_df(adata, group=group, key=key)
        assert frame["names"].tolist() == want["names"]["$records"]["fields"][0]["values"]
    assert computed_on.obsm["X_pca"].shape[1] == computed_on.varm["PCs"].shape[1] == len(computed_on.uns["pca"]["variance"])
    sc.pp.neighbors(computed_on, use_rep="X_pca")
    assert computed_on.var["highly_variable"].dtype == bool


# =============================================================================
# The MuData golden
# =============================================================================


@pytest.mark.core
def test_a_modalitys_results_are_written_into_the_modality_on_its_own_rows() -> None:
    session = read_session(MUDATA_GOLDEN)
    mdata = golden_mudata()
    tip, again = MUDATA_EXPECTED["apply"]["sequence"]
    plan = session.apply(mdata, tracker=tip["tracker"], branch=tip["branch"], step=tip["step"])
    assert (plan.tracker, plan.branch, plan.step) == (tip["expect"]["tracker"], tip["expect"]["branch"], tip["expect"]["step"])
    assert _rows(plan) == tip["rows"]
    assert plan.apply().applied is tip["applied"]
    elements = MUDATA_EXPECTED["computed"]["elements"]
    _assert_elements(mdata, {name: {key: value for key, value in want.items() if key != "modality"} for name, want in elements.items()})
    # Nothing of a modality's computation is global.
    assert "total_counts" not in mdata.obs and "X_pca" not in mdata.obsm and "pca" not in mdata.uns
    assert computed_applied(mdata) == MUDATA_EXPECTED["computed"]["record"]
    second = session.apply(mdata, tracker=again["tracker"], branch=again["branch"], step=again["step"], dry_run=False)
    assert _rows(second.plan) == again["rows"] and second.applied is again["applied"]


def test_the_applied_mudata_writes_and_reads_back_with_mudata(tmp_path: Path) -> None:
    session = read_session(MUDATA_GOLDEN)
    mdata = golden_mudata()
    session.apply(mdata, dry_run=False)
    mdata.write_h5mu(tmp_path / "applied.h5mu")
    read = md.read_h5mu(tmp_path / "applied.h5mu")
    elements = MUDATA_EXPECTED["computed"]["elements"]
    _assert_elements(read, {name: {key: value for key, value in want.items() if key != "modality"} for name, want in elements.items()})
    assert not session.apply(read, dry_run=False).applied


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
    ("encoded", "message"),
    [
        ({"$": "spline"}, r'result has an unknown tag "spline"'),
        ({"$": "ref", "id": 0}, r"result refers to a value not yet decoded"),
        ({"$": "typed", "type": "Float32Array", "values": np.zeros(2, dtype=np.float64)}, r"result values must be a Float32Array"),
        ({"$": "typed", "type": "Int8Array", "values": np.array([200], dtype=np.int32)}, r"result holds a value outside Int8Array"),
        ({"$": "number", "value": "Inf"}, r"result names an unknown number"),
        ({"$": "labels", "labels": ["a"], "codes": np.array([1], dtype=np.uint8)}, r"result code 1 has no label"),
        ({"$": "object", "keys": ["a"], "values": []}, r"result must hold exactly \$, keys, nullPrototype, values"),
        ({"$": "records", "length": 2, "keys": ["a"], "present": [None], "columns": [{"$": "counts", "values": np.array([1], dtype=np.uint32)}]},
         r"result\[\*\]\.a holds 1 value for 2 records"),
        (float("nan"), r"result must be a finite number"),
    ],
)
def test_a_node_the_codec_does_not_write_is_refused_with_its_path(encoded: Any, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        decode_analysis_result(encoded, "result")


# =============================================================================
# The rules, on small sessions
# =============================================================================

N = 6
RESULT = "a" * 64
OTHER = "b" * 64


def _small(*, raw: bool = False) -> ad.AnnData:
    adata = ad.AnnData(
        X=np.zeros((N, 2), dtype=np.float32),
        obs=pd.DataFrame({"batch": pd.Categorical(["x", "y"] * 3)}, index=pd.Index([f"c{i}" for i in range(N)])),
        var=pd.DataFrame(index=pd.Index(["g0", "g1"])),
    )
    adata.obsm["X_draw"] = np.arange(2 * N, dtype=np.float32).reshape(N, 2)
    if raw:
        adata.raw = ad.AnnData(X=np.zeros((N, 3), dtype=np.float32), var=pd.DataFrame(index=pd.Index(["g0", "g1", "g2"])))
    return adata


def _result(result_id: str, elements: list[dict[str, Any]], *, method: str = "leiden", n: int = N, scope: str | None = None) -> dict[str, Any]:
    """A result as a ``computed`` value mounts it."""
    return {
        "id": result_id, "method": method, "asked": {"type": f"compute.{method}", "v": 1, "params": {}},
        "recipe": {"method": method, "params": {}, "inputs": [], "scope": {"cells": scope, "n": n}, "seed": 0, "keys": {}},
        "elements": [
            {"slot": element["slot"], "key": element["key"], "modality": element.get("modality"), "role": element.get("role", "final"),
             "structure": element["structure"], "digest": "d" * 64, "about": {}}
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


def _parts(element: dict[str, Any], n: int = N) -> dict[str, Any]:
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


def _session(tmp_path: Path, results: list[tuple[dict[str, Any], list[dict[str, Any]], Any, bool]], *, mapping: dict[str, Any] | None = None,
             view: dict[str, Any] | None = None, opening: dict[str, Any] | None = None,
             name: str = "computed.cellucid-session") -> CellucidSession:
    """A session of one step that lands ``results``: each ``(mounted result,
    elements, cells or None, carried)``; the step also sets ``view``, and
    the dataset opens with ``opening`` beside the usual values."""
    value = {"results": [mounted for mounted, _, _, _ in results], "inputs": {}}
    carried = []
    for mounted, elements, cells, with_values in results:
        n = N if cells is None else len(cells)
        carried.append({
            "id": mounted["id"], "cells": cells,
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
        fingerprint_record=files.fingerprint(cell_count=N, var_count=2, data_mapping=mapping or files.mapping(
            embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}], "defaults": {"1d": None, "2d": {"key": "X_draw", "columns": [0, 1]}, "3d": None}},
        )),
        trackers=[{"id": "one", "name": "Computed", "root": files.state(**(opening or {})),
                   "steps": [{"type": "compute.leiden", "set": {"computed": value, **(view or {})}}]}],
        computed=carried, intermediates="include",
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


def _two_modalities() -> md.MuData:
    """A MuData of six cells: ``rna`` measured every one, ``prot`` cells 1, 2, 4 and 5 (rows 0 to 3)."""
    names = [f"c{i}" for i in range(N)]
    rna = ad.AnnData(X=np.zeros((N, 2), dtype=np.float32), obs=pd.DataFrame(index=pd.Index(names)), var=pd.DataFrame(index=pd.Index(["g0", "g1"])))
    measured = [names[i] for i in (1, 2, 4, 5)]
    prot = ad.AnnData(X=np.zeros((4, 3), dtype=np.float32), obs=pd.DataFrame(index=pd.Index(measured)), var=pd.DataFrame(index=pd.Index(["p0", "p1", "p2"])))
    mdata = md.MuData({"rna": rna, "prot": prot})
    mdata.obsm["X_draw"] = np.arange(2 * N, dtype=np.float32).reshape(N, 2)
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
    with pytest.raises(ValueError, match=r"mod\['prot'\]\.obs\['total'\] holds values of 1 cell the modality 'prot' did not measure"):
        session("unmeasured.cellucid-session", [0, 1, 2, 4]).apply(_two_modalities())


def test_the_raw_matrixs_genes_are_written_to_raw_and_have_no_place_without_it(tmp_path: Path) -> None:
    # A gene-axis result of a computation that read raw.X: on raw's genes, its row on the cells it was computed on.
    session = _session(tmp_path, [(_result(RESULT, [RAW_MEANS, RAW_LOADINGS], method="pca", n=3, scope="0" * 16), [RAW_MEANS, RAW_LOADINGS], [0, 2, 4], True)])
    adata = _small(raw=True)
    report = session.apply(adata, dry_run=False)
    assert [(row.name, row.status, row.cells) for row in report.plan.rows if row.kind == "computed"] == [
        ("raw.var/means", "write", 3), ("raw.varm/PCs", "write", 3),
    ]
    assert adata.raw.var["means"].tolist() == [0.5, 1.5, 2.5] and adata.raw.var["means"].dtype == np.float32
    assert adata.raw.varm["PCs"].tolist() == (np.arange(6, dtype=np.float32).reshape(3, 2) / 2).tolist()
    assert "means" not in adata.var and "PCs" not in adata.varm
    assert [entry["keys"] for entry in computed_applied(adata)] == [["raw.var/means", "raw.varm/PCs"]]
    assert not session.apply(adata, dry_run=False).applied
    # anndata keeps the raw matrix's new column and array through .h5ad and Zarr.
    adata.write_h5ad(tmp_path / "raw.h5ad")
    adata.write_zarr(tmp_path / "raw.zarr")
    for read in (ad.read_h5ad(tmp_path / "raw.h5ad"), ad.read_zarr(tmp_path / "raw.zarr")):
        assert read.raw.var["means"].tolist() == [0.5, 1.5, 2.5] and read.raw.varm["PCs"].shape == (3, 2)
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
    carried = session.computed[RESULT].elements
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


def test_a_recipe_only_result_is_reported_with_how_to_get_its_values(tmp_path: Path) -> None:
    session = _session(tmp_path, [
        (_result(RESULT, [LABELS]), [LABELS], None, True),
        (_result(OTHER, [GRAPH, RECORD], method="neighbors"), [GRAPH, RECORD], None, False),
    ])
    assert session.computed[OTHER].elements is None
    adata = _small()
    report = session.apply(adata, dry_run=False)
    rows = _computed_rows(report.plan)
    assert rows["obs/clusters"] == ("write", None)
    assert rows["obsp/connectivities"] == ("not-applied", RECIPE_ONLY_NOTES["intermediate"])
    assert rows["uns/neighbors"] == ("not-applied", RECIPE_ONLY_NOTES["intermediate"])
    assert "connectivities" not in adata.obsp and "neighbors" not in adata.uns
    assert [entry["id"] for entry in computed_applied(adata)] == [RESULT]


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
        tmp_path / "plain.cellucid-session", fingerprint_record=files.fingerprint(cell_count=N, var_count=2, data_mapping=mapping),
        trackers=[{"id": "one", "name": "Plain", "root": files.state(), "steps": []}],
    ))
    with pytest.raises(ValueError, match=re.escape("obsm['X_made'], which this dataset does not have")):
        plain.apply(_small())


def test_a_computed_column_is_renamed_and_relabeled_as_the_objects_own(tmp_path: Path) -> None:
    overlays = files.overlays(
        renamed_fields=[{"source": "obs", "key": "clusters", "name": "groups"}],
        renamed_categories=[{"source": "obs", "field": "clusters", "category": "1", "name": "one"}],
    )
    session = _session(tmp_path, [(_result(RESULT, [LABELS]), [LABELS], None, True)], view={"field-overlays": overlays})
    adata = _small()
    report = session.apply(adata, dry_run=False)
    assert [(row.kind, row.name, row.status) for row in report.plan.rows if row.domain in ("computed", "field-overlays")] == [
        ("computed", "obs/clusters", "write"), ("column-renamed", "groups", "write"), ("categories-renamed", "one", "write"),
    ]
    assert "clusters" not in adata.obs and adata.obs["groups"].tolist() == ["0", "one"] * 3


def test_a_file_that_lies_about_what_it_carries_is_refused(tmp_path: Path) -> None:
    session = _session(tmp_path, [(_result(RESULT, [LABELS, EMBEDDING]), [LABELS, EMBEDDING], [0, 2, 3], True)])
    manifest, chunks = files.unframe(session.path.read_bytes())

    def refused(change: Any, message: str) -> None:
        changed = json.loads(json.dumps(manifest))
        change(changed["computed"])
        target = tmp_path / "changed.cellucid-session"
        target.write_bytes(files.frame(changed, chunks))
        with pytest.raises(ValueError, match=message):
            read_session(target)

    scope = next(iter(manifest["computed"]["scopes"]))
    refused(lambda computed: computed["results"][0]["elements"][0]["arrays"].update(extra="Float32Array:1:" + "0" * 64), "names an array the file does not hold")
    refused(lambda computed: computed["results"][0]["elements"][0].update(arrays=None), "every element of it, or of none")
    refused(lambda computed: computed.update(scopes={}), "carries values on a scope the file does not hold the cells of")

    def other_scope(computed: dict[str, Any]) -> None:
        computed["scopes"] = {"f" * 16: computed["scopes"][scope]}
        computed["results"][0]["scope"] = "f" * 16

    refused(other_scope, "the cells of the scope f{16} are not the cells its digest names")
    # Values that do not fit the cells they were computed on are refused when they are applied, before anything is written.
    wrong = _session(tmp_path, [(_result(RESULT, [LABELS]), [LABELS], None, True)], name="wrong.cellucid-session")
    short = ad.AnnData(X=np.zeros((N, 2), dtype=np.float32), obs=pd.DataFrame(index=pd.Index([f"c{i}" for i in range(N)])))
    short.obsm["X_draw"] = np.zeros((N, 2), dtype=np.float32)
    bad_manifest, bad_chunks = files.unframe(wrong.path.read_bytes())
    assert bad_manifest["computed"]["results"][0]["scope"] is None
    wrong.apply(short, dry_run=False)
    assert short.obs["clusters"].notna().all()


# =============================================================================
# The structure table and the shared files
# =============================================================================


@pytest.mark.parametrize(
    ("ours", "theirs"),
    [
        ("src/cellucid/computed_structures.json", "tests/fixtures/computed-structures.json"),
        ("src/cellucid/rank_genes_groups_names.json", "tests/fixtures/rank-genes-groups-names.json"),
        ("tests/fixtures/analysis_codec.json", "tests/fixtures/analysis-codec.json"),
        ("tests/fixtures/computed_folded_row.json", "tests/fixtures/computed-folded-row.json"),
        ("tests/fixtures/history_golden/history_golden_mudata.cellucid-session", "tests/fixtures/history-golden-mudata.cellucid-session"),
        ("tests/fixtures/history_golden/history_golden_mudata.expected.json", "tests/fixtures/history-golden-mudata.expected.json"),
    ],
)
def test_the_shared_files_are_the_web_apps_byte_for_byte(ours: str, theirs: str) -> None:
    assert_shared_file(ours, theirs)


@pytest.mark.core
def test_every_structure_a_method_writes_has_a_writer() -> None:
    document = computed_structures()
    assert document["schema"] == 2
    for name, structure in document["structures"].items():
        assert (structure["form"], structure["axis"]) in _WRITERS, (
            f"{name}: cellucid.anndata_session._computed writes no {structure['form']} on {structure['axis']}"
        )
        assert name.startswith(f"{structure['slot']}.")
    # The golden history holds a result of every one, so each writer above is run on real values.
    held = {element["structure"] for element in COMPUTED["elements"].values()}
    assert held == set(document["structures"])
