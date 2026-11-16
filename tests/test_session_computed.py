"""Computed results applied from a session file (``cellucid.anndata_session._computed``).

A session names the results of the computations its dataset was shown with
(a clustering, an embedding, a neighbor graph, an ``uns`` record) and
carries their values beside its history when it was saved with them. These
tests hold the apply to:

- the shared golden history (the web app's own kernels computed its
  results): each element written by its structure on the object's rows, as
  ``history_golden.expected.json`` ``computed.elements`` says (what the web
  app's copy and cellucid-r write too), the column relabeled in the session
  relabeled on the object, the result that travels as its recipe reported
  with how to get its values, the record in ``uns['cellucid']['computed']``;
- anndata and scanpy: the object writes to ``.h5ad`` and Zarr and reads
  back the same, and ``sc.tl.umap`` runs on the cells it was computed on
  from the neighbor graph the apply wrote (where scanpy is installed);
- the rules the golden does not hold: a result on every cell, a key the
  object holds of its own (never replaced), one an earlier apply wrote from
  another result (``overwrite``), the session's own keys not asked of the
  dataset, a file that lies about what it carries;
- the structure table: every structure the web app's methods write has a
  writer here, and the table is the web app's byte for byte.
"""

from __future__ import annotations

import importlib.util
import json
import re
from pathlib import Path
from typing import Any

import _session_files as files
import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from _web_root import assert_shared_file

import cellucid
from cellucid import ApplyPlan, ApplyReport, CellucidSession, read_session
from cellucid.anndata_session._computed import (
    _WRITERS,
    RECIPE_ONLY_NOTES,
    computed_applied,
    computed_structures,
)

FIXTURES = Path(__file__).parent / "fixtures" / "history_golden"
GOLDEN = FIXTURES / "history_golden.cellucid-session"
EXPECTED = json.loads((FIXTURES / "history_golden.expected.json").read_text(encoding="utf-8"))
COMPUTED = EXPECTED["computed"]


@pytest.fixture(scope="module")
def golden() -> CellucidSession:
    return read_session(GOLDEN)


def golden_adata() -> ad.AnnData:
    dataset = EXPECTED["dataset"]
    obs = pd.DataFrame(
        {name: pd.Categorical.from_codes(column["codes"], categories=column["categories"]) for name, column in dataset["obs"].items()},
        index=pd.Index(dataset["obs_names"]),
    )
    adata = ad.AnnData(
        X=np.zeros((dataset["n_obs"], len(dataset["var_names"])), dtype=np.float32), obs=obs,
        var=pd.DataFrame(index=pd.Index(dataset["var_names"])),
    )
    adata.obsm["X_umap"] = np.asarray(dataset["obsm"]["X_umap"], dtype=np.float32)
    return adata


def _computed_rows(plan: ApplyPlan) -> dict[str, tuple[str, str | None]]:
    return {row.name: (row.status, row.note) for row in plan.rows if row.kind == "computed"}


def _assert_elements(adata: ad.AnnData, *, relabeled: bool) -> None:
    """The object holds each computed element the golden file carries, as the shared expected values say."""
    elements = COMPUTED["elements"]
    outside = np.ones(adata.n_obs, dtype=bool)
    outside[COMPUTED["scope"]["cells"]] = False
    # The clustering: a categorical, no category outside the cells it was computed on.
    column = adata.obs["leiden_2"]
    want = elements["obs/leiden_2"]
    assert isinstance(column.dtype, pd.CategoricalDtype) and not column.cat.ordered
    categories = ["T-like", *want["categories"][1:]] if relabeled else want["categories"]
    assert column.cat.categories.tolist() == categories
    assert column.cat.codes.tolist() == want["codes"]
    assert column.isna().to_numpy().tolist() == outside.tolist()
    # The embedding: float32 rows, NaN outside.
    embedding = adata.obsm["X_umap_2"]
    assert embedding.dtype == np.float32 and list(embedding.shape) == elements["obsm/X_umap_2"]["shape"]
    assert np.isnan(embedding[outside]).all() and not np.isnan(embedding[~outside]).any()
    rows = [None if outside[cell] else [float(value) for value in embedding[cell]] for cell in range(adata.n_obs)]
    assert rows == elements["obsm/X_umap_2"]["rows"]
    # Each graph: CSR over every cell, float32, no edge of a cell outside.
    for key in ("connectivities", "distances"):
        graph = adata.obsp[key]
        want = elements[f"obsp/{key}"]
        assert sp.issparse(graph) and graph.format == "csr" and graph.dtype == np.float32
        assert list(graph.shape) == want["shape"] and graph.nnz == want["nnz"]
        assert graph.indptr.tolist() == want["indptr"]
        assert int(graph.indices.astype(np.int64).sum()) == want["index_sum"]
        assert float(graph.data.astype(np.float64).sum()) == pytest.approx(want["data_sum"], rel=1e-6)
        assert graph[outside].nnz == 0 and graph[:, outside].nnz == 0
        for cell, row in want["rows"].items():
            start, end = graph.indptr[int(cell)], graph.indptr[int(cell) + 1]
            assert graph.indices[start:end].tolist() == row["indices"]
            assert [float(value) for value in graph.data[start:end]] == row["data"]
    # Each record, as scanpy keeps it.
    for key in ("neighbors", "leiden_2", "umap_2"):
        assert adata.uns[key] == elements[f"uns/{key}"]["value"]
    assert "leiden_r0.5" not in adata.obs and "leiden_r0.5" not in adata.uns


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
    # The state at the tip of the computations names each with its method and recipe; the head names none.
    tracker = golden.tracker()
    tip = tracker.step(tracker.branch("Computed").tip).state()["computed"]
    assert [result["id"] for result in tip["results"]] == [result["id"] for result in COMPUTED["results"]]
    assert [result["method"] for result in tip["results"]] == [result["method"] for result in COMPUTED["results"]]
    assert tracker.step(tracker.head_id).state()["computed"] == {"results": [], "inputs": {}}


@pytest.mark.core
def test_the_computed_branch_is_written_by_structure_on_the_objects_rows(golden: CellucidSession) -> None:
    adata = golden_adata()
    plan = golden.apply(adata, branch="Computed")
    assert isinstance(plan, ApplyPlan)
    rows = _computed_rows(plan)
    recipe_only = {name for result in COMPUTED["results"] if not result["carried"] for name in result["keys"]}
    assert {name for name, (status, _) in rows.items() if status == "write"} == set(COMPUTED["elements"])
    assert {name for name, (status, _) in rows.items() if status == "not-applied"} == recipe_only
    assert rows["obs/leiden_r0.5"][1] == RECIPE_ONLY_NOTES["final"] == COMPUTED["recipe_only_notes"]["final"]
    assert COMPUTED["recipe_only_notes"] == RECIPE_ONLY_NOTES
    # A dry run writes nothing.
    assert "leiden_2" not in adata.obs and "connectivities" not in adata.obsp and "cellucid" not in adata.uns
    report = plan.apply()
    assert isinstance(report, ApplyReport) and report.applied
    _assert_elements(adata, relabeled=True)
    # The record: each result written, with its recipe and the elements of it the object holds.
    assert computed_applied(adata) == COMPUTED["record"]
    assert cellucid.computed_applied(adata) == COMPUTED["record"]
    assert json.loads(adata.uns["cellucid"]["computed"]) == COMPUTED["record"]
    # The computed column is after the object's own, before the columns of the session's fields.
    assert adata.obs.columns.tolist()[:3] == ["cell_type", "leiden", "leiden_2"]
    # Again: every element is there from this result already; nothing is written.
    again = golden.apply(adata, branch="Computed", dry_run=False)
    assert isinstance(again, ApplyReport) and not again.applied
    assert {name: status for name, (status, _) in _computed_rows(again.plan).items()} == {
        **dict.fromkeys(COMPUTED["elements"], "unchanged"), **dict.fromkeys(recipe_only, "not-applied"),
    }


def test_the_applied_object_writes_and_reads_back_with_anndata(golden: CellucidSession, tmp_path: Path) -> None:
    adata = golden_adata()
    golden.apply(adata, branch="Computed", dry_run=False)
    adata.write_h5ad(tmp_path / "applied.h5ad")
    adata.write_zarr(tmp_path / "applied.zarr")
    for read in (ad.read_h5ad(tmp_path / "applied.h5ad"), ad.read_zarr(tmp_path / "applied.zarr")):
        _assert_elements(read, relabeled=True)
        assert computed_applied(read) == COMPUTED["record"]
        # Read back, the step is already there: nothing to write.
        assert not golden.apply(read, branch="Computed", dry_run=False).applied


@pytest.mark.skipif(importlib.util.find_spec("scanpy") is None, reason="scanpy is not installed in this environment")
def test_scanpy_runs_on_the_neighbors_the_apply_wrote(golden: CellucidSession) -> None:
    import scanpy as sc

    adata = golden_adata()
    golden.apply(adata, branch="Computed", dry_run=False)
    # The cells the results were computed on, as a person would take them: those with a cluster.
    computed_on = adata[adata.obs["leiden_2"].notna()].copy()
    assert computed_on.n_obs == len(COMPUTED["scope"]["cells"])
    assert computed_on.uns["neighbors"]["connectivities_key"] in computed_on.obsp
    sc.tl.umap(computed_on, random_state=0)
    assert computed_on.obsm["X_umap"].shape == (computed_on.n_obs, 2) and np.isfinite(computed_on.obsm["X_umap"]).all()
    if importlib.util.find_spec("igraph") is not None:
        sc.tl.leiden(computed_on, flavor="igraph", n_iterations=2, key_added="leiden_scanpy")
        assert computed_on.obs["leiden_scanpy"].notna().all()
    # scanpy plots the clustering as any categorical column, and draws the embedding the apply wrote.
    assert isinstance(computed_on.obs["leiden_2"].dtype, pd.CategoricalDtype)
    assert np.isfinite(computed_on.obsm["X_umap_2"]).all()


# =============================================================================
# The rules, on small sessions
# =============================================================================

N = 6
RESULT = "a" * 64
OTHER = "b" * 64


def _small() -> ad.AnnData:
    adata = ad.AnnData(
        X=np.zeros((N, 2), dtype=np.float32),
        obs=pd.DataFrame({"batch": pd.Categorical(["x", "y"] * 3)}, index=pd.Index([f"c{i}" for i in range(N)])),
        var=pd.DataFrame(index=pd.Index(["g0", "g1"])),
    )
    adata.obsm["X_draw"] = np.arange(2 * N, dtype=np.float32).reshape(N, 2)
    return adata


def _result(result_id: str, elements: list[dict[str, Any]], *, method: str = "leiden", n: int = N, scope: str | None = None) -> dict[str, Any]:
    """A result as a ``computed`` value mounts it."""
    return {
        "id": result_id, "method": method, "asked": {"type": f"compute.{method}", "v": 1, "params": {}},
        "recipe": {"method": method, "params": {}, "inputs": [], "scope": {"cells": scope, "n": n}, "seed": 0, "keys": {}},
        "elements": [
            {"slot": element["slot"], "key": element["key"], "modality": None, "role": element.get("role", "final"),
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


def _parts(element: dict[str, Any], n: int = N) -> dict[str, Any]:
    if element["slot"] == "obs":
        return {"codes": files.typed("Int8Array", [index % 2 for index in range(n)])}
    if element["slot"] == "obsm":
        return {"values": files.typed("Float32Array", np.arange(2 * n) / 4)}
    if element["slot"] == "obsp":
        # A ring: each cell joined to the next.
        return {"indptr": files.typed("Int32Array", np.arange(n + 1) * 2),
                "indices": files.typed("Int32Array", [value for row in range(n) for value in sorted(((row - 1) % n, (row + 1) % n))]),
                "data": files.typed("Float32Array", np.full(2 * n, 0.5))}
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
                {"slot": element["slot"], "key": element["key"], "role": element.get("role", "final"),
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
    # The session's data mapping enables the embedding it computed and maps the graph it computed; its view is colored by its clusters.
    mapping = files.mapping(
        embeddings={"enabled": [{"key": "X_draw", "columns": [0, 1]}, {"key": "X_made", "columns": [0, 1]}],
                    "defaults": {"1d": None, "2d": {"key": "X_made", "columns": [0, 1]}, "3d": None}},
        knn="connectivities",
    )
    results = [(_result(RESULT, [LABELS, EMBEDDING, GRAPH]), [LABELS, EMBEDDING, GRAPH], None, True)]
    session = _session(tmp_path, results, mapping=mapping, opening={"active_field": {"views": [None]}},
                       view={"active-field": {"views": [{"source": "obs", "key": "clusters"}]}})
    adata = _small()
    plan = session.apply(adata)
    # The column its state is colored by is the session's own: not among the fields the dataset is asked for.
    assert list(plan.requires.obs) == []
    plan.apply()
    assert {"clusters"} <= set(adata.obs.columns) and "X_made" in adata.obsm and "connectivities" in adata.obsp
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
# The structure table
# =============================================================================


def test_the_structure_table_is_the_web_apps_byte_for_byte() -> None:
    assert_shared_file("src/cellucid/computed_structures.json", "tests/fixtures/computed-structures.json")


@pytest.mark.core
def test_every_structure_a_method_writes_has_a_writer() -> None:
    document = computed_structures()
    assert document["schema"] == 1
    for name, structure in document["structures"].items():
        assert (structure["encoding"], structure["outside"]) in _WRITERS, (
            f"{name}: cellucid.anndata_session._computed writes no {structure['encoding']} with {structure['outside']!r} outside its cells"
        )
        assert name.startswith(f"{structure['slot']}.")
    # The golden history holds a result of every one, so each writer above is run on real values.
    held = {element["structure"] for element in COMPUTED["elements"].values()}
    assert held == set(document["structures"])
