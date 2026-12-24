"""
:func:`cellucid.subsample_cells` follows the subsampling specification.

- Every case of the shared conformance fixture keeps exactly the cells it
  lists. The fixture is a byte-identical copy of the web app's
  ``tests/fixtures/subsample-conformance.json``, computed in plain Python by
  its ``scripts/generate-subsample-conformance.py`` independently of every
  implementation; the test compares the copy with the web repository's file,
  as cellucid-r's does.
- The cell-set digest and the session encoding of a cell set are the
  fixture's, and so is the priority order a subsample's cells are opened in.
- It takes an AnnData (a categorical obs column, an obsm key) as it takes
  arrays, keeps ``uniform`` and ``blocks`` nested, and refuses what the
  specification refuses.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from _web_root import assert_shared_file

import cellucid
from cellucid.prepare_data._priority import stored_order_of
from cellucid.subsample import (
    SubsampleError,
    cell_set_digest,
    count_from_fraction,
    decode_cell_set,
    encode_cell_set,
)

pytestmark = pytest.mark.core

FIXTURE = Path(__file__).parent / "fixtures" / "subsample_conformance.json"
DOCUMENT = json.loads(FIXTURE.read_text("utf-8"))


def _run(case: dict) -> np.ndarray:
    method = case["method"]
    if method == "uniform":
        return cellucid.subsample_cells(case["nObs"], case["k"], seed=case["seed"])
    if method == "blocks":
        return cellucid.subsample_cells(case["nObs"], case["k"], method="blocks", seed=case["seed"], block_size=case["blockSize"])
    if method == "stratified":
        codes = np.asarray([-1 if code is None else code for code in case["codes"]])
        categories = [f"c{i}" for i in range(case["nCategories"])]
        groupby = pd.Categorical.from_codes(codes, categories=categories)
        return cellucid.subsample_cells(
            case["nObs"], case["k"], method="stratified", seed=case["seed"], groupby=groupby,
            allocation=case["allocation"], min_per_group=case["minPerCategory"],
        )
    values = np.asarray([np.nan if v is None else float(v) for v in case["coordinates"]], dtype=np.float32)
    coordinates = values.reshape(case["nObs"], case["dimensions"])
    return cellucid.subsample_cells(
        case["nObs"], case["k"], method="spatial", seed=case["seed"], basis=coordinates,
        columns=tuple(range(case["dimensions"])), grid_size=case["gridSize"],
    )


def _refused(code: str, request: Callable[[], object]) -> None:
    """The request is refused by the code of the rule it breaks, the web app's where it has the rule."""
    with pytest.raises(SubsampleError) as refused:
        request()
    assert refused.value.code == code


def test_the_fixture_is_the_web_apps_byte_for_byte() -> None:
    assert_shared_file("tests/fixtures/subsample_conformance.json", "tests/fixtures/subsample-conformance.json")


def test_the_fixture_is_of_the_version_this_suite_reads() -> None:
    assert DOCUMENT["version"] == 1


def test_sizes_are_the_specifications() -> None:
    for item in DOCUMENT["refusals"]:
        _refused("subsample-minimum-per-category", lambda item=item: _run(item))
    for item in DOCUMENT["fraction"]:
        assert count_from_fraction(item["fraction"], item["nObs"]) == item["k"]


@pytest.mark.parametrize("case", DOCUMENT["cases"], ids=lambda case: case["name"])
def test_every_case_keeps_the_fixtures_cells(case: dict) -> None:
    kept = _run(case)
    if case.get("kept", 0) is None:
        assert kept.tolist() == list(range(case["nObs"]))
        assert cell_set_digest(case["nObs"], None) == case["digest"]
        return
    if "kept" in case:
        assert kept.tolist() == case["kept"]
    else:
        assert kept.size == case["keptCount"]
        assert kept[:8].tolist() == case["keptHead"]
        assert kept[-8:].tolist() == case["keptTail"]
    assert cell_set_digest(case["nObs"], kept) == case["digest"]


def test_a_numpy_float_share_is_its_value_and_a_non_number_is_refused_as_such() -> None:
    # A float32 share is the double it widens to, exactly.
    assert count_from_fraction(np.float32(0.35), 1_000_000) == count_from_fraction(float(np.float32(0.35)), 1_000_000) == 350_000
    assert count_from_fraction(np.float64(0.1), 123_457) == 12_346
    for share in ("0.5", True, np.bool_(True), np.float32(1.5), float("nan")):
        _refused("subsample-share", lambda share=share: count_from_fraction(share, 10))


def test_the_session_encoding_is_the_fixtures() -> None:
    for item in DOCUMENT["encoding"]:
        if item["kept"] is None:
            assert decode_cell_set(b"", item["nObs"]) is None
            assert cell_set_digest(item["nObs"], None) == item["digest"]
            continue
        assert encode_cell_set(item["kept"]).hex() == item["bytesHex"]
        assert decode_cell_set(bytes.fromhex(item["bytesHex"]), item["nObs"]).tolist() == item["kept"]
        assert cell_set_digest(item["nObs"], item["kept"]) == item["digest"]


def test_an_anndata_is_read_by_column_and_key() -> None:
    rng = np.random.default_rng(0)
    n = 400
    adata = ad.AnnData(
        obs=pd.DataFrame({"cluster": pd.Categorical(rng.choice(["a", "b", "c"], n))}, index=[f"c{i}" for i in range(n)]),
        obsm={"X_umap": rng.normal(size=(n, 2)).astype(np.float32)},
    )
    by_name = cellucid.subsample_cells(adata, 50, method="stratified", groupby="cluster", seed=3)
    by_values = cellucid.subsample_cells(n, 50, method="stratified", groupby=adata.obs["cluster"].values, seed=3)
    assert by_name.tolist() == by_values.tolist()
    # A text column by name: its values, made categories in code-point order
    # (as the web app and R take a text column), a missing value in none.
    text = rng.choice(np.array(["b", "a", "C", "\u00e9"], dtype=object), n)
    text[::17] = None
    adata.obs["label"] = text
    by_text = cellucid.subsample_cells(adata, 60, method="stratified", groupby="label", seed=5, allocation="balanced")
    ordered = pd.Categorical(text, categories=sorted({value for value in text if value is not None}))
    assert by_text.tolist() == cellucid.subsample_cells(n, 60, method="stratified", groupby=ordered, seed=5, allocation="balanced").tolist()
    spatial = cellucid.subsample_cells(adata, fraction=0.2, method="spatial", basis="X_umap", seed=1, grid_size=6)
    assert spatial.size == 80
    # Values whose index names the cells are each its own cell's, in whatever order they stand, and hold every cell.
    turned = adata.obs["cluster"].iloc[::-1]
    umap = pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names).iloc[::-1]
    assert cellucid.subsample_cells(adata, 50, method="stratified", groupby=turned, seed=3).tolist() == by_name.tolist()
    assert cellucid.subsample_cells(adata, 80, method="spatial", basis=umap, seed=1, grid_size=6).tolist() == spatial.tolist()
    for wrong in ({"method": "stratified", "groupby": turned.iloc[1:]}, {"method": "spatial", "basis": umap.iloc[1:]}):
        _refused("subsample-values-names", lambda wrong=wrong: cellucid.subsample_cells(adata, 50, **wrong))
    assert spatial.tolist() == cellucid.subsample_cells(n, 80, method="spatial", basis=adata.obsm["X_umap"], seed=1, grid_size=6).tolist()


def test_uniform_and_blocks_are_nested() -> None:
    for method, extra in (("uniform", {}), ("blocks", {"block_size": 37})):
        previous: set[int] | None = None
        for k in (3, 40, 900, 4999):
            kept = set(cellucid.subsample_cells(5000, k, method=method, seed=11, **extra).tolist())
            if previous is not None:
                assert previous <= kept
            previous = kept


def _small() -> ad.AnnData:
    return ad.AnnData(obs=pd.DataFrame({"g": list("abca")}, index=list("wxyz")), obsm={"X_umap": np.zeros((4, 3), np.float32)})


@pytest.mark.parametrize(("code", "data", "n_cells", "options"), [
    ("subsample-positive-integer", 10, 0, {}),
    ("subsample-positive-integer", 10, "3", {}),
    ("subsample-uint32", 10, 3, {"seed": -1}),
    ("subsample-uint32", 10, 3, {"seed": 2**32}),
    ("subsample-share", 10, None, {"fraction": 0}),
    ("subsample-size-twice", 10, 3, {"fraction": 0.5}),
    ("subsample-size-missing", 10, None, {}),
    ("subsample-method-unknown", 10, 3, {"method": "random"}),
    ("subsample-spec-key-missing", 10, 3, {"method": "blocks"}),
    ("subsample-stratified-field", 10, 3, {"method": "stratified"}),
    ("subsample-spatial-embedding", 10, 3, {"method": "spatial"}),
    ("subsample-allocation-unknown", 4, 2, {"method": "stratified", "groupby": list("abca"), "allocation": "even"}),
    ("subsample-minimum-per-category", 4, 2, {"method": "stratified", "groupby": pd.Categorical(["a", "b", "c", "a"]), "min_per_group": 1}),
    ("subsample-values-length", 4, 2, {"method": "stratified", "groupby": list("abc")}),
    ("subsample-values-length", 4, 2, {"method": "spatial", "basis": np.zeros((3, 2))}),
    ("subsample-column-past-width", _small(), 2, {"method": "spatial", "basis": "X_umap", "columns": (0, 3)}),
    ("subsample-spatial-columns", _small(), 2, {"method": "spatial", "basis": "X_umap", "columns": (0, 1, 2, 0)}),
    ("subsample-spatial-columns", _small(), 2, {"method": "spatial", "basis": "X_umap", "columns": (-1, 0)}),
    ("subsample-grid-size", _small(), 2, {"method": "spatial", "basis": "X_umap", "columns": (0, 1, 2), "grid_size": 2**20}),
    ("subsample-data-type", "data.h5ad", 2, {}),
    ("subsample-data-type", 4, 2, {"method": "stratified", "groupby": "g"}),
    ("subsample-data-type", 4, 2, {"method": "spatial", "basis": "X_umap"}),
    ("subsample-no-such-field", _small(), 2, {"method": "stratified", "groupby": "group"}),
    ("subsample-no-such-embedding", _small(), 2, {"method": "spatial", "basis": "X_tsne"}),
], ids=lambda value: value if isinstance(value, str) else None)
def test_requests_outside_the_specification_are_refused(code: str, data: object, n_cells: object, options: dict) -> None:
    _refused(code, lambda: cellucid.subsample_cells(data, n_cells, **options))


def test_a_session_records_its_subsample_cells_as_the_web_app_writes_them() -> None:
    import base64

    from cellucid.session import _decode_cells

    kept = cellucid.subsample_cells(10_000, 1_234, method="blocks", seed=9, block_size=64)
    record = {
        "spec": {"method": "blocks", "nObs": 10_000, "k": 1_234, "seed": 9, "blockSize": 64},
        "kept": base64.b64encode(encode_cell_set(kept)).decode("ascii"),
        "digest": cell_set_digest(10_000, kept),
    }
    decoded = _decode_cells(record, 1_234)
    assert decoded["kept"].tolist() == kept.tolist()
    assert decoded["spec"]["blockSize"] == 64
    for code, changed, cells in (("session-cells-digest", {**record, "digest": "0" * 16}, 1_234),
                                 ("session-cells-count", record, 1_235), ("record-keys", {**record, "extra": 1}, 1_234)):
        with pytest.raises(cellucid.SessionFileError) as refused:
            _decode_cells(changed, cells)
        assert refused.value.code == code


def _round_trip_cases() -> list[dict]:
    """The fixture's cases a Cellucid-ready file can hold: every case listing
    its cells, and of ``spatial`` the ones whose coordinates an embedding holds
    (finite)."""
    cases = []
    for case in DOCUMENT["cases"]:
        if "kept" not in case or case["kept"] is None:
            continue
        if case["method"] == "spatial" and any(not isinstance(v, int | float) for v in case["coordinates"]):
            continue
        cases.append(case)
    return cases


@pytest.mark.parametrize("case", _round_trip_cases(), ids=lambda case: case["name"])
def test_an_object_read_from_a_file_in_priority_order_is_refused_until_restored(case: dict, tmp_path: Path) -> None:
    # The viewer opens the fixture's cells (original positions) from a file
    # prepare() wrote in priority order. anndata reads that file in its stored
    # order, where row r is not original position r: subsample_cells() refuses
    # it, as pull, subset and a session do, and after restore_original_order()
    # gives exactly the fixture's cells, the very cells (by name) the viewer opens.
    n = case["nObs"]
    names = [f"cell{i}" for i in range(n)]
    obs = pd.DataFrame(index=names)
    extra: dict = {}
    if case["method"] == "stratified":
        codes = np.asarray([-1 if code is None else code for code in case["codes"]])
        obs["group"] = pd.Categorical.from_codes(codes, categories=[f"c{i}" for i in range(case["nCategories"])])
        extra = {"groupby": "group", "allocation": case["allocation"], "min_per_group": case["minPerCategory"]}
    if case["method"] == "spatial":
        coordinates = np.asarray(case["coordinates"], dtype=np.float32).reshape(n, case["dimensions"])
        extra = {"basis": "X_space", "columns": tuple(range(case["dimensions"])), "grid_size": case["gridSize"]}
    else:
        coordinates = np.random.default_rng(n).normal(size=(n, 2)).astype(np.float32)
    if case["method"] == "blocks":
        extra = {"block_size": case["blockSize"]}
    adata = ad.AnnData(obs=obs, obsm={"X_space": coordinates})
    path = cellucid.prepare(tmp_path / "cells.zarr", data=adata, format="zarr", dataset_id="d", dataset_name="D", priority_seed=7)
    stored = ad.read_zarr(path)
    request = {"method": case["method"], "seed": case["seed"], **extra}
    if n > 1:
        assert not stored.obs_names.equals(adata.obs_names)
        _refused("cells-stored-order", lambda: cellucid.subsample_cells(stored, case["k"], **request))
    restored = cellucid.restore_original_order(stored)
    kept = cellucid.subsample_cells(restored, case["k"], **request)
    assert kept.tolist() == case["kept"]
    assert restored.obs_names[kept].tolist() == [names[i] for i in case["kept"]]
    # The same cells in the stored object, by the original position each row records.
    positions = stored.obs["cellucid_original_position"].to_numpy()
    assert sorted(positions[np.isin(stored.obs_names, restored.obs_names[kept])].tolist()) == case["kept"]


def test_a_record_that_no_longer_describes_the_cells_warns_and_takes_rows_as_positions(tmp_path: Path) -> None:
    rng = np.random.default_rng(1)
    adata = ad.AnnData(obsm={"X_umap": rng.normal(size=(200, 2)).astype(np.float32)})
    stored = ad.read_zarr(cellucid.prepare(tmp_path / "c.zarr", data=adata, format="zarr", dataset_id="d", dataset_name="D"))
    subset = stored[:150].copy()
    with pytest.warns(UserWarning) as said:
        kept = cellucid.subsample_cells(subset, 15, seed=3)
    assert [str(warning.message) for warning in said] == [stored_order_of(subset).notice]
    assert kept.tolist() == cellucid.subsample_cells(150, 15, seed=3).tolist()


@pytest.mark.parametrize("seed", [0, 7, 2**32 - 1])
def test_ranks_are_ordered_by_two_counting_passes_as_by_a_comparison_sort(seed: int) -> None:
    """The priority order (``CellPriority.of``, ``stored_order``, the blocks
    method) sorts ranks by two stable counting passes over their 16-bit halves
    (``_rank_argsort``): exactly the order a comparison sort gives, ranks never
    tying, for any positions."""
    from cellucid.subsample import _rank_argsort, _ranks

    rng = np.random.default_rng(seed % 1000)
    for positions in (
        np.arange(70_001, dtype=np.int64),
        np.sort(rng.choice(2**32 - 1, size=50_000, replace=False)).astype(np.int64),
        np.array([5], dtype=np.int64),
        np.array([], dtype=np.int64),
    ):
        ranks = _ranks(positions, seed)
        assert _rank_argsort(ranks).tolist() == np.argsort(ranks, kind="stable").tolist()
