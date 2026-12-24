"""``prepare(data=...)``: an AnnData or a MuData whole, and the Cellucid-ready MuData.

- ``data=adata`` writes byte for byte what the same components passed one by
  one write, and an explicit argument replaces one component;
- ``data=mdata`` writes a Cellucid-ready MuData (``.h5mu``, MuData Zarr folder
  and ``.zarr.zip``) that mudata reads back value for value, and that the web
  app's own reader (``cellucid/assets/js/data/anndata``, run with Node from the
  sibling checkout) reads as mudata does: the modalities, their genes and
  values (NaN where a modality did not measure a cell), the embeddings placed
  among the cells, the modality it opens on;
- every MuData Cellucid cannot show is refused before anything is written,
  with what to do;
- ``modality`` is a launch default, checked like the others;
- a session applies to a MuData as the viewer showed it;
- the R writer's MuData Zarr matches this one (``cross_writer_mudata.py``),
  once cellucid-r ships its fixture.

The written contract is §5 of
``docs/user_guide/python_package/c_data_preparation_api/09_cellucid_ready_anndata_specification.md``.
"""

from __future__ import annotations

import importlib.util
import json
import subprocess
import tomllib
import warnings
from pathlib import Path
from typing import Any, get_args

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import pytest
import zarr
from _mudata_maps import with_column_maps
from _prepare_notes import notes_logged
from _refusals import refused
from _repository_source import CHILD_PROCESS_FENCE
from _web_root import assert_shared_file, node_executable, sibling_dir, web_file
from scipy import sparse

import cellucid
from cellucid import RoundTripError, prepare, restore_original_order
from cellucid._anndata_files import AnnDataContents
from cellucid._launch_defaults import launch_defaults
from cellucid._source_arrays import placement_map
from cellucid.anndata_session._groupings import RENAMED_COLUMN_NOTE
from cellucid.data_mapping import DataMappingError
from cellucid.prepare_data._data import Note, NoteReason
from cellucid.prepare_data._inputs import ObsColors, held_obs_colors, written_obs_colors

REPOSITORY = Path(__file__).resolve().parents[1]


# =============================================================================
# AnnData
# =============================================================================

#: Scanpy's record of the graph, as ``sc.pp.neighbors(use_rep="X_pca")`` writes it.
SCANPY_RECORD = {
    "connectivities_key": "connectivities",
    "distances_key": "distances",
    "params": {"n_neighbors": 15, "method": "umap", "random_state": 0, "metric": "euclidean", "use_rep": "X_pca"},
}
#: The record ``prepare()`` writes of it: the key of the graph written, the params as they are, no distances.
WRITTEN_RECORD = {"connectivities_key": "connectivities", "params": SCANPY_RECORD["params"]}


def _adata() -> ad.AnnData:
    rng = np.random.default_rng(11)
    n = 30
    counts = sparse.random(n, 8, density=0.4, format="csr", random_state=2, dtype=np.float64)
    counts.data = np.floor(counts.data * 50) + 1
    graph = sparse.random(n, n, density=0.1, format="csr", random_state=4)
    graph = graph + graph.T
    graph.setdiag(0)
    graph.eliminate_zeros()
    adata = ad.AnnData(
        X=counts,
        obs=pd.DataFrame(
            {"cell_type": rng.choice(["T", "B"], n), "score": rng.normal(size=n)},
            index=[f"cell{i}" for i in range(n)],
        ),
        var=pd.DataFrame({"symbol": [f"S{i}" for i in range(8)]}, index=[f"G{i}" for i in range(8)]),
    )
    adata.obsm["X_umap"] = rng.normal(size=(n, 2))
    adata.obsm["X_pca"] = rng.normal(size=(n, 5))
    adata.obsm["velocity_umap"] = rng.normal(size=(n, 2))
    adata.obsm["protein_table"] = pd.DataFrame({"CD3": rng.normal(size=n)}, index=adata.obs_names)
    adata.obsp["connectivities"] = graph
    adata.obsp["distances"] = graph
    adata.uns["neighbors"] = {**SCANPY_RECORD, "params": dict(SCANPY_RECORD["params"])}
    adata.layers["counts"] = counts
    # Scanpy's colors of cell_type (its categories B, T).
    adata.uns["cell_type_colors"] = np.asarray(["#1f77b4", "#ff7f0e"], dtype=object)
    adata.uns["cellucid"] = {
        "id": "toy-anndata",
        "name": "Toy AnnData",
        "description": "Thirty cells.",
        "citation": {"text": "Doe 2026", "url": "https://example.org/doe"},
        "defaults": {"embedding2d": "X_umap", "latentKey": "X_pca", "obsKeys": np.asarray(["cell_type"], dtype=object)},
    }
    return adata


def _files(store: Path) -> dict[str, bytes]:
    return {
        path.relative_to(store).as_posix(): path.read_bytes()
        for path in sorted(store.rglob("*"))
        if path.is_file()
    }


@pytest.mark.parametrize("zarr_format", [2, 3])
def test_data_writes_what_the_same_components_write_byte_for_byte(tmp_path: Path, zarr_format: int) -> None:
    adata = _adata()
    from_data = prepare(tmp_path / "data.zarr", format="zarr", zarr_format=zarr_format, data=adata)
    by_hand = prepare(
        tmp_path / "hand.zarr",
        format="zarr",
        zarr_format=zarr_format,
        # A data frame of numbers whose column is named (not by its place) is a table, written as one.
        embeddings={"X_umap": adata.obsm["X_umap"], "X_pca": adata.obsm["X_pca"], "protein_table": adata.obsm["protein_table"]},
        vector_fields={"velocity": {"X_umap": adata.obsm["velocity_umap"]}},
        dataset_id="toy-anndata",
        dataset_name="Toy AnnData",
        dataset_description="Thirty cells.",
        citation_text="Doe 2026",
        citation_url="https://example.org/doe",
        obs=adata.obs,
        obs_colors={"cell_type": ["#1f77b4", "#ff7f0e"]},
        var=adata.var,
        gene_expression=adata.X,
        connectivities=adata.obsp["connectivities"],
        neighbors=adata.uns["neighbors"],
        embedding_defaults={"2d": "X_umap"},
        latent_key="X_pca",
        obs_keys=["cell_type"],
    )
    assert _files(from_data) == _files(by_hand)
    zipped_data = prepare(tmp_path / "data.zarr.zip", format="zarr.zip", data=adata)
    zipped_hand = prepare(tmp_path / "hand.zarr.zip", format="zarr.zip", data=ad.read_zarr(by_hand) if zarr_format == 2 else adata)
    assert zipped_data.read_bytes() == zipped_hand.read_bytes()


def test_data_writes_the_graph_the_viewer_opens_with_a_seurat_snn_without_its_diagonal(tmp_path: Path) -> None:
    """An AnnData converted from a Seurat object (SeuratDisk, sceasy) holds
    ``obsp['RNA_snn']`` (1 on its diagonal) and the directed ``RNA_nn``, no
    ``connectivities``: ``prepare()`` writes the graph the viewer's default
    rule opens with (``default_graph``), its diagonal left out."""
    adata = _adata()
    graph = adata.obsp["connectivities"].copy()
    del adata.obsp["connectivities"]
    del adata.obsp["distances"]
    snn = (graph + sparse.identity(adata.n_obs, format="csr")).tocsr()
    adata.obsp["RNA_snn"] = snn
    adata.obsp["RNA_nn"] = sparse.triu(graph, format="csr")
    written = restore_original_order(ad.read_h5ad(prepare(tmp_path / "data.h5ad", format="h5ad", data=adata)))
    assert list(written.obsp) == ["connectivities"]
    assert written.obsp["connectivities"].diagonal().sum() == 0
    assert (written.obsp["connectivities"] != graph.astype(np.float32)).nnz == 0


def test_data_takes_every_component_it_holds_and_leaves_out_what_a_cellucid_ready_anndata_has_none_of(
    tmp_path: Path,
) -> None:
    adata = _adata()
    written = restore_original_order(ad.read_h5ad(prepare(tmp_path / "data.h5ad", format="h5ad", data=adata)))
    assert sorted(written.obsm) == ["X_pca", "X_umap", "protein_table", "velocity_umap"]
    # The table of numbers is written as one: its column a field of the cells by its name.
    assert written.obsm["protein_table"].columns.tolist() == ["CD3"]
    assert list(written.obsp) == ["connectivities"]
    assert written.uns["neighbors"] == WRITTEN_RECORD
    assert list(written.layers) == []
    assert written.obs_names.tolist() == adata.obs_names.tolist()
    assert written.var_names.tolist() == adata.var_names.tolist()
    np.testing.assert_array_equal(written.X.toarray(), adata.X.toarray())
    assert written.uns["cellucid"]["defaults"]["latentKey"] == "X_pca"
    assert written.uns["cellucid"]["defaults"]["embedding2d"] == "X_umap"
    assert list(written.uns["cellucid"]["defaults"]["obsKeys"]) == ["cell_type"]
    assert written.uns["cellucid"]["citation"]["url"] == "https://example.org/doe"
    assert "outlierQuantiles" in written.uns["cellucid"]


def test_an_explicit_argument_replaces_one_component(tmp_path: Path) -> None:
    adata = _adata()
    written = ad.read_h5ad(
        prepare(
            tmp_path / "data.h5ad",
            format="h5ad",
            data=adata,
            embeddings={"X_pca": adata.obsm["X_pca"]},
            vector_fields={},
            embedding_defaults={"2d": ("X_pca", [1, 0])},
            gene_expression=adata.layers["counts"][:, :4],
            var=adata.var.iloc[:4],
            dataset_name="Renamed",
        )
    )
    assert list(written.obsm) == ["X_pca"]
    assert written.n_vars == 4
    assert written.uns["title"] == "Renamed"
    assert written.uns["cellucid"]["id"] == "toy-anndata"
    assert dict(written.uns["cellucid"]["defaults"]["embedding2d"])["key"] == "X_pca"


def _record(uns: Any) -> Any:
    """``uns['neighbors']`` as plain values (arrays as lists), None without one."""
    from cellucid.prepare_data._data import native

    return native(uns["neighbors"]) if "neighbors" in uns else None


def _noted(notes: Any) -> set[tuple[str, tuple[str, ...]]]:
    """What notes say, as data: each one's reason and the parts of ``data`` it names."""
    return {(note.reason, note.elements) for note in notes}


def _said(notes: Any, caplog: pytest.LogCaptureFixture) -> bool:
    """Whether ``prepare()`` logged each of ``notes`` (:mod:`_prepare_notes`)."""
    return set(notes) <= set(notes_logged(caplog))


#: The note reasons both packages give, by writer: shipped with this package, a copy in cellucid-r's ``inst/``.
NOTE_REASONS = Path(cellucid.__file__).parent / "prepare_note_reasons.json"


@pytest.mark.core
def test_the_note_reasons_prepare_gives_are_the_shared_list_of_this_writer() -> None:
    document = json.loads(NOTE_REASONS.read_text(encoding="utf-8"))
    assert document["schema"] == 1
    codes = [reason["code"] for reason in document["reasons"]]
    assert len(codes) == len(set(codes))
    assert all(reason["means"] and reason["writers"] and set(reason["writers"]) <= {"python", "r"} for reason in document["reasons"])
    # Every code prepare() can give is listed for it, and none is listed for it that it cannot give.
    assert set(get_args(NoteReason)) == {reason["code"] for reason in document["reasons"] if "python" in reason["writers"]}
    with pytest.raises(ValueError):
        Note("obs", "not-a-reason", (), "")  # type: ignore[arg-type]
    # A wheel holds only the package data listed.
    pyproject = tomllib.loads((Path(__file__).parents[1] / "pyproject.toml").read_text(encoding="utf-8"))
    assert NOTE_REASONS.name in pyproject["tool"]["setuptools"]["package-data"]["cellucid"]


@pytest.mark.core
def test_cellucid_r_holds_the_same_note_reasons() -> None:
    assert_shared_file("src/cellucid/prepare_note_reasons.json", "inst/prepare_note_reasons.json", repository="cellucid-r")


@pytest.mark.core
def test_data_keeps_scanpys_record_of_the_graph_it_writes_and_says_nothing_it_was_not_told(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """``uns['neighbors']``, the record Scanpy's graph tools and the viewer read
    the graph through, goes with the graph written: found by the graph it
    names (a keyed record too), its params as they are, no distances."""
    from cellucid.prepare_data._data import anndata_components

    def prepared(adata: ad.AnnData, name: str, **arguments: Any) -> ad.AnnData:
        return ad.read_h5ad(prepare(tmp_path / f"{name}.h5ad", format="h5ad", data=adata, **arguments))

    def written(adata: ad.AnnData, name: str, **arguments: Any) -> Any:
        return _record(prepared(adata, name, **arguments).uns)

    def noted(adata: ad.AnnData) -> Any:
        notes: list[Any] = []
        anndata_components(adata, notes)
        return [note for note in notes if note.component == "neighbors"]

    adata = _adata()
    # A keyed record (sc.pp.neighbors(key_added="small")) of a graph prepare() does not write is named, not written.
    adata.obsp["small_connectivities"] = adata.obsp["connectivities"]
    adata.uns["small"] = {"connectivities_key": "small_connectivities", "params": {"n_neighbors": 5}}
    kept = prepared(adata, "kept")
    assert _record(kept.uns) == WRITTEN_RECORD
    assert "small" not in kept.uns and list(kept.obsp) == ["connectivities"]
    notes = noted(adata)
    assert _noted(notes) == {("record-of-unwritten-graph", ("uns['small']",))}
    assert _said(notes, caplog)
    # The record of the graph written under another key is its record.
    keyed = _adata()
    keyed.uns["pca15"] = keyed.uns.pop("neighbors")
    assert written(keyed, "keyed") == WRITTEN_RECORD
    # An older Scanpy's record names no key and holds its params as arrays: kept as it is.
    older = _adata()
    older.uns["neighbors"] = {"params": {"method": np.asarray(["umap"], dtype=object), "n_neighbors": np.asarray([15])}}
    assert written(older, "older") == {"connectivities_key": "connectivities", "params": {"method": ["umap"], "n_neighbors": [15]}}
    # What no AnnData stores, and parts of no Scanpy record, are left out and named.
    odd = _adata()
    odd.uns["neighbors"] = {**SCANPY_RECORD, "rp_forest": {"x": object()}, "params": {**SCANPY_RECORD["params"], "seen": object()}}
    assert written(odd, "odd") == WRITTEN_RECORD
    notes = noted(odd)
    assert _noted(notes) == {
        ("no-stored-value", ("uns['neighbors']['params']['seen']",)),
        ("not-a-record-part", ("uns['neighbors']['rp_forest']",)),
    }
    assert _said(notes, caplog)
    # With no record, none is written: nothing says how the graph was made.
    bare = _adata()
    del bare.uns["neighbors"]
    assert written(bare, "bare") is None
    # A graph given in place of the data's goes without the data's record, or with its own.
    assert written(_adata(), "replaced", connectivities=adata.obsp["connectivities"]) is None
    record = {"params": {"use_rep": "X_umap", "n_neighbors": 3}}
    assert written(_adata(), "given", connectivities=adata.obsp["connectivities"], neighbors=record) == {
        "connectivities_key": "connectivities", **record
    }


def test_a_neighbors_record_given_is_checked(tmp_path: Path) -> None:
    adata = _adata()
    graph = adata.obsp["connectivities"]
    for arguments, code in [
        ({"neighbors": SCANPY_RECORD}, "argument-neighbors-without-graph"),
        ({"neighbors": ["params"], "connectivities": graph}, "argument-neighbors-record"),
        ({"neighbors": {"params": 15}, "connectivities": graph}, "argument-neighbors-params"),
        ({"neighbors": {"params": {"random_state": None}}, "connectivities": graph}, "argument-neighbors-unwritten"),
        ({"neighbors": {"rp_forest": {}}, "connectivities": graph}, "argument-neighbors-unwritten"),
    ]:
        with refused(code):
            prepare(
                tmp_path / "refused.h5ad", format="h5ad", dataset_id="t", dataset_name="T",
                embeddings={"X_umap": adata.obsm["X_umap"]}, **arguments,
            )
        assert not (tmp_path / "refused.h5ad").exists()


@pytest.mark.skipif(importlib.util.find_spec("scanpy") is None, reason="scanpy is not installed in this environment")
@pytest.mark.parametrize(("output", "zarr_format"), [("data.h5ad", None), ("data.zarr", 2), ("data.zarr", 3)])
def test_scanpys_graph_tools_run_on_a_prepared_file(tmp_path: Path, output: str, zarr_format: int | None) -> None:
    """A graph made by ``sc.pp.neighbors`` reaches Scanpy's readers of it in
    the prepared file: ``tl.umap``, ``tl.diffmap`` and ``Neighbors`` read it
    through its record. Without a record they find no graph, as in the
    source."""
    import scanpy as sc
    from round_trip_dump import cache_umap_kernels

    cache_umap_kernels()

    rng = np.random.default_rng(3)
    source = ad.AnnData(X=rng.poisson(1.0, (120, 30)).astype(np.float32))
    source.obsm["X_scvi"] = rng.normal(size=(120, 8)).astype(np.float32)
    sc.pp.neighbors(source, use_rep="X_scvi", n_neighbors=10, random_state=0)
    kind = output.split(".", 1)[1]

    def prepared(adata: ad.AnnData, name: str) -> ad.AnnData:
        path = prepare(tmp_path / name, format=kind, zarr_format=zarr_format, data=adata, dataset_id="g", dataset_name="G")
        return ad.read_h5ad(path) if kind == "h5ad" else ad.read_zarr(path)

    file = prepared(source, output)
    assert file.uns["neighbors"]["params"]["use_rep"] == "X_scvi"
    sc.tl.umap(file, random_state=0)
    sc.tl.diffmap(file)
    assert file.obsm["X_umap"].shape == (120, 2)
    assert file.obsm["X_diffmap"].shape[0] == 120
    assert sc.Neighbors(file).connectivities.shape == (120, 120)
    del source.uns["neighbors"]
    bare = prepared(source, f"bare.{kind}")
    assert "neighbors" not in bare.uns

    def refusal(run: Any, adata: ad.AnnData) -> str:
        with pytest.raises((KeyError, ValueError)) as refused:
            run(adata.copy())
        return f"{refused.type.__name__}: {refused.value}"

    for run in (sc.tl.umap, sc.tl.diffmap):
        assert refusal(run, bare) == refusal(run, source)
    # Neighbors finds no graph in either.
    assert sc.Neighbors(bare).connectivities is None
    assert sc.Neighbors(source).connectivities is None


def _colors(uns: Any) -> dict[str, list[str]]:
    return {key: list(value) for key, value in uns.items() if key.endswith("_colors")}


@pytest.mark.parametrize("output", ["data.h5ad", "data.zarr"])
def test_a_written_column_keeps_its_scanpy_colors(tmp_path: Path, output: str, caplog: pytest.LogCaptureFixture) -> None:
    """``uns['<column>_colors']`` of every obs column written goes with
    it (the viewer opens the column in them); colors that cannot color the
    written column are left out, saying why, and so are a column's not written."""
    adata = _adata()
    adata.obs["donor"] = pd.Categorical(["d1", "d2", "d3"] * 10)
    adata.obs["when"] = pd.Timestamp("2026-01-01")
    # Colors in pandas' own strings, as anndata reads a nullable-string-array; one with a missing value colors nothing.
    adata.uns["cell_type_colors"] = pd.array(adata.uns["cell_type_colors"], dtype="string")
    adata.obs["batch"] = pd.Categorical(["b1", "b2"] * 15)
    adata.uns["batch_colors"] = pd.array(["#000006", None], dtype="string")
    adata.uns["donor_colors"] = ["#000001"]  # fewer than its three categories
    adata.uns["score_colors"] = ["#000002"]  # a continuous column
    adata.uns["when_colors"] = ["#000003"]  # a column not written
    adata.obs["sample"] = pd.Categorical(["s1", "s2"] * 15)
    adata.uns["sample_colors"] = ["#000005", "blue"]  # a color the viewer does not read
    adata.uns["gone_colors"] = ["#000004"]  # no such column
    path = prepare(tmp_path / output, format=output.split(".", 1)[1], data=adata)
    written = ad.read_h5ad(path) if output.endswith(".h5ad") else ad.read_zarr(path)
    assert _colors(written.uns) == {"cell_type_colors": ["#1f77b4", "#ff7f0e"]}
    assert list(written.obs["cell_type"].cat.categories) == ["B", "T"]
    assert "when" not in written.obs
    # Why each is left out, judged against the columns as written: nothing of a column not written.
    held = ObsColors(colors=held_obs_colors(adata.uns, list(written.obs.columns)), explicit=False)
    _, _, notes = written_obs_colors(held, {column: written.obs[column].values for column in written.obs.columns})
    assert _noted(notes) == {
        ("too-few-colors", ("uns['donor_colors']",)),
        ("colors-not-categorical", ("uns['score_colors']",)),
        ("colors-not-text", ("uns['batch_colors']",)),
        ("color-not-hex", ("uns['sample_colors']",)),
    }
    assert _said(notes, caplog)


def test_obs_colors_replaces_the_colors_data_holds_and_is_checked(tmp_path: Path) -> None:
    adata = _adata()
    given = ad.read_h5ad(prepare(tmp_path / "given.h5ad", format="h5ad", data=adata, obs_colors={"cell_type": ["#f00", "#0000FF", "#00ff0080"]}))
    assert _colors(given.uns) == {"cell_type_colors": ["#f00", "#0000FF", "#00ff0080"]}
    none = ad.read_h5ad(prepare(tmp_path / "none.h5ad", format="h5ad", data=adata, obs_colors={}))
    assert _colors(none.uns) == {}
    # An explicit obs keeps the colors data holds for the columns it writes.
    kept = ad.read_h5ad(prepare(tmp_path / "kept.h5ad", format="h5ad", data=adata, obs=adata.obs[["cell_type"]]))
    assert _colors(kept.uns) == {"cell_type_colors": ["#1f77b4", "#ff7f0e"]}
    for colors, code in [
        ({"cell_type": ["#000000"]}, "argument-obs-colors-form"),
        ({"score": ["#000000"]}, "argument-obs-colors-form"),
        ({"nope": ["#000000"]}, "argument-obs-colors-column"),
        ({"cell_type": "#000000"}, "argument-obs-colors-list"),
        ({"cell_type": [1, 2]}, "argument-obs-colors-list"),
        # The viewer opens no palette holding a color that is not hex.
        ({"cell_type": ["red", "#00ff00"]}, "argument-obs-colors-form"),
        (["cell_type"], "argument-obs-colors"),
    ]:
        with refused(code):
            prepare(tmp_path / "refused.h5ad", format="h5ad", data=adata, obs_colors=colors)
        assert not (tmp_path / "refused.h5ad").exists()


def test_a_prepared_file_prepares_again_with_no_identity(tmp_path: Path) -> None:
    first = prepare(tmp_path / "first.h5ad", format="h5ad", data=_adata())
    again = ad.read_zarr(prepare(tmp_path / "again.zarr", format="zarr", data=ad.read_h5ad(first)))
    assert again.uns["cellucid"]["id"] == "toy-anndata"
    assert again.uns["cellucid"]["defaults"]["latentKey"] == "X_pca"


def test_an_identity_data_lacks_is_named(tmp_path: Path) -> None:
    adata = _adata()
    adata.uns.pop("cellucid")
    with refused("argument-identity-missing") as raised:
        prepare(tmp_path / "data.h5ad", format="h5ad", data=adata)
    assert str(raised.value) == "prepare() needs dataset_id: data's uns['cellucid'] has no 'id', so pass dataset_id=."
    assert list(tmp_path.iterdir()) == []


def test_without_data_the_identity_and_the_cells_are_required(tmp_path: Path) -> None:
    with refused("argument-cells-missing"):
        prepare(tmp_path / "data.h5ad", format="h5ad", dataset_id="x", dataset_name="X")
    with refused("argument-identity-missing"):
        prepare(tmp_path / "data.h5ad", format="h5ad", dataset_id="x", embeddings={"X_umap": np.zeros((2, 2))})


@pytest.mark.parametrize("data", [np.zeros((3, 3)), {"X": np.zeros((3, 3))}, "data.h5ad"])
def test_data_is_an_anndata_or_a_mudata(tmp_path: Path, data: Any) -> None:
    with refused("argument-data-type"):
        prepare(tmp_path / "data.h5ad", format="h5ad", data=data)


def test_an_anndata_is_not_written_as_h5mu_and_has_no_modality(tmp_path: Path) -> None:
    with refused("argument-format-data"):
        prepare(tmp_path / "data.h5mu", format="h5mu", data=_adata())
    with refused("argument-modality-one-space"):
        prepare(tmp_path / "data.h5ad", format="h5ad", data=_adata(), modality="rna")
    assert list(tmp_path.iterdir()) == []


# =============================================================================
# The modality launch default
# =============================================================================


def _contents(modalities: list[str] | None = None) -> AnnDataContents:
    one = AnnDataContents(
        n_obs=3,
        n_vars=2,
        obs_columns=frozenset(),
        var_columns=frozenset({"symbol"}),
        obsm={},
        obsp=frozenset(),
        layers=frozenset(),
        has_x=True,
        raw_var_columns=None,
    )
    return AnnDataContents(
        modalities=None if modalities is None else dict.fromkeys(modalities, one),
        n_obs=3,
        n_vars=2,
        obs_columns=frozenset(),
        var_columns=frozenset({"symbol"}),
        obsm={"X_umap": 2},
        obsp=frozenset(),
        layers=frozenset(),
        has_x=True,
        raw_var_columns=None,
    )


def _defaults(contents: AnnDataContents | None = None, **changes: Any) -> dict[str, Any]:
    arguments: dict[str, Any] = {
        "latent_key": None,
        "var_gene_id_column": None,
        "normalize_embeddings": None,
        "centroid_min_points": None,
        "obs_keys": None,
        "embedding_defaults": None,
        "knn_key": None,
        "expression_source": None,
        "vector_field_default": None,
    }
    arguments.update(changes)
    return launch_defaults(_contents() if contents is None else contents, **arguments)


def test_the_modality_default_names_one_of_the_modalities() -> None:
    multimodal = _contents(["rna", "prot"])
    assert _defaults(multimodal, modality="prot") == {"modality": "prot"}
    assert _defaults(multimodal) == {}
    with refused("argument-modality-unknown"):
        _defaults(multimodal, modality="atac")
    with refused("argument-modality-one-space"):
        _defaults(modality="rna")
    with refused("argument-text"):
        _defaults(multimodal, modality="  ")


def test_a_store_python_does_not_read_has_its_choices_checked_as_written() -> None:
    choices: dict[str, Any] = {
        "latent_key": "X_pca",
        "var_gene_id_column": "symbol",
        "normalize_embeddings": False,
        "centroid_min_points": 4,
        "obs_keys": ["cell_type"],
        "embedding_defaults": {"2d": ("X_pca", [3, 1])},
        "knn_key": "connectivities",
        "expression_source": "layer:counts",
        "vector_field_default": "velocity",
        "modality": "rna",
    }
    assert launch_defaults(None, **choices) == {
        "modality": "rna",
        "embedding2d": {"key": "X_pca", "columns": [3, 1]},
        "knn": "connectivities",
        "expression": "layers/counts",
        "geneIdColumn": "symbol",
        "latentKey": "X_pca",
        "vectorFieldDefault": "velocity",
        "obsKeys": ["cell_type"],
        "normalizeEmbeddings": False,
        "centroidMinPoints": 4,
    }
    for change, code in (
        ({"embedding_defaults": {"2d": ("X_pca", [1, 1])}}, "argument-embedding-defaults-columns"),
        ({"embedding_defaults": {"2d": ("X_pca", [0])}}, "argument-embedding-defaults-columns"),
        ({"expression_source": "counts"}, "argument-expression-source"),
        ({"obs_keys": ["a", "a"]}, "argument-obs-key-twice"),
        ({"centroid_min_points": 0}, "argument-positive-integer"),
        ({"modality": ""}, "argument-text"),
    ):
        with refused(code):
            launch_defaults(None, **{**choices, **change})


# =============================================================================
# MuData
# =============================================================================


def _mudata(*, prot_cells: int = 40, order: tuple[str, ...] = ("prot", "rna")) -> Any:
    rng = np.random.default_rng(5)
    n = 50
    names = [f"c{i:02d}" for i in range(n)]
    counts = sparse.random(n, 20, density=0.3, format="csr", random_state=3, dtype=np.float32)
    counts.data = np.floor(counts.data * 9) + 1
    graph = sparse.random(n, n, density=0.08, format="csr", random_state=6)
    graph = graph + graph.T
    graph.setdiag(0)
    graph.eliminate_zeros()
    rna = ad.AnnData(
        X=counts,
        obs=pd.DataFrame({"leiden": pd.Categorical(rng.choice(["0", "1", "2"], n))}, index=names),
        var=pd.DataFrame({"symbol": [f"SYM{i}" for i in range(20)]}, index=[f"ENSG{i:03d}" for i in range(20)]),
    )
    rna.obsm["X_umap"] = rng.normal(size=(n, 2))
    rna.obsm["X_pca"] = rng.normal(size=(n, 6))
    rna.obsp["connectivities"] = graph
    rna.uns["neighbors"] = {**SCANPY_RECORD, "params": {**SCANPY_RECORD["params"], "use_rep": "X_pca"}}
    measured = names[n - prot_cells :][::-1]
    prot = ad.AnnData(
        X=rng.normal(size=(prot_cells, 4)).astype(np.float32),
        obs=pd.DataFrame({"isotype_ratio": rng.random(prot_cells)}, index=measured),
        var=pd.DataFrame(index=["CD3", "CD4", "CD8", "CD19"]),
    )
    prot.obsm["X_umap"] = rng.normal(size=(prot_cells, 2))
    modalities = {"prot": prot, "rna": rna}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mdata = md.MuData({name: modalities[name] for name in order})
    mdata.obsm["X_wnn_umap"] = rng.normal(size=(n, 2))
    mdata.obs["sample"] = pd.Categorical(rng.choice(["s1", "s2"], n))
    # Scanpy's colors: the root's column in mdata.uns, a modality's in its own uns.
    mdata.uns["sample_colors"] = ["#aa0000", "#00aa00"]
    mdata.mod["rna"].uns["leiden_colors"] = ["#0000aa", "#00aaaa", "#aa00aa"]
    mdata.uns["cellucid"] = {"id": "toy-citeseq", "name": "Toy CITE-seq"}
    return mdata


MUDATA_OUTPUTS = [
    pytest.param("m.h5mu", "h5mu", None, id="h5mu"),
    pytest.param("m.zarr", "zarr", 2, id="zarr-v2"),
    pytest.param("m.zarr", "zarr", 3, id="zarr-v3"),
    pytest.param("m.zarr.zip", "zarr.zip", None, id="zarr-zip"),
]


def _read_mudata(path: Path) -> Any:
    """The written MuData in the order its cells were given (``restore_original_order``)."""
    return restore_original_order(_stored_mudata(path))


def _stored_mudata(path: Path) -> Any:
    """The written MuData as stored: its cells in priority order."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        if path.suffix == ".h5mu":
            return md.read_h5mu(path)
        if path.name.endswith(".zip"):
            return md.read_zarr(zarr.storage.ZipStore(path, mode="r"))
        return md.read_zarr(path)


def _write_mudata(tmp_path: Path, name: str, output_format: str, zarr_format: int | None, mdata: Any = None, **arguments: Any) -> Path:
    if zarr_format is not None:
        arguments["zarr_format"] = zarr_format
    return prepare(tmp_path / name, format=output_format, data=_mudata() if mdata is None else mdata, **arguments)


def _dense(matrix: Any) -> np.ndarray:
    return np.asarray(matrix.toarray() if sparse.issparse(matrix) else matrix)


@pytest.mark.parametrize(("name", "output_format", "zarr_format"), MUDATA_OUTPUTS)
def test_mudata_reads_back_every_modality_value_for_value(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None
) -> None:
    source = _mudata()
    back = _read_mudata(_write_mudata(tmp_path, name, output_format, zarr_format, source, modality="rna"))
    assert list(back.mod) == ["prot", "rna"]
    assert back.axis == 0
    assert back.obs_names.tolist() == source.obs_names.tolist()
    assert back.obs["sample"].tolist() == source.obs["sample"].tolist()
    np.testing.assert_array_equal(back.obsm["X_wnn_umap"], source.obsm["X_wnn_umap"].astype(np.float32))
    for modality in ("prot", "rna"):
        mine, theirs = back.mod[modality], source.mod[modality]
        assert mine.obs_names.tolist() == theirs.obs_names.tolist()
        assert mine.var_names.tolist() == theirs.var_names.tolist()
        np.testing.assert_array_equal(_dense(mine.X), _dense(theirs.X).astype(np.float32))
        np.testing.assert_array_equal(placement_map(back.obsmap[modality]), placement_map(source.obsmap[modality]))
        np.testing.assert_array_equal(back.varmap[modality], source.varmap[modality])
        for key in theirs.obsm:
            np.testing.assert_array_equal(mine.obsm[key], np.asarray(theirs.obsm[key], dtype=np.float32))
    assert back.mod["rna"].obs["leiden"].tolist() == source.mod["rna"].obs["leiden"].tolist()
    assert list(back.mod["rna"].obsp) == ["connectivities"]
    assert back.uns["cellucid"]["defaults"] == {"modality": "rna"}
    assert back.uns["title"] == "Toy CITE-seq"
    assert "cellucid" not in back.mod["rna"].uns


def _root(path: Path) -> Any:
    if path.suffix == ".h5mu":
        import h5py

        return h5py.File(path, "r")
    if path.name.endswith(".zip"):
        return zarr.open_group(zarr.storage.ZipStore(path, mode="r"), mode="r")
    return zarr.open_group(str(path), mode="r")


@pytest.mark.parametrize(("name", "output_format", "zarr_format"), MUDATA_OUTPUTS)
def test_each_modality_is_a_cellucid_ready_anndata_under_a_mudata_root(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None
) -> None:
    path = _write_mudata(tmp_path, name, output_format, zarr_format)
    root = _root(path)
    assert root.attrs["encoding-type"] == "MuData"
    assert root.attrs["encoding-version"] == "0.1.0"
    assert int(root.attrs["axis"]) == 0
    assert [str(item) for item in root["mod"].attrs["mod-order"]] == ["prot", "rna"]
    assert sorted(root.keys()) == ["mod", "obs", "obsm", "obsmap", "obsp", "uns", "var", "varm", "varmap", "varp"]
    for modality in ("prot", "rna"):
        group = root["mod"][modality]
        assert group.attrs["encoding-type"] == "anndata"
        # A modality's uns holds Scanpy's colors of its own columns and the record of its graph, nothing else.
        assert sorted(group["uns"].keys()) == ([] if modality == "prot" else ["leiden_colors", "neighbors"])
        assert root["obsmap"][modality].dtype == np.uint32
    assert root["mod"]["rna"]["X"].attrs["encoding-type"] == "csc_matrix"
    assert root["mod"]["prot"]["X"].dtype == np.float32
    # mudata's masks, which cells each modality measured, as it keeps them.
    assert root["obsm"]["prot"].dtype == bool
    assert root["obsm"]["prot"].shape == (50, 1)
    if output_format == "h5mu":
        assert path.read_bytes()[:6] == b"MuData"
        assert path.read_bytes()[512:520] == b"\x89HDF\r\n\x1a\n"
        root.close()
    # Scanpy's colors go with the columns they color, as mudata reads them.
    written = _stored_mudata(path)
    assert _colors(written.uns) == {"sample_colors": ["#aa0000", "#00aa00"]}
    assert _colors(written.mod["rna"].uns) == {"leiden_colors": ["#0000aa", "#00aaaa", "#aa00aa"]}
    assert _colors(written.mod["prot"].uns) == {}
    assert _record(written.mod["rna"].uns) == WRITTEN_RECORD
    assert _record(written.uns) is None


@pytest.mark.parametrize(("name", "output_format", "zarr_format"), MUDATA_OUTPUTS[:2])
def test_a_mudatas_shared_graph_keeps_its_record(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None
) -> None:
    mdata = _mudata()
    mdata.obsp["connectivities"] = mdata.mod["rna"].obsp["connectivities"]
    mdata.uns["neighbors"] = {"connectivities_key": "connectivities", "params": {"use_rep": "X_wnn_umap", "n_neighbors": 7}}
    written = _stored_mudata(_write_mudata(tmp_path, name, output_format, zarr_format, mdata))
    assert _record(written.uns) == {"connectivities_key": "connectivities", "params": {"use_rep": "X_wnn_umap", "n_neighbors": 7}}
    assert _record(written.mod["rna"].uns) == WRITTEN_RECORD


def test_obs_colors_names_a_modality_column_by_its_viewer_name(tmp_path: Path) -> None:
    path = _write_mudata(tmp_path, "m.zarr", "zarr", 2, obs_colors={"rna:leiden": ["#111", "#222", "#333"]})
    written = _stored_mudata(path)
    assert _colors(written.uns) == {}
    assert _colors(written.mod["rna"].uns) == {"leiden_colors": ["#111", "#222", "#333"]}
    # One modality written as an AnnData: the root's columns and its own, by the names they are written under.
    one = ad.read_h5ad(_write_mudata(tmp_path, "one.h5ad", "h5ad", None, modalities=["rna"], obs_colors={"leiden": ["#111", "#222", "#333"]}))
    assert _colors(one.uns) == {"leiden_colors": ["#111", "#222", "#333"]}


def test_columns_mudata_copied_to_the_root_are_not_written_twice(tmp_path: Path) -> None:
    mdata = _mudata()
    mdata.obs["rna:leiden"] = mdata.mod["rna"].obs["leiden"].reindex(mdata.obs_names).values
    mdata.obsm["rna:X_umap"] = mdata.mod["rna"].obsm["X_umap"]
    back = _read_mudata(prepare(tmp_path / "m.h5mu", format="h5mu", data=mdata))
    assert "rna:leiden" not in back.obs.columns or back.obs["rna:leiden"].tolist() == mdata.mod["rna"].obs["leiden"].tolist()
    root = _root(tmp_path / "m.h5mu")
    assert "rna:leiden" not in root["obs"].attrs["column-order"]
    assert "rna:X_umap" not in root["obsm"]
    root.close()
    mdata.obs["batch:id"] = "x"
    with refused("argument-key-path"):
        prepare(tmp_path / "again.h5mu", format="h5mu", data=mdata)


@pytest.mark.parametrize("maps", ["numbers", "columns"])
def test_a_modality_that_measured_fewer_cells_is_placed_by_obsmap(tmp_path: Path, maps: str) -> None:
    """The object's maps in either form mudata gives them (:mod:`_mudata_maps`)."""
    mdata = _mudata(prot_cells=10)
    if maps == "columns":
        with_column_maps(mdata)
    back = _read_mudata(prepare(tmp_path / "m.zarr", format="zarr", data=mdata))
    obsmap = placement_map(back.obsmap["prot"])
    assert int((obsmap == 0).sum()) == 40
    measured = back.obs_names[obsmap > 0]
    rows = obsmap[obsmap > 0] - 1
    assert back.mod["prot"].obs_names[rows].tolist() == measured.tolist()
    # One modality alone, as an AnnData of the MuData's cells.
    alone = prepare(tmp_path / "rna.h5ad", format="h5ad", data=mdata, modalities=["rna"])
    own = restore_original_order(ad.read_h5ad(alone))
    assert own.obs_names.tolist() == mdata.obs_names.tolist()
    np.testing.assert_array_equal(_dense(own.X), _dense(mdata.mod["rna"][mdata.obs_names].X))


def test_a_first_modality_that_is_not_gene_expression_is_kept_first_and_opened_by_the_viewer_rule(
    tmp_path: Path,
) -> None:
    from cellucid.data_mapping import default_modality

    mdata = _mudata(order=("prot", "rna"))
    path = prepare(tmp_path / "m.h5mu", format="h5mu", data=mdata, var_gene_id_column="symbol")
    back = _read_mudata(path)
    assert list(back.mod) == ["prot", "rna"]
    assert default_modality(list(back.mod)) == "rna"
    # The gene column is checked on the modality the viewer opens on.
    assert back.uns["cellucid"]["defaults"]["geneIdColumn"] == "symbol"
    with refused("argument-gene-column"):
        prepare(tmp_path / "prot.h5mu", format="h5mu", data=mdata, modality="prot", var_gene_id_column="symbol")


def test_a_mudata_gene_name_column_is_checked_as_an_anndata_one_is(tmp_path: Path) -> None:
    """A float column cannot name genes, in a MuData's opened modality as in an AnnData."""
    mdata = _mudata()
    mdata.mod["rna"].var["score"] = np.linspace(0, 1, mdata.mod["rna"].n_vars)
    with refused("argument-gene-column-unusable"):
        prepare(tmp_path / "m.h5mu", format="h5mu", data=mdata, var_gene_id_column="score")
    assert not (tmp_path / "m.h5mu").exists()


def test_a_modality_embedding_and_latent_space_can_be_launch_defaults(tmp_path: Path) -> None:
    mdata = _mudata()
    back = _read_mudata(
        prepare(
            tmp_path / "m.h5mu",
            format="h5mu",
            data=mdata,
            embedding_defaults={"2d": "rna:X_umap"},
            latent_key="rna:X_pca",
        )
    )
    defaults = back.uns["cellucid"]["defaults"]
    assert defaults["embedding2d"] == "rna:X_umap"
    assert defaults["latentKey"] == "rna:X_pca"
    assert "outlierQuantiles" in back.uns["cellucid"]
    # A modality that did not measure every cell: its NaN rows are cells the
    # latent space does not place, which get no quantile.
    partial = _read_mudata(prepare(tmp_path / "p.h5mu", format="h5mu", data=mdata, latent_key="prot:X_umap"))
    measured = placement_map(mdata.obsmap["prot"]) > 0
    assert not measured.all()
    for quantiles in partial.uns["cellucid"]["outlierQuantiles"]["fields"].values():
        assert np.isnan(np.asarray(quantiles)[~measured]).all()
        assert not np.isnan(np.asarray(quantiles)[measured]).all()


def test_a_mudatas_table_of_the_cells_is_written_as_a_data_frame(tmp_path: Path) -> None:
    # A fate table of the shared cells (named columns of numbers) is written as anndata keeps a data frame in obsm.
    mdata = _mudata()
    mdata.obsm["palantir_fate_probabilities"] = pd.DataFrame(
        {"Alpha": np.linspace(0, 1, mdata.n_obs), "Beta": np.linspace(1, 0, mdata.n_obs)}, index=mdata.obs_names,
    )
    # One of numbered clusters is a table by the root's record of computed results.
    numbered = ["obsm/fates_by_cluster"]
    mdata.obsm["fates_by_cluster"] = pd.DataFrame({"1": np.zeros(mdata.n_obs), "2": np.ones(mdata.n_obs)}, index=mdata.obs_names)
    result = {"id": "a" * 64, "code": "", "method": "palantir", "recipe": {}, "keys": numbered, "tables": numbered, "follows": []}
    mdata.uns["cellucid"] = {**mdata.uns.get("cellucid", {}), "computed": json.dumps([result])}
    path = prepare(tmp_path / "m.zarr", format="zarr", data=mdata)
    stored = _stored_mudata(path)
    table = stored.obsm["palantir_fate_probabilities"]
    assert isinstance(table, pd.DataFrame) and table.index.equals(stored.obs_names)
    assert table.columns.tolist() == ["Alpha", "Beta"] and table.dtypes.tolist() == [np.float32, np.float32]
    assert stored.obsm["fates_by_cluster"].columns.tolist() == ["1", "2"]
    back = _read_mudata(path)
    assert back.obsm["palantir_fate_probabilities"]["Beta"].tolist() == np.linspace(1, 0, mdata.n_obs).astype(np.float32).tolist()
    with refused("argument-latent-key"):
        prepare(tmp_path / "l.zarr", format="zarr", data=mdata, latent_key="palantir_fate_probabilities")


def _axis_one(mdata: Any) -> Any:
    rng = np.random.default_rng(1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        shared = md.MuData(
            {
                "a": ad.AnnData(rng.normal(size=(3, 2)), var=pd.DataFrame(index=["f1", "f2"])),
                "b": ad.AnnData(rng.normal(size=(4, 2)), var=pd.DataFrame(index=["f1", "f2"])),
            },
            axis=1,
        )
    return shared


def _empty_modality(mdata: Any) -> Any:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return md.MuData({"rna": mdata.mod["rna"], "atac": ad.AnnData(np.zeros((50, 0), dtype=np.float32), obs=pd.DataFrame(index=mdata.mod["rna"].obs_names))})


def _repeated_cells(mdata: Any) -> Any:
    rna = mdata.mod["rna"].copy()
    rna.obs_names = ["same"] * 2 + rna.obs_names[2:].tolist()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return md.MuData({"rna": rna})


def _no_x(mdata: Any) -> Any:
    mdata.mod["prot"].X = None
    return mdata


def _no_embedding(mdata: Any) -> Any:
    for key in list(mdata.obsm):
        del mdata.obsm[key]
    for name in mdata.mod:
        for key in list(mdata.mod[name].obsm):
            del mdata.mod[name].obsm[key]
    return mdata


@pytest.mark.parametrize(
    ("change", "output_format", "code"),
    [
        pytest.param(_axis_one, "h5mu", "argument-mudata-axis", id="axis-1"),
        pytest.param(_empty_modality, "h5mu", "argument-modality-empty", id="empty-modality"),
        pytest.param(_repeated_cells, "h5mu", "argument-modality-names-twice", id="repeated-cell-names"),
        pytest.param(_no_x, "h5mu", "argument-modality-expression", id="no-x"),
        pytest.param(lambda m: m, "h5ad", "argument-format-data", id="h5ad"),
    ],
)
def test_a_mudata_cellucid_cannot_show_is_refused_with_what_to_do(
    tmp_path: Path, change: Any, output_format: str, code: str
) -> None:
    mdata = change(_mudata())
    name = "m.h5ad" if output_format == "h5ad" else "m.h5mu"
    with refused(code):
        prepare(tmp_path / name, format=output_format, data=mdata)
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("argument", ["gene_expression", "var", "gene_identifiers"])
def test_genes_of_one_matrix_are_refused_with_a_mudata(tmp_path: Path, argument: str) -> None:
    value: Any = {"gene_expression": np.zeros((50, 2)), "var": pd.DataFrame(index=["a", "b"]), "gene_identifiers": ["a"]}[argument]
    with refused("argument-genes-several-modalities"):
        prepare(tmp_path / "m.h5mu", format="h5mu", data=_mudata(), **{argument: value})


def test_an_unknown_modality_is_refused(tmp_path: Path) -> None:
    with refused("argument-modality-unknown"):
        prepare(tmp_path / "m.h5mu", format="h5mu", data=_mudata(), modality="atac")


def test_zarr_format_is_refused_with_h5mu(tmp_path: Path) -> None:
    with refused("argument-zarr-format-unused"):
        prepare(tmp_path / "m.h5mu", format="h5mu", zarr_format=2, data=_mudata())


# =============================================================================
# The web app reads what prepare() wrote
# =============================================================================

_WEB_READ = r"""
const [web, target, obsmKeysJson, obsKeysJson] = process.argv.slice(1);
const { readFileSync, readdirSync, statSync } = await import('node:fs');
const path = await import('node:path');
const { pathToFileURL } = await import('node:url');
const load = rel => import(pathToFileURL(path.join(web, rel)).href);
const { openDatasetStore } = await load('assets/js/data/anndata/open.js');
const { AnnDataReader } = await load('assets/js/data/anndata/reader.js');
console.log = () => {};
const name = path.basename(target);
let source;
if (statSync(target).isDirectory()) {
  const files = new Map();
  const walk = dir => {
    for (const entry of readdirSync(dir)) {
      const full = path.join(dir, entry);
      if (statSync(full).isDirectory()) walk(full);
      else files.set(path.relative(target, full).split(path.sep).join('/'), new File([readFileSync(full)], entry));
    }
  };
  walk(target);
  source = { files, rootName: name };
} else {
  source = { file: new File([readFileSync(target)], name) };
}
const opened = await openDatasetStore({ source }, { decodedChunkCacheBytes: 64 << 20 });
const reader = new AnnDataReader();
await reader.open(opened.root, { format: opened.readerFormat, name: opened.name, decodedChunkBytes: 64 << 20, link: opened.link });
const probe = await reader.probeMapping();
const nan = v => (Number.isNaN(v) ? null : v);
const out = { format: opened.format, nObs: reader.nObs, defaultModality: probe.defaultModality ?? null, modalities: {}, obsm: {}, obs: {} };
for (const item of probe.modalities ?? []) {
  const { index } = await reader.readVarNames(`mod/${item.name}`, null);
  const columns = await reader.getMatrixColumns(`mod/${item.name}/X`, index.map((_, i) => i));
  out.modalities[item.name] = { nCells: item.nCells, varNames: Array.from(index, String), X: columns.map(column => Array.from(column, nan)) };
}
for (const key of JSON.parse(obsmKeysJson)) out.obsm[key] = Array.from(await reader.readObsmColumns(key, [0, 1]), nan);
for (const key of JSON.parse(obsKeysJson)) {
  const field = await reader.getObsField(key);
  out.obs[key] = field.dtype === 'categorical'
    ? { categories: Array.from(field.categories, String), codes: Array.from(field.codes) }
    : { values: Array.from(field.values, nan) };
}
reader.close();
process.stdout.write(JSON.stringify(out));
"""


def _web_reader() -> tuple[str, Path]:
    node = node_executable("the web reader")
    return node, web_file("assets/js/data/anndata/open.js").parents[4]


def _placed(values: np.ndarray, obsmap: np.ndarray) -> np.ndarray:
    placed = np.full((len(obsmap), *values.shape[1:]), np.nan, dtype=np.float64)
    present = obsmap > 0
    placed[present] = values[obsmap[present].astype(np.int64) - 1]
    return placed


def _web_read(path: Path, obsm: list[str], obs: list[str]) -> dict[str, Any]:
    node, web_root = _web_reader()
    completed = subprocess.run(
        [node, "--input-type=module", "-e", _WEB_READ, str(web_root), str(path), json.dumps(obsm), json.dumps(obs)],
        capture_output=True,
        text=True,
        check=False,
        timeout=CHILD_PROCESS_FENCE,
    )
    assert completed.returncode == 0, completed.stderr
    return dict(json.loads(completed.stdout))


@pytest.mark.parametrize("kind", ["anndata", "mudata"])
def test_data_holding_no_embedding_is_written_and_the_web_app_opens_it(tmp_path: Path, caplog: pytest.LogCaptureFixture, kind: str) -> None:
    """A count matrix with its cells and genes and nothing to draw: written
    with an empty obsm, said so, and opened by the web app's reader."""
    data = _no_embedding(_mudata()) if kind == "mudata" else _adata()
    if kind == "anndata":
        for key in list(data.obsm):
            del data.obsm[key]
        del data.uns["cellucid"]["defaults"]
    path = prepare(tmp_path / ("m.h5mu" if kind == "mudata" else "a.zarr"), format="h5mu" if kind == "mudata" else "zarr", data=data, dataset_id="bare", dataset_name="Bare")
    assert ("no-embedding", ()) in _noted(notes_logged(caplog))
    if kind == "mudata":
        written = _stored_mudata(path)
        assert set(written.obsm) == set(written.mod)  # mudata's masks of measured cells only
        assert all(dict(written.mod[name].obsm) == {} for name in written.mod)
    else:
        written = ad.read_zarr(path)
        assert dict(written.obsm) == {}
        np.testing.assert_array_equal(restore_original_order(written).X.toarray(), data.X.toarray().astype(np.float32))
    assert "defaults" not in written.uns["cellucid"]
    read = _web_read(path, [], [])
    assert read["nObs"] == data.n_obs
    assert read["obsm"] == {}


@pytest.mark.parametrize(("name", "output_format", "zarr_format"), MUDATA_OUTPUTS)
def test_the_web_app_reads_the_prepared_mudata_as_mudata_does(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None
) -> None:
    path = _write_mudata(tmp_path, name, output_format, zarr_format)
    # Opened whole, the web app reads the cells as stored (priority order).
    source = _stored_mudata(path)
    read = _web_read(path, ["X_wnn_umap", "rna:X_umap", "prot:X_umap"], ["sample", "rna:leiden", "prot:isotype_ratio"])
    assert read["format"] == ("h5mu" if output_format == "h5mu" else "mudata-zarr")
    assert read["nObs"] == source.n_obs
    assert read["defaultModality"] == "rna"
    assert list(read["modalities"]) == ["prot", "rna"]
    for modality in ("prot", "rna"):
        item = read["modalities"][modality]
        own = source.mod[modality]
        obsmap = placement_map(source.obsmap[modality])
        assert item["nCells"] == own.n_obs
        assert item["varNames"] == own.var_names.tolist()
        expected = _placed(_dense(own.X).astype(np.float32), obsmap)
        got = np.asarray([[np.nan if v is None else v for v in column] for column in item["X"]], dtype=np.float64).T
        np.testing.assert_array_equal(got, expected)
    for key, expected in (
        ("X_wnn_umap", np.asarray(source.obsm["X_wnn_umap"], dtype=np.float64)),
        ("rna:X_umap", _placed(np.asarray(source.mod["rna"].obsm["X_umap"]), placement_map(source.obsmap["rna"]))),
        ("prot:X_umap", _placed(np.asarray(source.mod["prot"].obsm["X_umap"]), placement_map(source.obsmap["prot"]))),
    ):
        got = np.asarray([np.nan if v is None else v for v in read["obsm"][key]], dtype=np.float64)
        np.testing.assert_array_equal(got, expected.reshape(-1).astype(np.float32).astype(np.float64))
    assert read["obs"]["sample"]["categories"] == source.obs["sample"].cat.categories.tolist()
    leiden = source.mod["rna"].obs["leiden"]
    rows = placement_map(source.obsmap["rna"]) - 1
    assert [read["obs"]["rna:leiden"]["categories"][code] for code in read["obs"]["rna:leiden"]["codes"]] == leiden.iloc[rows].astype(str).tolist()
    ratio = _placed(source.mod["prot"].obs["isotype_ratio"].to_numpy()[:, None], placement_map(source.obsmap["prot"])).ravel()
    got_ratio = np.asarray([np.nan if v is None else v for v in read["obs"]["prot:isotype_ratio"]["values"]], dtype=np.float64)
    np.testing.assert_array_equal(got_ratio, ratio.astype(np.float32).astype(np.float64))


# =============================================================================
# A session applies to a MuData
# =============================================================================


def _session_mudata() -> Any:
    rna = ad.AnnData(
        X=np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype=np.float32),
        obs=pd.DataFrame(index=["c0", "c1"]),
        var=pd.DataFrame(index=["G1", "G2", "G3"]),
    )
    rna.obsm["X_umap"] = np.array([[0.0, 1.0], [1.0, 0.0]])
    prot = ad.AnnData(
        X=np.array([[7.0, 8.0]], dtype=np.float32),
        obs=pd.DataFrame(index=["c1"]),
        var=pd.DataFrame(index=["CD3", "CD4"]),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return md.MuData({"rna": rna, "prot": prot})


def _session_mapping(**changes: Any) -> dict[str, Any]:
    mapping: dict[str, Any] = {
        "kind": "anndata",
        "embeddings": {
            "enabled": [{"key": "rna:X_umap", "columns": [0, 1]}],
            "defaults": {"1d": None, "2d": {"key": "rna:X_umap", "columns": [0, 1]}, "3d": None},
        },
        "knn": None,
        "modality": "rna",
        "geneNames": "index",
        "expression": "X",
        "log1p": {},
        "highlyVariable": None,
        "latent": None,
        "vectorFields": [],
    }
    mapping.update(changes)
    return mapping


def _session_file(directory: Path, mapping: dict[str, Any], *, var_count: int,
                  fields: list[dict[str, Any]] | None = None, **state: Any) -> Path:
    import _session_files as files

    from cellucid.anndata_session._apply import cell_order_digest
    from cellucid.anndata_session._mudata import MuDataSessionView

    # The digest of what the viewer showed: the modality's embedding placed among the cells.
    shown = np.asarray(MuDataSessionView(_session_mudata(), "rna").obsm["rna:X_umap"])[:, [0, 1]]
    return files.session_file(
        directory / "mudata.cellucid-session",
        fingerprint_record={
            "datasetId": "exact",
            "name": None,
            "cellCount": 2,
            "varCount": var_count,
            "cellOrder": {"embedding": {"key": "rna:X_umap", "columns": [0, 1]}, "dimension": 2, "digest": cell_order_digest(shown)},
            "dataMapping": mapping,
        },
        histories=[{"id": "t1", "name": "Main", "root": files.state(
            **{"mapping": mapping, "field_overlays": files.overlays(user_fields=fields), **state},
        )}],
    )


@pytest.mark.parametrize("maps", ["numbers", "columns"])
def test_a_session_applies_to_a_mudata_as_the_viewer_showed_it(tmp_path: Path, maps: str) -> None:
    import json

    import _session_files as files

    from cellucid import apply_cellucid_session_to_anndata

    mdata = _session_mudata()
    if maps == "columns":
        with_column_maps(mdata)
    mdata.obs["sample"] = pd.Categorical(["a", "b"])
    labels = files.overlays(
        renamed_fields=[{"source": "obs", "key": "sample", "name": "donor"},
                        {"source": "obs", "key": "rna:leiden", "name": "cluster"}],
        renamed_categories=[{"source": "obs", "field": "sample", "category": "b", "name": "B"}],
        user_fields=[files.user_copy("alias_1", "copied", "var", "G2"),
                     files.user_category("cat_1", "status", ["low", "high"], [1, 0])],
    )
    mdata.mod["rna"].obs["leiden"] = pd.Categorical(["0", "1"])
    path = _session_file(
        tmp_path, _session_mapping(), var_count=3, field_overlays=labels,
        highlights=files.highlights(files.page("page_1", "One", files.group("highlight_1", "A", [1]))),
    )
    plan = apply_cellucid_session_to_anndata(mdata, path)
    rows = {(row.kind, row.name): (row.status, row.note) for row in plan.rows}
    assert rows[("column-renamed", "donor")] == ("write", RENAMED_COLUMN_NOTE)
    assert rows[("column-renamed", "rna:cluster")] == ("write", RENAMED_COLUMN_NOTE)
    report = plan.apply()
    assert report.adata is mdata and report.applied
    assert mdata.obs["copied"].tolist() == [2.0, 5.0]
    assert mdata.obs["status"].tolist() == ["high", "low"]
    assert mdata.obs["cellucid_highlight__One__A"].tolist() == [False, True]
    assert mdata.obs["donor"].tolist() == ["a", "B"]
    assert "sample" not in mdata.obs.columns
    assert list(mdata.mod["rna"].obs.columns)[-1] == "cluster" and "leiden" not in mdata.mod["rna"].obs.columns
    assert [(entry.kind, entry.to) for entry in report.provenance.renamed] == [("column", "donor"), ("column", "rna:cluster"), ("category", "B")]
    assert json.loads(mdata.uns["cellucid"]["history_applied"])[0]["step"] == "s0"
    assert list(mdata.mod) == ["rna", "prot"]


def test_a_gene_sets_var_column_goes_to_the_modality_the_mapping_reads(tmp_path: Path) -> None:
    from cellucid import apply_cellucid_session_to_anndata

    mdata = _session_mudata()
    global_var = list(mdata.var.columns)
    sets = {"sets": [{"name": "Markers", "description": "", "genes": ["G1", "G3"]}]}
    path = _session_file(tmp_path, _session_mapping(), var_count=3, gene_sets=sets)
    report = apply_cellucid_session_to_anndata(mdata, path, dry_run=False)
    assert [row.status for row in report.plan.rows if row.kind == "gene-set"] == ["write"]
    column = mdata.mod["rna"].var["cellucid_gene_set__Markers"]
    assert column.dtype == bool and column.tolist() == [True, False, True]
    assert "cellucid_gene_set__Markers" not in mdata.mod["prot"].var.columns
    assert list(mdata.var.columns) == global_var
    assert mdata.uns["cellucid"]["gene_sets"]["Markers"]["genes"] == ["G1", "G3"]
    # The column reads back from .h5mu as written.
    mdata.write(tmp_path / "applied.h5mu")
    read = md.read_h5mu(tmp_path / "applied.h5mu")
    assert read.mod["rna"].var["cellucid_gene_set__Markers"].tolist() == [True, False, True]


@pytest.mark.parametrize(
    ("mapping", "var_count", "code", "error"),
    [
        pytest.param(_session_mapping(modality="atac"), 3, "mapping-modality-unknown", DataMappingError, id="unknown-modality"),
        pytest.param({key: value for key, value in _session_mapping().items() if key != "modality"}, 3, "mapping-modality-missing", DataMappingError, id="no-modality"),
        pytest.param(_session_mapping(modality="prot"), 3, "apply-other-gene-count", RoundTripError, id="gene-count-of-the-modality"),
    ],
)
def test_a_session_that_does_not_match_the_mudata_is_refused(
    tmp_path: Path, mapping: dict[str, Any], var_count: int, code: str, error: type[Exception]
) -> None:
    from cellucid import apply_cellucid_session_to_anndata

    path = _session_file(tmp_path, mapping, var_count=var_count)
    with refused(code, error):
        apply_cellucid_session_to_anndata(_session_mudata(), path)


# =============================================================================
# The R writer's MuData Zarr
# =============================================================================


def test_the_cross_writer_harness_matches_a_store_with_itself(tmp_path: Path) -> None:
    import cross_writer_mudata as harness

    mdata = _mudata(prot_cells=12)
    spec = {
        "arguments": {"dataset_id": "cross", "dataset_name": "Cross", "modality": "rna"},
        "obs": _frame_spec(mdata.obs, mdata.obs_names),
        "obsm": {"X_wnn_umap": _matrix_spec(mdata.obsm["X_wnn_umap"])},
        "modalities": [
            {
                "name": name,
                "X": _matrix_spec(mdata.mod[name].X),
                "obs": _frame_spec(mdata.mod[name].obs, mdata.mod[name].obs_names),
                "var": _frame_spec(mdata.mod[name].var, mdata.mod[name].var_names),
                "obsm": {key: _matrix_spec(value) for key, value in mdata.mod[name].obsm.items()},
            }
            for name in mdata.mod
        ],
    }
    described = tmp_path / "input.json"
    described.write_text(json.dumps(spec), encoding="utf-8")
    for zarr_format in (2, 3):
        other = prepare(
            tmp_path / f"other-v{zarr_format}.zarr", format="zarr", zarr_format=zarr_format,
            data=harness.mudata_from_spec(spec), **spec["arguments"],
        )
        assert harness.main([str(other), str(described)]) == 0
    # A difference is named.
    changed = json.loads(described.read_text(encoding="utf-8"))
    changed["arguments"]["dataset_name"] = "Changed"
    (tmp_path / "changed.json").write_text(json.dumps(changed), encoding="utf-8")
    assert harness.compare(tmp_path / "other-v2.zarr", tmp_path / "changed.json") is not None


def _matrix_spec(value: Any) -> dict[str, Any]:
    if sparse.issparse(value):
        csc = sparse.csc_matrix(value)
        return {"kind": "sparse", "shape": list(csc.shape), "p": csc.indptr.tolist(), "i": csc.indices.tolist(), "x": csc.data.astype(np.float64).tolist()}
    array = np.asarray(value, dtype=np.float64)
    return {"kind": "dense", "type": "double", "shape": list(array.shape), "values": array.ravel().tolist()}


def _frame_spec(frame: pd.DataFrame, index: Any) -> dict[str, Any]:
    columns = []
    for name in frame.columns:
        values = frame[name]
        if isinstance(values.dtype, pd.CategoricalDtype):
            columns.append({"name": name, "type": "factor", "values": values.astype(str).tolist(), "levels": values.cat.categories.astype(str).tolist(), "ordered": bool(values.cat.ordered)})
        elif values.dtype == object:
            columns.append({"name": name, "type": "character", "values": values.tolist()})
        else:
            columns.append({"name": name, "type": "double", "values": values.astype(float).tolist()})
    return {"index": [str(name) for name in index], "columns": columns}


def test_the_r_writer_writes_the_same_mudata_zarr() -> None:
    """cellucid-r's ``cellucid_prepare(data = <multi-assay object>)`` against ``prepare(data=mdata)``.

    cellucid-r keeps, in ``tests/testthat/fixtures/cross_writer_mudata/``, each
    case as ``<case>.zarr`` (its MuData Zarr store) beside ``<case>.json`` (the
    same input, described as ``cross_writer_mudata.py`` reads it).
    """
    import cross_writer_mudata as harness

    fixtures = sibling_dir("cellucid-r", "tests/testthat/fixtures/cross_writer_mudata")
    cases = sorted(fixtures.glob("*.json"))
    assert cases, f"cellucid-r holds no MuData cross-writer case ({fixtures}/<case>.zarr + <case>.json)"
    for described in cases:
        store = described.with_suffix(".zarr")
        assert store.is_dir(), f"{described.name} has no {store.name} beside it"
        assert harness.compare(store, described) is None, described.name


# =============================================================================
# modalities=: which modalities are written (cellucid-r's modalities =)
# =============================================================================


def test_modalities_writes_the_modalities_named_in_that_order(tmp_path: Path) -> None:
    mdata = _mudata(prot_cells=50)
    path = prepare(tmp_path / "m.zarr", format="zarr", data=mdata, modalities=["rna", "prot"])
    back = md.read_zarr(str(path))
    assert list(back.mod) == ["rna", "prot"]
    assert list(back.var_names) == [*mdata.mod["rna"].var_names, *mdata.mod["prot"].var_names]
    np.testing.assert_array_equal(placement_map(back.varmap["rna"])[:20], np.arange(1, 21))
    np.testing.assert_array_equal(placement_map(back.varmap["prot"])[20:], np.arange(1, 5))
    only = prepare(tmp_path / "rna-only.zarr", format="zarr", data=mdata, modalities=["rna"], force=True)
    assert ad.read_zarr(str(only)).var_names.tolist() == mdata.mod["rna"].var_names.tolist()


def test_one_modality_is_written_as_an_anndata_with_the_roots_cells(tmp_path: Path) -> None:
    mdata = _mudata(prot_cells=50, order=("prot", "rna"))
    path = prepare(tmp_path / "rna.h5ad", format="h5ad", data=mdata, modalities=["rna"])
    back = restore_original_order(ad.read_h5ad(path))
    assert back.obs_names.tolist() == mdata.obs_names.tolist()
    rows = placement_map(mdata.obsmap["rna"]).astype(np.int64) - 1
    np.testing.assert_array_equal(back.X.toarray(), mdata.mod["rna"].X[rows].toarray())
    assert {"X_wnn_umap", "X_umap", "X_pca"} <= set(back.obsm)
    np.testing.assert_allclose(back.obsm["X_umap"], mdata.mod["rna"].obsm["X_umap"][rows], rtol=1e-6)
    assert "connectivities" in back.obsp
    # The modality's graph is written, and so its record.
    assert _record(back.uns) == WRITTEN_RECORD
    assert back.uns["cellucid"]["id"] == "toy-citeseq"
    # Without one Scanpy made, the modality's graph is Seurat's of its name, as in a MuData.
    graphs = mdata.mod["rna"].obsp
    graphs["rna_snn"] = graphs.pop("connectivities")
    seurat = ad.read_h5ad(prepare(tmp_path / "snn.h5ad", format="h5ad", data=mdata, modalities=["rna"], priority_seed=None))
    np.testing.assert_allclose(seurat.obsp["connectivities"].toarray(), graphs["rna_snn"][rows][:, rows].toarray(), rtol=1e-6)


@pytest.mark.parametrize(
    ("root", "own", "written"),
    [
        pytest.param([], [], "leiden", id="its own name"),
        pytest.param(["leiden"], [], "rna_leiden", id="the root's name too"),
        pytest.param(["Leiden"], [], "rna_leiden", id="the root's but for its case"),
        pytest.param(["leiden", "rna_leiden"], [], "rna_leiden_2", id="taken in the root"),
        pytest.param(["leiden"], ["rna_leiden"], "rna_leiden_2", id="taken in the modality"),
    ],
)
def test_one_modality_keeps_its_own_obs_columns_and_their_colors(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, root: list[str], own: list[str], written: str
) -> None:
    """Each under its own name, or, where the root has a column of it, under
    the one the viewer shows it by (``rna:leiden``) as a store holds it, which
    a note says; on the MuData's cells, in the colors of the modality's ``uns``."""
    mdata = _mudata(prot_cells=50)
    # The modality's rows in another order than the MuData's cells.
    rna = mdata.mod["rna"][::-1].copy()
    # A MuData of columns copied from its modalities, as mudata before 0.3 kept them.
    mdata = md.MuData({"prot": mdata.mod["prot"], "rna": rna})
    mdata.uns["cellucid"] = {"id": "toy-citeseq", "name": "Toy CITE-seq"}
    mdata.obs["rna:leiden"] = rna.obs["leiden"].reindex(mdata.obs_names)
    mdata.obs["prot:isotype_ratio"] = 0.5
    for name in root:
        mdata.obs[name] = "the root's"
    for name in own:
        rna.obs[name] = "the modality's"
    rna.obs["cellucid_original_position"] = np.arange(rna.n_obs)
    mdata.obs["cellucid_original_position"] = np.arange(mdata.n_obs)
    with pytest.warns(UserWarning):
        path = prepare(tmp_path / "rna.zarr", format="zarr", data=mdata, modalities=["rna"], priority_seed=None)
        # obs= replaces the whole component, the modality's columns with the root's.
        given = ad.read_zarr(prepare(tmp_path / "given.zarr", format="zarr", data=mdata, modalities=["rna"], obs=mdata.obs[[]]))
    assert set(given.obs.columns) == {"total_counts", "cellucid_original_position"} and _colors(given.uns) == {}
    back = ad.read_zarr(path)
    assert set(back.obs.columns) == {*root, *own, written, "total_counts"}
    assert back.obs[written].astype(str).tolist() == rna.obs["leiden"].reindex(mdata.obs_names).astype(str).tolist()
    assert all(set(back.obs[name].astype(str)) == {"the root's"} for name in root)
    assert all(set(back.obs[name].astype(str)) == {"the modality's"} for name in own)
    assert _colors(back.uns) == {f"{written}_colors": ["#0000aa", "#00aaaa", "#aa00aa"]}
    renamed = [note for note in notes_logged(caplog) if note.reason == "names-made-unique"]
    assert [note.elements for note in renamed] == ([] if written == "leiden" else [("mdata.mod['rna'].obs['leiden']",)])
    assert all(repr(written) in note.text for note in renamed)


def _left_out(caplog: pytest.LogCaptureFixture) -> dict[str, str]:
    """What the record named and the file does not hold: the names said, by argument."""
    notes = [note for note in notes_logged(caplog) if note.reason == "not-in-the-file"]
    return {note.component: note.text.rsplit(": ", 1)[1].rstrip(".") for note in notes}


def test_a_mudatas_record_goes_with_the_modalities_written_by_the_names_of_the_file(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """A prepared MuData names its launch defaults as the viewer shows them
    (``rna:X_pca``). A file of one modality holds them by their own names, and
    what the record names of another modality is left out and said; so in a
    file of some of the modalities."""
    mdata = _mudata(prot_cells=50)
    mdata.obs["leiden"] = "the root's"
    for name in ("rna", "prot"):
        modality = mdata.mod[name]
        modality.X = np.arange(modality.n_obs * modality.n_vars, dtype=np.float32).reshape(modality.shape) % 7
        modality.obs["all_genes"] = modality.X.sum(axis=1) + 7
    mdata.mod["prot"].var["symbol"] = ["a", "b", "c", "d"]
    mdata.mod["atac"] = mdata.mod["prot"].copy()
    mdata.mod["atac"].var_names = [f"peak{i}" for i in range(4)]
    mdata.update()
    whole = _read_mudata(prepare(
        tmp_path / "whole.h5mu", format="h5mu", data=mdata, modality="rna", latent_key="rna:X_pca", var_gene_id_column="symbol",
        embedding_defaults={"2d": ("rna:X_umap", [1, 0]), "1d": ("prot:X_umap", [1])},
        obs_keys=["sample", "rna:leiden", "prot:isotype_ratio"],
        total_counts={"rna": "rna:all_genes", "prot": "prot:all_genes"}, total_counts_over={"rna": "source panel"},
    ))
    caplog.clear()

    rna = ad.read_h5ad(prepare(tmp_path / "rna.h5ad", format="h5ad", data=whole, modalities=["rna"])).uns["cellucid"]
    defaults = rna["defaults"]
    assert set(defaults) == {"embedding2d", "geneIdColumn", "latentKey", "obsKeys"}
    assert defaults["embedding2d"]["key"] == "X_umap" and list(defaults["embedding2d"]["columns"]) == [1, 0]
    assert (defaults["latentKey"], defaults["geneIdColumn"], list(defaults["obsKeys"])) == ("X_pca", "symbol", ["sample", "rna_leiden"])
    assert rna["totalCounts"] == {"field": "all_genes", "over": "source panel"}
    assert _left_out(caplog) == {"embedding_defaults": "'prot:X_umap'", "obs_keys": "'prot:isotype_ratio'"}

    caplog.clear()
    some = _read_mudata(prepare(tmp_path / "some.h5mu", format="h5mu", data=whole, modalities=["prot", "atac"])).uns["cellucid"]
    assert set(some["defaults"]) == {"embedding1d", "obsKeys"} and some["defaults"]["embedding1d"]["key"] == "prot:X_umap"
    assert {name: entry["over"] for name, entry in some["totalCounts"].items()} == {"prot": "all genes", "atac": "stored genes"}
    # The gene names were those of 'rna', the modality the MuData opens on.
    assert _left_out(caplog) == {
        "modality": "'rna'", "embedding_defaults": "'rna:X_umap'", "latent_key": "'rna:X_pca'",
        "obs_keys": "'rna:leiden'", "var_gene_id_column": "'rna:symbol'",
    }
    # An argument replaces what the record says, and is refused where the file does not hold what it names.
    with refused("argument-latent-key"):
        prepare(tmp_path / "given.h5ad", format="h5ad", data=whole, modalities=["prot"], latent_key="rna:X_pca")


def test_a_mudata_of_prepared_files_keeps_their_totals_and_names_the_rest_of_their_records(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """A MuData made of files of their own has a record in each modality. The
    column of each one's totals goes with it; identity and launch defaults a
    file has once, so the others are named, with the arguments that say them.
    One modality written alone is that file again."""
    parts = {}
    for name, modality in _mudata(prot_cells=50, order=("rna", "prot")).mod.items():
        modality = modality.copy()
        modality.X = np.arange(modality.n_obs * modality.n_vars, dtype=np.float32).reshape(modality.shape) % 7
        modality.obs["all_genes"] = modality.X.sum(axis=1) + 3
        parts[name] = ad.read_h5ad(prepare(
            tmp_path / f"{name}.h5ad", format="h5ad", data=modality, dataset_id=name, dataset_name=name.upper(),
            total_counts="all_genes", embedding_defaults={"2d": "X_umap"}, obs_keys=["all_genes"], priority_seed=None,
        ))
    mdata = md.MuData(parts)
    caplog.clear()
    alone = ad.read_h5ad(prepare(tmp_path / "alone.h5ad", format="h5ad", data=mdata, modalities=["prot"], priority_seed=None))
    assert not [note for note in notes_logged(caplog) if note.reason in ("of-a-modality", "not-in-the-file")]
    first = parts["prot"].uns["cellucid"]
    assert {key: alone.uns["cellucid"][key] for key in ("id", "name", "totalCounts")} == {key: first[key] for key in ("id", "name", "totalCounts")}
    assert alone.uns["cellucid"]["defaults"]["embedding2d"] == "X_umap" and list(alone.uns["cellucid"]["defaults"]["obsKeys"]) == ["all_genes"]

    path = prepare(tmp_path / "both.h5mu", format="h5mu", data=mdata, dataset_id="both", dataset_name="Both")
    record = _read_mudata(path).uns["cellucid"]
    assert record["totalCounts"] == {name: {"field": f"{name}:all_genes", "over": "all genes"} for name in parts}
    assert "defaults" not in record
    notes = [note for note in notes_logged(caplog) if note.reason == "of-a-modality"]
    assert [note.elements for note in notes] == [
        tuple(f"mdata.mod[{name!r}].uns['cellucid'][{part!r}]" for part in ("id", "name", "defaults")) for name in parts
    ]
    # The arguments the note of 'rna' names are ones prepare() takes.
    said = eval(f"dict({notes[0].text.split('as arguments: ')[1].rstrip('.')})")
    again = _read_mudata(prepare(path, format="h5mu", data=mdata, dataset_id="both", dataset_name="Both", force=True, **said))
    assert again.uns["cellucid"]["defaults"]["embedding2d"] == "rna:X_umap"
    assert list(again.uns["cellucid"]["defaults"]["obsKeys"]) == ["rna:all_genes"]


def test_what_a_record_names_and_the_data_no_longer_holds_is_left_out_and_said(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """The viewer opens such a file on its own choice; prepare() writes no such name, and refuses one it is given."""
    adata = _adata()
    adata.uns["cellucid"]["defaults"] |= {
        "obsKeys": ["score", "gone"], "geneIdColumn": "gone", "vectorFieldDefault": "velocity", "modality": "rna",
        "embedding3d": {"key": "X_umap", "columns": [0, 1, 2]},
    }
    adata.uns["cellucid"]["totalCounts"] = {"field": "n_counts", "over": "all genes"}
    del adata.obsm["X_pca"], adata.obsm["velocity_umap"]
    record = ad.read_h5ad(prepare(tmp_path / "a.h5ad", format="h5ad", data=adata)).uns["cellucid"]
    assert set(record["defaults"]) == {"embedding2d", "obsKeys"} and list(record["defaults"]["obsKeys"]) == ["score"]
    assert record["totalCounts"] == {"field": "total_counts", "over": "stored genes"}
    assert _left_out(caplog) == {
        "obs_keys": "'gone'", "var_gene_id_column": "'gone'", "vector_field_default": "'velocity'", "modality": "'rna'",
        "embedding_defaults": "'X_umap'", "latent_key": "'X_pca'", "total_counts": "'n_counts'",
    }


def test_totals_a_record_names_go_where_the_matrix_written_does_not_bear_them_out(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """A prepared file of counts, normalized since and prepared again: its
    record names the totals of counts and ``X`` holds none now. They are left
    out and said; with the counts written they stay, and one given is refused."""
    counts = np.arange(1, 1 + 60 * 5, dtype=np.float32).reshape(60, 5) % 7
    source = ad.AnnData(counts, obs=pd.DataFrame({"n_counts": counts.sum(axis=1) + 3}, index=[f"c{i}" for i in range(60)]))
    source.obsm["X_umap"] = counts[:, :2]
    identity = {"dataset_id": "d", "dataset_name": "D"}

    def record(data: Any, name: str, **arguments: Any) -> Any:
        caplog.clear()
        path = prepare(tmp_path / name, data=data, **{"format": "h5ad", **arguments})
        return (_read_mudata(path) if name.endswith(".h5mu") else ad.read_h5ad(path)).uns["cellucid"].get("totalCounts")

    def left() -> list[tuple[str, ...]]:
        return [note.elements for note in notes_logged(caplog) if note.reason == "totals-of-other-values"]

    named = {"field": "n_counts", "over": "all genes"}
    assert record(source, "first.h5ad", total_counts="n_counts", **identity) == named
    since = ad.read_h5ad(tmp_path / "first.h5ad")
    since.layers["counts"] = since.X.copy()
    since.X = np.log1p(np.asarray(since.X) / since.obs[["n_counts"]].to_numpy() * 1e4).astype(np.float32)
    assert record(since, "again.h5ad") is None
    assert left() == [("uns['cellucid']['totalCounts']",)]
    assert record(since, "counts.h5ad", gene_expression=since.layers["counts"]) == named and left() == []
    for given in ({"total_counts": "n_counts"}, {"total_counts_over": "source panel"}):
        with refused("argument-total-counts-not-counts"):
            record(since, "given.h5ad", **given)

    # Counts whose column no longer fits them (another program's cells joined since) have the genes' own totals.
    joined = ad.read_h5ad(tmp_path / "first.h5ad")
    joined.obs.loc["c7", "n_counts"] = np.nan
    assert record(joined, "joined.h5ad") == {"field": "total_counts", "over": "stored genes"}
    assert left() == [("uns['cellucid']['totalCounts']",)]

    # Of several modalities, the one normalized since.
    prot = ad.AnnData(counts[:, :3], obs=source.obs.copy(), var=pd.DataFrame(index=["p0", "p1", "p2"]))
    both = md.MuData({"rna": source.copy(), "prot": prot})
    columns = {name: f"{name}:n_counts" for name in both.mod}
    entries = {name: {"field": column, "over": "all genes"} for name, column in columns.items()}
    assert record(both, "both.h5mu", format="h5mu", total_counts=columns, **identity) == entries
    since = _read_mudata(tmp_path / "both.h5mu")
    since.mod["rna"].X = np.sqrt(np.asarray(since.mod["rna"].X))
    assert record(since, "since.h5mu", format="h5mu") == {"prot": entries["prot"]}
    assert left() == [("mdata.uns['cellucid']['totalCounts']['rna']",)]


def test_one_modalitys_embedding_of_a_name_the_root_has_is_written_beside_it(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """``rna:X_umap`` is ``X_rna_umap``, its vector fields on it and the names of its columns with it."""
    mdata = _mudata(prot_cells=50, order=("rna", "prot"))
    rna = mdata.mod["rna"]
    shared = np.asarray(mdata.obsm["X_wnn_umap"])
    mdata.obsm["X_umap"], mdata.obsm["velocity_umap"] = shared, shared + 1
    rna.obsm["velocity_umap"] = np.asarray(rna.obsm["X_umap"]) + 2
    mdata.uns["cellucid"]["defaults"] = {"embedding2d": "rna:X_umap", "vectorFieldDefault": "velocity"}
    back = ad.read_h5ad(prepare(tmp_path / "rna.h5ad", format="h5ad", data=mdata, modalities=["rna"], priority_seed=None))
    assert set(back.obsm) == {"X_wnn_umap", "X_umap", "velocity_umap", "X_rna_umap", "velocity_rna_umap", "X_pca"}
    np.testing.assert_allclose(back.obsm["X_umap"], shared, rtol=1e-6)
    np.testing.assert_allclose(back.obsm["X_rna_umap"], rna.obsm["X_umap"], rtol=1e-6)
    np.testing.assert_allclose(back.obsm["velocity_rna_umap"], rna.obsm["velocity_umap"], rtol=1e-6)
    assert back.uns["cellucid"]["defaults"] == {"embedding2d": "X_rna_umap", "vectorFieldDefault": "velocity"}
    renamed = [note for note in notes_logged(caplog) if note.reason == "names-made-unique"]
    assert [(note.component, note.elements) for note in renamed] == [
        ("embeddings", ("mdata.mod['rna'].obsm['X_umap']", "mdata.mod['rna'].obsm['velocity_umap']"))
    ]


@pytest.mark.parametrize("modalities", [["rna"], None], ids=["one modality", "every modality"])
def test_a_modalitys_layers_are_written_beside_its_matrix(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, modalities: list[str] | None
) -> None:
    """Named by modality where several are written, by name alone where one
    is: on the modality's cells and features, in the order they are stored."""
    mdata = _mudata(prot_cells=50)
    rna, prot = mdata.mod["rna"], mdata.mod["prot"]
    rna.layers["spliced"], rna.layers["counts"] = rna.X.copy(), rna.X.copy()
    prot.layers["twice"] = prot.X * 2
    layers: Any = ["spliced"] if modalities else {"rna": ["spliced"], "prot": ["twice"]}
    path = prepare(tmp_path / "m.zarr", format="zarr", data=mdata, modalities=modalities, layers=layers)
    assert ("one-matrix", ("mdata.mod['rna'].layers['counts']",)) in _noted(notes_logged(caplog))
    assert not [note for note in notes_logged(caplog) if any("spliced" in element or "twice" in element for element in note.elements)]
    written = {"rna": ad.read_zarr(path)} if modalities else md.read_zarr(str(path)).mod
    for name, layer, times in [("rna", "spliced", 1), ("prot", "twice", 2)][: len(written)]:
        assert list(written[name].layers) == [layer]
        x, beside = written[name].X, written[name].layers[layer]
        np.testing.assert_allclose(
            beside.toarray() if sparse.issparse(beside) else beside, times * (x.toarray() if sparse.issparse(x) else x), rtol=1e-6
        )
    if modalities is None:
        for code, asked in [
            ("argument-layers", ["spliced"]), ("argument-layers-modality", {"atac": ["counts"]}), ("argument-layer-unknown", {"prot": ["spliced"]}),
        ]:
            with refused(code):
                prepare(tmp_path / "no.zarr", format="zarr", data=mdata, layers=asked)


@pytest.mark.parametrize("modalities", [["rna"], None], ids=["one modality", "every modality"])
def test_what_a_mudata_holds_and_prepare_does_not_read_is_named(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, modalities: list[str] | None
) -> None:
    """A modality's layers and raw beside the matrix written, its graphs
    beside the one written, the entries of its obsm that are no arrays, its
    obs columns of no encoding, colors that cannot color their column, and
    the root's graphs beside its connectivities are each named, by the codes
    an AnnData's are and cellucid-r's assays and graphs are: whether one
    modality is written as an AnnData or every one as a MuData."""
    mdata = _mudata(prot_cells=50)
    rna = mdata.mod["rna"]
    rna.raw = rna.copy()
    rna.layers["counts"] = rna.X.copy()
    rna.obsp["distances"] = rna.obsp["connectivities"].copy()
    rna.obsm["table"] = pd.DataFrame({"a": ["x"] * rna.n_obs}, index=rna.obs_names)
    rna.obsm["subsamples"] = np.where(np.arange(rna.n_obs)[:, None] % 2 == np.arange(2), np.nan, 0.5)
    rna.obs["when"] = pd.Timestamp("2026-01-01")
    rna.uns["leiden_colors"] = ["#0000aa"]
    mdata.obsp["other"] = rna.obsp["connectivities"].copy()
    out = tmp_path / ("one.zarr" if modalities else "every.zarr")

    def not_read() -> set[tuple[str, tuple[str, ...]]]:
        return {
            (note.reason, note.elements) for note in notes_logged(caplog)
            if note.reason in {"one-matrix", "one-graph", "not-coordinates", "no-encoding", "too-few-colors"}
        }

    path = prepare(out, format="zarr", data=mdata, modalities=modalities)
    assert not_read() == {
        ("one-graph", ("mdata.obsp['other']",)),
        ("one-matrix", ("mdata.mod['rna'].layers['counts']",)),
        ("one-matrix", ("mdata.mod['rna'].raw",)),
        ("one-graph", ("mdata.mod['rna'].obsp['distances']",)),
        ("not-coordinates", ("mdata.mod['rna'].obsm['table']",)),
        ("not-coordinates", ("mdata.mod['rna'].obsm['subsamples']",)),
        ("no-encoding", ("mdata.mod['rna'].obs['when']",)),
        ("too-few-colors", ("uns['leiden_colors']" if modalities else "mdata.mod['rna'].uns['leiden_colors']",)),
    }
    written = ad.read_zarr(path) if modalities else md.read_zarr(str(path)).mod["rna"]
    assert list(written.obsp) == ["connectivities"] and not {"table", "subsamples"} & set(written.obsm) and not written.layers
    if modalities:
        # A graph given replaces the data's: none of its graphs is named.
        caplog.clear()
        prepare(out, format="zarr", data=mdata, modalities=modalities, connectivities=rna.obsp["connectivities"], force=True)
        assert {reason for reason, _ in not_read()} == {"one-matrix", "not-coordinates", "no-encoding", "too-few-colors"}


def test_an_embedding_named_like_a_modality_is_refused(tmp_path: Path) -> None:
    # MuData keeps the modality's mask of measured cells under that key.
    mdata = _mudata()
    embedding = np.zeros((mdata.n_obs, 2), dtype=np.float32)
    for name in ("prot", "Prot"):
        with refused("argument-embedding-modality-name"):
            prepare(tmp_path / "m.zarr", format="zarr", data=mdata, embeddings={"X_umap": embedding, name: embedding})
    assert not any(tmp_path.iterdir())


def test_modalities_is_refused_where_it_cannot_apply(tmp_path: Path) -> None:
    mdata = _mudata(prot_cells=40)
    with refused("argument-modality-cells"):
        prepare(tmp_path / "p.h5ad", format="h5ad", data=mdata, modalities=["prot"])
    with refused("argument-modality-unknown"):
        prepare(tmp_path / "m.zarr", format="zarr", data=mdata, modalities=["rna", "atac"])
    with refused("argument-modalities-each-once"):
        prepare(tmp_path / "m.zarr", format="zarr", data=mdata, modalities=["rna", "rna"])
    with refused("argument-modalities"):
        prepare(tmp_path / "m.zarr", format="zarr", data=mdata, modalities="rna")
    with refused("argument-modality-one-space"):
        prepare(tmp_path / "a.h5ad", format="h5ad", data=mdata.mod["rna"], modalities=["rna"])
    with refused("argument-modality-one-space"):
        prepare(tmp_path / "r.h5ad", format="h5ad", data=mdata, modalities=["rna"], modality="rna")
    assert not any(tmp_path.iterdir())


def test_both_repositories_hold_the_same_mudata_cross_writer_harness() -> None:
    """cellucid-r runs the same harness, byte for byte, against this writer."""
    assert_shared_file(
        "tests/cross_writer_mudata.py", "tests/testthat/python/cross_writer_mudata.py", repository="cellucid-r"
    )


def test_an_obs_of_the_wrong_length_names_the_mudatas_cells(tmp_path: Path) -> None:
    mdata = _mudata()
    with refused("argument-frame-rows"):
        prepare(tmp_path / "m.zarr", format="zarr", data=mdata, obs=mdata.obs.iloc[:3])


def _mudata_with_scanpy_rna(n_cells: int = 30) -> Any:
    """A MuData whose 'rna' is Scanpy-processed (raw of every gene, X the
    highly variable genes, scaled) beside a 'prot' modality of counts."""
    import mudata as md

    rng = np.random.default_rng(11)
    counts = rng.poisson(2.0, size=(n_cells, 12)).astype(np.float32)
    rna = ad.AnnData(X=np.log1p(counts), obs=pd.DataFrame(index=[f"c{i}" for i in range(n_cells)]),
                     var=pd.DataFrame(index=[f"g{i}" for i in range(12)]))
    rna.raw = rna
    rna = rna[:, :8].copy()
    rna.X = ((rna.X - rna.X.mean(axis=0)) / (rna.X.std(axis=0) + 1e-6)).astype(np.float32)
    prot = ad.AnnData(X=rng.poisson(5.0, size=(n_cells, 3)).astype(np.float32),
                      obs=pd.DataFrame(index=[f"c{i}" for i in range(n_cells)]),
                      var=pd.DataFrame(index=[f"p{i}" for i in range(3)]))
    mdata = md.MuData({"rna": rna, "prot": prot})
    mdata.obsm["X_umap"] = rng.normal(size=(n_cells, 2)).astype(np.float32)
    return mdata


def test_a_mudata_modality_is_written_from_the_matrix_the_viewer_opens_it_with(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """A modality follows the AnnData rule (raw when it holds more
    genes than X or X is scaled), and the root var and varmap follow raw's
    genes."""
    import mudata as md

    mdata = _mudata_with_scanpy_rna()
    raw = mdata.mod["rna"].raw
    path = prepare(tmp_path / "m.zarr", format="zarr", data=mdata, dataset_id="m", dataset_name="M", priority_seed=None)
    assert ("matrix-chosen", ("mdata.mod['rna'].raw",)) in _noted(notes_logged(caplog))
    back = md.read_zarr(str(path))
    rna = back.mod["rna"]
    assert list(rna.var_names) == list(raw.var_names)
    np.testing.assert_allclose(rna.X.toarray() if sparse.issparse(rna.X) else rna.X, raw.X, rtol=1e-6)
    assert list(back.var_names) == [*raw.var_names, "p0", "p1", "p2"]
    np.testing.assert_array_equal(np.asarray(back.varmap["rna"]).ravel(), [*range(1, 13), 0, 0, 0])
    np.testing.assert_array_equal(np.asarray(back.varmap["prot"]).ravel(), [0] * 12 + [1, 2, 3])
    # One modality written as an AnnData follows the same rule.
    one = prepare(tmp_path / "one.zarr", format="zarr", data=mdata, modalities=["rna"], dataset_id="m",
                  dataset_name="M", priority_seed=None)
    assert list(ad.read_zarr(one).var_names) == list(raw.var_names)
