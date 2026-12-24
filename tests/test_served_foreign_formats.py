"""Foreign formats served in priority order: MuData, Loom, 10x Cell Ranger.

A file Python reads natively but did not write -- a MuData ``.h5mu`` or MuData
Zarr store, a Loom file, a Cell Ranger ``.h5`` matrix or ``outs/`` folder --
is served by path as a Zarr store whose cells are in priority order
(``cellucid._served_store``): what the browser presents from the file itself
(its layout views, mirrored in ``cellucid._served_formats``), with
``obs['cellucid_original_position']`` naming each row's position in the
source and ``uns['cellucid']['priority']`` the seed, so a subsample is the
first rows of every array. These tests read every key of such a store back
(anndata, mudata) and check it against the source in priority order; the web
app's ``tests/served-priority-store.test.mjs`` opens the same stores and the
files themselves in the browser's reader and compares them.
"""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import zarr
from _mudata_maps import write_column_maps
from _png_images import png_of
from _refusals import refused
from scipy import sparse

from cellucid._anndata_files import classify_anndata_path
from cellucid._contracts import ArgumentError
from cellucid._served_store import SERVED_PRIORITY_SEED, PriorityStore
from cellucid._source_arrays import placement_map
from cellucid.anndata_server import AnnDataServer
from cellucid.prepare_data._priority import (
    ORIGINAL_POSITION_COLUMN,
    PREFIX_COUNTS_KEY,
    CellPriority,
    prefix_levels,
)

N_CELLS = 240


def _order(n: int = N_CELLS) -> np.ndarray:
    priority = CellPriority.of(n, SERVED_PRIORITY_SEED)
    assert priority is not None
    return priority.order


def _dump(store: PriorityStore, folder: Path) -> Path:
    """Every key of a served store, written as a Zarr folder (what the browser reads, key by key), once its
    matrices are laid out: a key of a file's matrix the worker has not counted yet is ``NotReady``, which the
    browser waits out (``503``, ``Retry-After``), and the worker may not have run at all by the first such key
    when other processes hold the CPUs."""
    store.laid_out()
    for key in store.stored_keys():
        value = store.get(key)
        assert value is not None, key
        target = folder / key
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(value)
    return folder


# =============================================================================
# Sources
# =============================================================================


def write_loom(path: Path, n_cells: int = N_CELLS, n_genes: int = 30, *, seed: int = 1) -> dict[str, np.ndarray]:
    """A Loom 2 file as loompy writes one: genes x cells, fixed-length text with XML references."""
    rng = np.random.default_rng(seed)
    matrix = (rng.random((n_genes, n_cells)) * (rng.random((n_genes, n_cells)) < 0.4) * 10).astype(np.float32)
    spliced = (matrix * 2).astype(np.float32)
    cell_ids = np.asarray([f"cell&#233;{i}".encode("ascii") for i in range(n_cells)], dtype="S16")
    with h5py.File(path, "w") as file:
        file.attrs["LOOM_SPEC_VERSION"] = "2.0.1"
        file.attrs["title"] = "A loom"
        chunks = (min(8, n_genes), min(16, n_cells))
        file.create_dataset("matrix", data=matrix, chunks=chunks, compression="gzip")
        file.create_dataset("layers/spliced", data=spliced, chunks=chunks)
        col = file.create_group("col_attrs")
        col.create_dataset("CellID", data=cell_ids)
        col.create_dataset("ClusterName", data=np.asarray([f"c{i % 4}" for i in range(n_cells)], dtype="S4"))
        col.create_dataset("Score", data=rng.random(n_cells))
        col.create_dataset("_X", data=rng.random(n_cells).astype(np.float32))
        col.create_dataset("_Y", data=rng.random(n_cells).astype(np.float32))
        col.create_dataset("X_pca", data=rng.random((n_cells, 3)))
        row = file.create_group("row_attrs")
        row.create_dataset("Gene", data=np.asarray([f"G{j}" for j in range(n_genes)], dtype=object), dtype=h5py.string_dtype())
        row.create_dataset("Chromosome", data=np.asarray([f"chr{j % 3}" for j in range(n_genes)], dtype="S5"))
        edges = rng.integers(0, n_cells, size=(400, 2))
        graph = file.create_group("col_graphs/KNN")
        graph.create_dataset("a", data=edges[:, 0])
        graph.create_dataset("b", data=edges[:, 1])
        graph.create_dataset("w", data=rng.random(400))
    return {"matrix": matrix, "spliced": spliced}


def write_cell_ranger(path: Path, n_cells: int = N_CELLS, *, types: tuple[tuple[str, int], ...] = (("Gene Expression", 12), ("Antibody Capture", 4)), seed: int = 2) -> sparse.csr_matrix:
    """A Cell Ranger 3 matrix: CSC over features x barcodes, features of each type together."""
    n_features = sum(count for _, count in types)
    cells = sparse.random(n_cells, n_features, density=0.3, format="csr", random_state=seed, dtype=np.float64)
    cells.data = np.ceil(cells.data * 20)
    cells.sort_indices()
    by_feature = cells.T.tocsc()
    with h5py.File(path, "w") as file:
        file.attrs["filetype"] = "matrix"
        file.attrs["version"] = 2
        matrix = file.create_group("matrix")
        matrix.create_dataset("barcodes", data=np.asarray([f"AAAC{i:06d}-1" for i in range(n_cells)], dtype="S14"))
        matrix.create_dataset("data", data=cells.data.astype(np.int32), chunks=(64,), compression="gzip")
        matrix.create_dataset("indices", data=cells.indices.astype(np.int64), chunks=(64,), compression="gzip")
        matrix.create_dataset("indptr", data=cells.indptr.astype(np.int64))
        matrix.create_dataset("shape", data=np.asarray(by_feature.shape, dtype=np.int32))
        features = matrix.create_group("features")
        names = [f"{kind[:3]}{j}" for kind, count in types for j in range(count)]
        features.create_dataset("id", data=np.asarray([f"ID{j}" for j in range(n_features)], dtype="S8"))
        features.create_dataset("name", data=np.asarray(names, dtype="S8"))
        features.create_dataset("feature_type", data=np.asarray([kind for kind, count in types for _ in range(count)], dtype=bytes))
        features.create_dataset("genome", data=np.asarray(["GRCh38"] * n_features, dtype="S6"))
        features.create_dataset("_all_tag_keys", data=np.asarray([b"genome"]))
    return cells


def write_outs(folder: Path, n_cells: int = N_CELLS, *, types: tuple[tuple[str, int], ...] = (("Gene Expression", 12),)) -> tuple[sparse.csr_matrix, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(5)
    folder.mkdir(parents=True)
    cells = write_cell_ranger(folder / "filtered_feature_bc_matrix.h5", n_cells, types=types)
    barcodes = [f"AAAC{i:06d}-1" for i in range(n_cells)]
    umap = rng.random((n_cells, 2))
    projection = folder / "analysis" / "umap" / "gene_expression_2_components" / "projection.csv"
    projection.parent.mkdir(parents=True)
    # Missing the last cell: NaN there.
    projection.write_text("Barcode,UMAP-1,UMAP-2\n" + "".join(f"{b},{float(u[0])!r},{float(u[1])!r}\n" for b, u in zip(barcodes[:-1], umap[:-1], strict=True)), encoding="utf-8")
    clusters = rng.integers(1, 12, n_cells)
    clustering = folder / "analysis" / "clustering" / "gene_expression_graphclust" / "clusters.csv"
    clustering.parent.mkdir(parents=True)
    clustering.write_text("Barcode,Cluster\n" + "".join(f"{b},{c}\n" for b, c in zip(barcodes, clusters, strict=True)), encoding="utf-8")
    return cells, umap, clusters


def write_xenium(folder: Path, n_cells: int = N_CELLS, *, table_name: str = "cells.csv.gz") -> tuple[sparse.csr_matrix, pd.DataFrame]:
    """A Xenium region: the matrix of its genes and control probes, and the table of its cells, in an order of its own, the last cell not in it."""
    folder.mkdir(parents=True)
    cells = write_cell_ranger(folder / "cell_feature_matrix.h5", n_cells, types=(("Gene Expression", 12), ("Negative Control Probe", 4)))
    rng = np.random.default_rng(9)
    table = pd.DataFrame({
        "cell_id": [f"AAAC{i:06d}-1" for i in range(n_cells)],
        "x_centroid": rng.uniform(0, 900, n_cells),
        "y_centroid": rng.uniform(0, 700, n_cells),
        "nucleus_area": np.where(np.arange(n_cells) % 7 == 0, np.nan, rng.uniform(5, 40, n_cells)),
        "segmentation_method": rng.choice(["Nucleus, expanded", "Boundary stain"], n_cells),
    })
    listed = table.iloc[rng.permutation(n_cells - 1)]
    if table_name.endswith(".parquet"):
        listed.to_parquet(folder / table_name, index=False)
    else:
        listed.to_csv(folder / table_name, index=False)
    (folder / "experiment.xenium").write_text(json.dumps({"region_name": "Slide/1", "pixel_size": 0.2125}))
    return cells, table.set_index("cell_id")


def mudata_object(n_cells: int = N_CELLS, *, seed: int = 4, bare: bool = False):
    """RNA on every cell and a protein panel on three cells in four; ``bare``: also a modality with no matrix (``adt``,
    an embedding alone), whose ``X`` anndata writes as its null element."""
    mudata = pytest.importorskip("mudata")
    rng = np.random.default_rng(seed)
    names = [f"cell-{i}" for i in range(n_cells)]
    rna = ad.AnnData(
        X=sparse.random(n_cells, 9, density=0.4, format="csr", random_state=seed, dtype=np.float32),
        obs=pd.DataFrame({"leiden": pd.Categorical(rng.choice(["a", "b"], n_cells))}, index=names),
        var=pd.DataFrame(index=[f"g{j}" for j in range(9)]),
    )
    rna.obsm["X_umap"] = rng.random((n_cells, 2)).astype(np.float32)
    rna.layers["counts"] = sparse.csc_matrix(rna.X) * 3
    # The protein panel measured three cells in four.
    measured = [name for i, name in enumerate(names) if i % 4]
    prot = ad.AnnData(
        X=rng.random((len(measured), 4)).astype(np.float32),
        obs=pd.DataFrame(index=measured),
        var=pd.DataFrame(index=[f"p{j}" for j in range(4)]),
    )
    prot.obsm["X_pca"] = rng.random((len(measured), 3))
    modalities = {"rna": rna, "prot": prot}
    if bare:
        modalities["adt"] = ad.AnnData(obs=pd.DataFrame(index=names), var=pd.DataFrame(index=["CD3", "CD4"]), obsm={"X_adt_umap": rng.random((n_cells, 2))})
    mdata = mudata.MuData(modalities)
    mdata.obsm["X_wnn_umap"] = rng.random((n_cells, 2))
    mdata.obs["sample"] = pd.Categorical(rng.choice(["s1", "s2"], n_cells))
    return mdata


# =============================================================================
# MuData
# =============================================================================


@pytest.mark.parametrize("maps", ["numbers", "columns"])
@pytest.mark.parametrize("container", ["h5mu", "zarr"])
def test_a_mudata_file_is_served_in_priority_order(tmp_path: Path, container: str, maps: str) -> None:
    """A modality's map as one number per cell, or as the column mudata 0.3 before 0.3.9 writes."""
    mudata = pytest.importorskip("mudata")
    mdata = mudata_object(bare=True)
    path = tmp_path / ("data.h5mu" if container == "h5mu" else "data.zarr")
    if container == "h5mu":
        mdata.write_h5mu(path)
    else:
        mdata.write_zarr(path)
    if maps == "columns":
        write_column_maps(path)
    source = classify_anndata_path(path)
    store = PriorityStore.of_mudata_file(source)
    try:
        assert store.layout == "mudata"
        served = mudata.read_zarr(_dump(store, tmp_path / "served.zarr"))
        # A modality with no matrix is served with none.
        modalities = store.contents().modalities
        assert modalities is not None
        assert [modalities[name].has_x for name in ("rna", "prot", "adt")] == [True, True, False]
    finally:
        store.close()
    # Whatever the file holds, a map is served as one number per cell or gene.
    stored = zarr.open_group(tmp_path / "served.zarr", mode="r")
    assert {stored["obsmap"][name].shape for name in mdata.mod} == {(N_CELLS,)}
    assert {stored["varmap"][name].shape for name in mdata.mod} == {(mdata.n_vars,)}
    order = _order()
    # The shared cells in priority order, their original positions named.
    assert list(served.obs_names) == list(mdata.obs_names[order])
    assert np.array_equal(served.obs[ORIGINAL_POSITION_COLUMN].to_numpy(), order)
    assert list(served.obs["sample"]) == list(mdata.obs["sample"].to_numpy()[order])
    np.testing.assert_array_equal(served.obsm["X_wnn_umap"], mdata.obsm["X_wnn_umap"][order])
    priority = served.uns["cellucid"]["priority"]
    assert int(priority["seed"]) == SERVED_PRIORITY_SEED
    levels = prefix_levels(N_CELLS)
    assert np.array_equal(np.asarray(priority["levels"]), levels)
    for name in ("rna", "prot"):
        modality = served.mod[name]
        source_modality = mdata.mod[name]
        # Each modality's rows follow its cells: a prefix of the cells is a prefix of it.
        rows = [source_modality.obs_names.get_loc(cell) for cell in served.obs_names if cell in source_modality.obs_names]
        assert list(modality.obs_names) == list(source_modality.obs_names[rows])
        assert np.array_equal(modality.obs[ORIGINAL_POSITION_COLUMN].to_numpy(), rows)
        x = modality.X.toarray() if sparse.issparse(modality.X) else modality.X
        expected = source_modality.X.toarray() if sparse.issparse(source_modality.X) else source_modality.X
        np.testing.assert_array_equal(x, expected[rows])
        placed = placement_map(served.obsmap[name])
        measured = np.flatnonzero(placed)
        assert np.array_equal(placed[measured], np.arange(1, len(rows) + 1))
        assert list(served.obs_names[measured]) == list(modality.obs_names)
    np.testing.assert_array_equal(served.mod["rna"].layers["counts"].toarray(), mdata.mod["rna"].layers["counts"].toarray()[[mdata.mod["rna"].obs_names.get_loc(c) for c in served.obs_names]])
    assert served.mod["adt"].X is None
    np.testing.assert_array_equal(served.mod["adt"].obsm["X_adt_umap"], mdata.mod["adt"].obsm["X_adt_umap"][order])
    # A gene-major layer of a modality is a prefix per gene: its X is cell-major (rows in order).
    assert PREFIX_COUNTS_KEY not in served.mod["prot"].varm


def test_a_mudata_file_in_priority_order_is_served_as_it_is(tmp_path: Path) -> None:
    pytest.importorskip("mudata")
    from cellucid import prepare

    path = tmp_path / "ready.h5mu"
    prepare(path, format="h5mu", data=mudata_object(), dataset_id="m", dataset_name="M")
    server = AnnDataServer(path, port=0, quiet=True)
    try:
        assert server._served.priority is None and server._served.kind == "h5mu"
    finally:
        server.stop()


# =============================================================================
# Loom
# =============================================================================


def test_a_loom_file_is_served_as_the_browser_presents_it_in_priority_order(tmp_path: Path) -> None:
    path = tmp_path / "data.loom"
    arrays = write_loom(path)
    store = PriorityStore.of_loom(classify_anndata_path(path))
    try:
        served = ad.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    order = _order()
    # The obs index from CellID, its XML character references decoded.
    assert list(served.obs_names) == [f"celln{i}".replace("n", "é") for i in order]
    assert np.array_equal(served.obs[ORIGINAL_POSITION_COLUMN].to_numpy(), order)
    assert set(served.obs.columns) == {"ClusterName", "Score", ORIGINAL_POSITION_COLUMN}
    assert list(served.var_names) == [f"G{j}" for j in range(30)]
    assert list(served.var["Chromosome"]) == [f"chr{j % 3}" for j in range(30)]
    np.testing.assert_array_equal(served.X, arrays["matrix"].T[order])
    np.testing.assert_array_equal(served.layers["spliced"], arrays["spliced"].T[order])
    # _X/_Y stacked into one embedding; an n x 3 attribute as it is.
    assert set(served.obsm) == {"X_embedding", "X_pca"}
    with h5py.File(path) as file:
        expected = np.column_stack([file["col_attrs/_X"][()], file["col_attrs/_Y"][()]])
        graph = file["col_graphs/KNN"]
        knn = sparse.coo_matrix((graph["w"][()], (graph["a"][()], graph["b"][()])), shape=(N_CELLS, N_CELLS)).tocsr()
    np.testing.assert_array_equal(served.obsm["X_embedding"], expected[order])
    np.testing.assert_array_equal(served.obsp["KNN"].toarray(), knn.toarray()[np.ix_(order, order)])
    assert served.uns["title"] == "A loom"
    assert int(served.uns["cellucid"]["priority"]["seed"]) == SERVED_PRIORITY_SEED


def test_a_loom_file_without_an_embedding_is_served_with_an_empty_obsm(tmp_path: Path) -> None:
    # The browser opens it with nothing drawn, and so does the store served for it.
    path = tmp_path / "bare.loom"
    matrix = np.arange(24, dtype=np.float32).reshape(4, 6)
    with h5py.File(path, "w") as file:
        file.create_dataset("matrix", data=matrix)
        file.create_dataset("col_attrs/CellID", data=np.asarray([f"c{i}" for i in range(6)], dtype="S4"))
        file.create_dataset("row_attrs/Gene", data=np.asarray([f"g{i}" for i in range(4)], dtype="S4"))
    store = PriorityStore.of_loom(classify_anndata_path(path))
    try:
        served = ad.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    order = _order(6)
    assert dict(served.obsm) == {}
    assert list(served.obs_names) == [f"c{i}" for i in order]
    np.testing.assert_array_equal(served.X, matrix.T[order])


def test_a_loom_matrix_reads_bounded_spans(tmp_path: Path) -> None:
    """A served chunk of the transposed matrix reads one block of the rows it needs, never the matrix."""
    from cellucid._served_formats import Transposed

    path = tmp_path / "data.loom"
    arrays = write_loom(path, n_cells=500, n_genes=7)
    with h5py.File(path) as file:
        presented = Transposed(file["matrix"])
        rows = np.asarray([400, 3, 250, 3])
        np.testing.assert_array_equal(presented[rows, slice(2, 5)], arrays["matrix"].T[rows, 2:5])
        np.testing.assert_array_equal(presented[10:20, slice(0, 7)], arrays["matrix"].T[10:20])


# =============================================================================
# 10x Cell Ranger
# =============================================================================


def test_an_outs_folder_is_served_with_its_analysis_in_priority_order(tmp_path: Path) -> None:
    folder = tmp_path / "outs"
    cells, umap, clusters = write_outs(folder)
    store = PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    try:
        served = ad.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    order = _order()
    assert list(served.obs_names) == [f"AAAC{i:06d}-1" for i in order]
    assert np.array_equal(served.obs[ORIGINAL_POSITION_COLUMN].to_numpy(), order)
    # scanpy's names: the var index from features/name, gene_ids, feature_types, the tags.
    assert list(served.var.columns) == ["gene_ids", "feature_types", "genome"]
    # Cell-major as stored: laid out gene-major, its values as stored.
    assert sparse.issparse(served.X) and served.X.format == "csc"
    np.testing.assert_array_equal(served.X.toarray(), cells.toarray()[order])
    expected = umap.copy()
    expected[-1] = np.nan
    np.testing.assert_array_equal(served.obsm["X_umap"], expected[order])
    labels = sorted({str(c) for c in clusters}, key=int)
    assert list(served.obs["gene_expression_graphclust"].cat.categories) == labels
    assert list(served.obs["gene_expression_graphclust"].astype(str)) == [str(c) for c in clusters[order]]


@pytest.mark.parametrize("name", ["tissue_positions.csv", "tissue_positions_list.csv"])
def test_a_space_ranger_folder_is_served_with_its_spots_where_they_are_on_the_tissue(tmp_path: Path, name: str) -> None:
    """The values of scanpy's ``read_visium``: the pixel's column, then its row; ``_list`` has no header line."""
    folder = tmp_path / "outs"
    write_outs(folder)
    pixels = np.random.default_rng(3).integers(100, 9000, (N_CELLS, 2))
    lines = [f"AAAC{i:06d}-1,1,0,{i},{row},{column}" for i, (row, column) in enumerate(pixels.tolist())]
    header = [] if "_list" in name else ["barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres"]
    (folder / "spatial").mkdir()
    # Every spot of the slide is listed, those off the tissue among them; the last one of the matrix is not.
    (folder / "spatial" / name).write_text("\n".join([*header, "TTTT-1,0,0,0,5,6", *lines[-2::-1]]) + "\n", encoding="utf-8")
    store = PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    try:
        served = ad.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    expected = pixels[:, ::-1].astype(np.float64)
    expected[-1] = np.nan
    np.testing.assert_array_equal(served.obsm["spatial"], expected[_order()])
    assert "X_umap" in served.obsm
    places = {"in_tissue": np.ones(N_CELLS), "array_row": np.zeros(N_CELLS), "array_col": np.arange(N_CELLS, dtype=np.float64)}
    for key, place in places.items():
        place[-1] = np.nan
        np.testing.assert_array_equal(served.obs[key].to_numpy(), place[_order()])


def test_a_space_ranger_folder_is_served_with_the_pictures_of_its_slide(tmp_path: Path) -> None:
    folder = tmp_path / "outs"
    write_outs(folder)
    with h5py.File(folder / "filtered_feature_bc_matrix.h5", "r+") as file:
        file.attrs["library_ids"] = np.asarray([b"slide 1"])
    (folder / "spatial").mkdir()
    picture = np.random.default_rng(4).integers(0, 256, (30, 20, 3), dtype=np.uint8)
    (folder / "spatial" / "tissue_hires_image.png").write_bytes(png_of(picture, kind=2, depth=8))
    # Cut short: said, and the rest of the folder is served.
    (folder / "spatial" / "tissue_lowres_image.png").write_bytes(png_of(picture, kind=2, depth=8)[:-40])
    factors = {"spot_diameter_fullres": 89.5, "tissue_hires_scalef": 0.17}
    (folder / "spatial" / "scalefactors_json.json").write_text(json.dumps(factors), encoding="utf-8")
    store = PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    try:
        ((note,), served) = store.notes, ad.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    assert (note.component, note.elements) == ("uns", ("uns['spatial']['slide 1']['images']['lowres']",))
    assert "spatial/tissue_lowres_image.png ends before its last chunk" in note.text
    slide = served.uns["spatial"]["slide 1"]
    assert {key: float(value) for key, value in slide["scalefactors"].items()} == factors
    assert list(slide["images"]) == ["hires"]
    np.testing.assert_array_equal(slide["images"]["hires"], picture)

    (folder / "spatial" / "scalefactors_json.json").write_text("[1, 2", encoding="utf-8")
    with refused("file-layout-refused"):
        PriorityStore.of_cell_ranger(classify_anndata_path(folder))


def test_the_bins_of_a_visium_hd_slide_are_served_where_they_are(tmp_path: Path) -> None:
    """Their table is Parquet, a row a bin of the whole slide, and the pixels are fractions."""
    pytest.importorskip("pyarrow")
    folder = tmp_path / "square_008um"
    write_outs(folder)
    pixels = np.random.default_rng(3).uniform(100, 9000, (N_CELLS, 2))
    (folder / "spatial").mkdir()
    pd.DataFrame({
        "barcode": ["s_008um_00000_00000-1", *(f"AAAC{i:06d}-1" for i in range(N_CELLS))][::-1],
        "in_tissue": np.asarray([0] + [1] * N_CELLS, dtype=np.uint8)[::-1],
        "array_row": np.arange(N_CELLS, -1, -1, dtype=np.uint32),
        "array_col": np.zeros(N_CELLS + 1, dtype=np.uint32),
        "pxl_row_in_fullres": [0.5, *pixels[:, 0]][::-1],
        "pxl_col_in_fullres": [0.5, *pixels[:, 1]][::-1],
    }).to_parquet(folder / "spatial" / "tissue_positions.parquet", index=False)
    store = PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    try:
        served = ad.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    np.testing.assert_array_equal(served.obsm["spatial"], pixels[:, ::-1][_order()])
    np.testing.assert_array_equal(served.obs["array_row"], (np.arange(N_CELLS) + 1)[_order()])
    assert served.obs["in_tissue"].tolist() == [1] * N_CELLS


def test_the_segmented_cells_of_a_slide_are_served_at_the_middle_of_their_outlines(tmp_path: Path) -> None:
    folder = tmp_path / "segmented_outputs"
    write_outs(folder)
    with h5py.File(folder / "filtered_feature_bc_matrix.h5", "r+") as file:
        del file["matrix/barcodes"]
        file["matrix/barcodes"] = np.asarray([f"cellid_{i + 1:09d}-1".encode() for i in range(N_CELLS)])
    (folder / "filtered_feature_bc_matrix.h5").rename(folder / "filtered_feature_cell_matrix.h5")
    square = [[0, 0], [4, 0], [4, 4], [0, 4], [0, 0]]

    def outline(cell: int) -> dict:
        ring = [[x + 10 * cell, y + 7] for x, y in (square if cell % 2 else square[::-1])]
        # The first with a hole: its right half without the middle.
        rings = [ring, [[12, 8], [14, 8], [14, 10], [12, 10], [12, 8]]] if cell == 1 else [ring]
        geometry = {"type": "Polygon", "coordinates": rings} if cell % 3 else {"type": "MultiPolygon", "coordinates": [rings]}
        return {"type": "Feature", "geometry": geometry, "properties": {"cell_id": cell}}

    # The last cell of the matrix has no outline; an outline is of no cell of the matrix.
    features = [outline(cell) for cell in [*range(1, N_CELLS), N_CELLS + 5]]
    (folder / "cell_segmentations.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": features}), encoding="utf-8")
    store = PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    try:
        served = ad.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    expected = np.column_stack([10.0 * np.arange(1, N_CELLS + 1) + 2, np.full(N_CELLS, 9.0)])
    expected[0, 0] = 10 + (16 * 2 - 4 * 3) / 12
    expected[-1] = np.nan
    np.testing.assert_allclose(served.obsm["spatial"], expected[_order()], rtol=1e-12)

    (folder / "cell_segmentations.geojson").write_text('{"features": [', encoding="utf-8")
    with refused("file-layout-refused"):
        PriorityStore.of_cell_ranger(classify_anndata_path(folder))


def test_a_visium_hd_slide_is_refused_naming_the_folder_of_each_resolution(tmp_path: Path) -> None:
    folders = [tmp_path / "outs" / "binned_outputs" / f"square_{size}um" for size in ("002", "008")]
    for folder in folders:
        write_outs(folder)
    with pytest.raises(ArgumentError) as refusal:
        PriorityStore.of_cell_ranger(classify_anndata_path(tmp_path / "outs"))
    assert refusal.value.code == "folder-several-samples"
    assert all(str(folder) in str(refusal.value) for folder in folders)


@pytest.mark.parametrize("table_name", ["cells.csv.gz", "cells.csv", "cells.parquet"])
def test_a_xenium_folder_is_served_with_its_cells_where_they_are_in_the_tissue(tmp_path: Path, table_name: str) -> None:
    if table_name == "cells.parquet":
        pytest.importorskip("pyarrow")
    folder = tmp_path / "region"
    cells, table = write_xenium(folder, table_name=table_name)
    (folder / "morphology_focus").mkdir()
    (folder / "morphology_focus" / "ch0000_dapi.ome.tif").write_bytes(b"II*\x00")
    store = PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    try:
        import mudata

        served = mudata.read_zarr(_dump(store, tmp_path / "served.zarr"))
        notes = store.notes
    finally:
        store.close()
    order = _order()
    listed = table.iloc[:-1].reindex(table.index[order])
    np.testing.assert_array_equal(served.obsm["spatial"], listed[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float64))
    np.testing.assert_array_equal(served.obs["nucleus_area"], listed["nucleus_area"].to_numpy(dtype=np.float64))
    assert list(served.obs["segmentation_method"].cat.categories) == ["Boundary stain", "Nucleus, expanded"]
    assert served.obs["segmentation_method"].astype(object).where(served.obs["segmentation_method"].notna(), None).tolist() == listed["segmentation_method"].where(listed["segmentation_method"].notna(), None).tolist()
    # Its unit is the micrometer, kept under the region's name.
    assert served.uns["spatial"] == {"Slide_1": {"images": {}, "scalefactors": {"microns_per_pixel": 1.0}}}
    # The control probes are no genes.
    np.testing.assert_array_equal(served.mod["Gene Expression"].X.toarray(), cells.toarray()[order][:, :12])
    assert set(served.mod) == {"Gene Expression", "Negative Control Probe"}
    # The photograph is not read, which is said.
    assert [(note.component, note.reason, note.elements) for note in notes] == [("uns", "values-not-stored", ("morphology_focus/ch0000_dapi.ome.tif",))]


def test_a_xenium_table_without_the_places_of_the_cells_is_refused(tmp_path: Path) -> None:
    folder = tmp_path / "region"
    _, table = write_xenium(folder)
    table.drop(columns="x_centroid").to_csv(folder / "cells.csv.gz")
    with refused("file-layout-refused"):
        PriorityStore.of_cell_ranger(classify_anndata_path(folder))


def test_a_parquet_table_is_read_by_the_types_it_states(tmp_path: Path) -> None:
    pa = pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq

    from cellucid._parquet import read_parquet_table

    path = tmp_path / "cells.parquet"
    pq.write_table(pa.table({
        "cell_id": pa.array([1, 2, 3], pa.int32()),
        "count": pa.array([4, None, 6], pa.uint32()),
        "identifier": pa.array([2**60 + 1, 5, None], pa.int64()),
        "drawn": pa.array([True, None, False]),
        "batch": pa.array(["1", "", None]),
    }), path)
    table = read_parquet_table(path, "cells.parquet")
    assert table["cell_id"].tolist() == ["1", "2", "3"]
    np.testing.assert_array_equal(table["count"], [4.0, np.nan, 6.0])
    held = {name: [None if pd.isna(value) else value for value in table[name].astype(object)] for name in ("identifier", "drawn", "batch")}
    assert held == {"identifier": [str(2**60 + 1), "5", None], "drawn": ["true", None, "false"], "batch": ["1", None, None]}

    path.write_bytes(path.read_bytes()[:-20])
    with refused("file-layout-refused"):
        read_parquet_table(path, "cells.parquet")


def test_a_folder_of_several_runs_is_refused_naming_each(tmp_path: Path) -> None:
    folder = tmp_path / "runs"
    for sample in ("S1", "S2"):
        write_outs(folder / sample / "outs")
    with pytest.raises(ArgumentError) as refused:
        PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    assert refused.value.code == "folder-several-samples"
    assert str(folder / "S1" / "outs") in str(refused.value) and str(folder / "S2" / "outs") in str(refused.value)
    # What lies below one run is part of it.
    write_outs(folder / "S1" / "outs" / "earlier")
    PriorityStore.of_cell_ranger(classify_anndata_path(folder / "S1" / "outs")).close()


def test_several_feature_types_are_modalities_each_a_window_of_the_matrix(tmp_path: Path) -> None:
    mudata = pytest.importorskip("mudata")
    folder = tmp_path / "outs"
    cells, _, _ = write_outs(folder, types=(("Gene Expression", 12), ("Antibody Capture", 4)))
    store = PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    try:
        assert store.layout == "mudata"
        contents = store.contents()
        served = mudata.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    order = _order()
    assert list(served.mod) == ["Gene Expression", "Antibody Capture"]
    assert contents.modalities is not None and set(contents.modalities) == {"Gene Expression", "Antibody Capture"}
    dense = cells.toarray()[order]
    np.testing.assert_array_equal(served.mod["Gene Expression"].X.toarray(), dense[:, :12])
    np.testing.assert_array_equal(served.mod["Antibody Capture"].X.toarray(), dense[:, 12:])
    assert list(served.mod["Antibody Capture"].var_names) == [f"Ant{j}" for j in range(4)]
    for name in served.mod:
        assert np.array_equal(placement_map(served.obsmap[name]), np.arange(1, N_CELLS + 1))


def test_a_matrix_alone_is_served_with_an_empty_obsm(tmp_path: Path) -> None:
    # Its projections are in the outs/ folder beside it; alone it opens with
    # nothing drawn, its feature types each a modality.
    mudata = pytest.importorskip("mudata")
    path = tmp_path / "filtered_feature_bc_matrix.h5"
    cells = write_cell_ranger(path)
    store = PriorityStore.of_cell_ranger(classify_anndata_path(path))
    try:
        served = mudata.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    order = _order()
    # mudata keeps each modality's mask of measured cells in obsm; nothing else is there.
    assert set(served.obsm) == set(served.mod)
    assert list(served.obs_names) == [f"AAAC{i:06d}-1" for i in order]
    np.testing.assert_array_equal(served.mod["Gene Expression"].X.toarray(), cells.toarray()[order][:, :12])
    for name in served.mod:
        assert dict(served.mod[name].obsm) == {}


def test_cells_stored_unsorted_are_cut_into_feature_types_all_the_same(tmp_path: Path) -> None:
    # A feature type is a set of columns the layout takes (gene-major, by
    # column), not a run of each cell's entries: a cell whose entries are
    # stored out of order is served as any other.
    mudata = pytest.importorskip("mudata")
    folder = tmp_path / "outs"
    cells, _, _ = write_outs(folder, types=(("Gene Expression", 12), ("Antibody Capture", 4)))
    with h5py.File(folder / "filtered_feature_bc_matrix.h5", "r+") as file:
        indices = file["matrix/indices"][()]
        data = file["matrix/data"][()]
        pointers = file["matrix/indptr"][()]
        row = next(r for r in range(N_CELLS) if pointers[r + 1] - pointers[r] >= 2)
        indices[pointers[row] : pointers[row + 1]] = indices[pointers[row] : pointers[row + 1]][::-1]
        data[pointers[row] : pointers[row + 1]] = data[pointers[row] : pointers[row + 1]][::-1]
        file["matrix/indices"][...] = indices
        file["matrix/data"][...] = data
    store = PriorityStore.of_cell_ranger(classify_anndata_path(folder))
    try:
        served = mudata.read_zarr(_dump(store, tmp_path / "served.zarr"))
    finally:
        store.close()
    dense = cells.toarray()[_order()]
    np.testing.assert_array_equal(served.mod["Gene Expression"].X.toarray(), dense[:, :12])
    np.testing.assert_array_equal(served.mod["Antibody Capture"].X.toarray(), dense[:, 12:])


# =============================================================================
# The server
# =============================================================================


@pytest.mark.parametrize("kind", ["loom", "tenx-outs", "xenium-outs", "h5mu"])
def test_the_server_serves_a_foreign_file_through_the_store_in_priority_order(tmp_path: Path, kind: str) -> None:
    if kind == "loom":
        path = tmp_path / "data.loom"
        write_loom(path)
    elif kind == "tenx-outs":
        path = tmp_path / "outs"
        write_outs(path)
    elif kind == "xenium-outs":
        path = tmp_path / "region"
        write_xenium(path)
    else:
        pytest.importorskip("mudata")
        path = tmp_path / "data.h5mu"
        mudata_object().write_h5mu(path)
    server = AnnDataServer(path, port=0, quiet=True, dataset_id="d", dataset_name="D", serve_web_ui=False)
    try:
        store = server._served.priority
        assert store is not None
        expected_kind = "mudata-zarr" if kind in ("h5mu", "xenium-outs") else "zarr"
        assert server._served.kind == expected_kind
        document = server._datasets_document()["datasets"][0]
        # A file has a version; nothing tells a folder's from a later one.
        version = {} if path.is_dir() else {"version": store.version}
        assert document["anndata"]["file"] == {"url": "_cellucid/anndata/d.zarr/", "kind": expected_kind, "layout": "folder", **version}
        assert (store.version is None) == path.is_dir()
        # What the store holds is known before the browser opens it (the launch choices are checked).
        assert server.contents is not None and server.contents.n_obs == N_CELLS
        assert server.server_info["n_cells"] == N_CELLS
        status, _, body = server.answer_request("GET", "_cellucid/anndata/d.zarr/.zmetadata", None)
        assert status == 200
        assert f"obs/{ORIGINAL_POSITION_COLUMN}/.zarray" in json.loads(body)["metadata"]
        status, _, body = server.answer_request("GET", f"_cellucid/anndata/d.zarr/obs/{ORIGINAL_POSITION_COLUMN}/0", None)
        assert (status, body) == (200, store.get(f"obs/{ORIGINAL_POSITION_COLUMN}/0"))
    finally:
        server.stop()
    assert not store._finalizer.alive
