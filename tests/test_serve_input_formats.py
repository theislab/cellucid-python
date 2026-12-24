"""``cellucid serve`` serves every format of the input format registry by path.

The browser reads every format itself (``input_formats.json``), so a server
names the format with the registry's id (``anndata.file.kind``), serves the
bytes -- one file with exact ranges, sent by the kernel; a Zarr store folder
key by key; a folder of files file by file, listed because a browser cannot
list a folder -- and reports cell and gene counts only where it can read them
from metadata (null for an R object, a MatrixMarket folder, a Loom or 10x
file: the browser learns them when it opens the data).
"""

from __future__ import annotations

import gzip
import http.client
import json
import shutil
import sys
import zipfile
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import zarr
from _mudata_maps import with_column_maps
from _refusals import refused

from cellucid._anndata_files import (
    browser_undecodable,
    classify_anndata_path,
    folder_format_of_paths,
    read_anndata_contents,
    read_cellucid_identity,
)
from cellucid._file_versions import path_version
from cellucid.anndata_server import AnnDataServer
from cellucid.cli import _detect_data_format


def _write(path: Path, data: bytes) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


def _loom(path: Path) -> Path:
    with h5py.File(path, "w") as file:
        file.create_dataset("matrix", data=np.arange(12, dtype=np.float32).reshape(3, 4))
        file.create_group("row_attrs").create_dataset("Gene", data=np.array([b"a", b"b", b"c"]))
        file.create_group("col_attrs").create_dataset("CellID", data=np.array([b"1", b"2", b"3", b"4"]))
        file.attrs["LOOM_SPEC_VERSION"] = "3.0.0"
    return path


def _tenx_h5(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as file:
        file.attrs["filetype"] = "matrix"
        file.attrs["version"] = 2
        matrix = file.create_group("matrix")
        matrix.create_dataset("barcodes", data=np.array([b"AAAC-1", b"AAAG-1"]))
        matrix.create_dataset("data", data=np.array([1, 2], dtype=np.int32))
        matrix.create_dataset("indices", data=np.array([0, 1], dtype=np.int64))
        matrix.create_dataset("indptr", data=np.array([0, 1, 2], dtype=np.int64))
        matrix.create_dataset("shape", data=np.array([2, 2], dtype=np.int32))
        features = matrix.create_group("features")
        features.create_dataset("id", data=np.array([b"ENSG1", b"ENSG2"]))
        features.create_dataset("name", data=np.array([b"G1", b"G2"]))
        features.create_dataset("feature_type", data=np.array([b"Gene Expression", b"Gene Expression"]))
    return path


def _mudata_h5mu(path: Path) -> Path:
    """A MuData store written the way mudata writes one (no mudata needed)."""
    from anndata.io import write_elem

    rng = np.random.default_rng(3)
    obs_names = pd.Index([f"c{i}" for i in range(6)], dtype=object)
    rna = ad.AnnData(
        X=rng.random((6, 4)).astype(np.float32),
        obs=pd.DataFrame({"leiden": pd.Categorical(list("aabbcc"))}, index=obs_names),
        var=pd.DataFrame(index=pd.Index([f"g{i}" for i in range(4)], dtype=object)),
    )
    adt = ad.AnnData(
        X=rng.random((6, 2)).astype(np.float32),
        obs=pd.DataFrame(index=obs_names),
        var=pd.DataFrame(index=pd.Index(["CD3", "CD4"], dtype=object)),
    )
    adt.obsm["X_umap"] = rng.random((6, 2)).astype(np.float32)
    with h5py.File(path, "w", userblock_size=512) as file:
        file.attrs["encoding-type"] = "MuData"
        file.attrs["encoding-version"] = "0.1.0"
        file.attrs["axis"] = 0
        write_elem(file, "obs", pd.DataFrame(index=obs_names))
        write_elem(file, "var", pd.DataFrame(index=pd.Index([*rna.var_names, *adt.var_names], dtype=object)))
        write_elem(file, "obsm", {"X_umap": rng.random((6, 2)).astype(np.float32), "rna": np.ones(6, bool), "prot": np.ones(6, bool)})
        mod = file.create_group("mod")
        write_elem(mod, "prot", adt)
        write_elem(mod, "rna", rna)
        mod.attrs["mod-order"] = ["prot", "rna"]
        write_elem(file, "uns", {"cellucid": {"id": "cite-demo", "name": "CITE demo"}})
    return path


def _mtx_folder(folder: Path, prefix: str = "", *, features: str = "features") -> Path:
    _write(folder / f"{prefix}matrix.mtx.gz", gzip.compress(
        b"%%MatrixMarket matrix coordinate integer general\n2 3 2\n1 1 4\n2 3 1\n"
    ))
    _write(folder / f"{prefix}barcodes.tsv.gz", gzip.compress(b"AAAC-1\nAAAG-1\nAAAT-1\n"))
    _write(folder / f"{prefix}{features}.tsv.gz", gzip.compress(b"ENSG1\tA\tGene Expression\nENSG2\tB\tGene Expression\n"))
    return folder


def _spatialdata(path: Path, zarr_format: int = 3, *, says_so: bool = True) -> Path:
    """A SpatialData store of one table and one region, whose shapes are a file of its own; ``says_so``: as spatialdata
    marks its root since its version 0.3."""
    attributes = {"spatialdata_attrs": {"version": "0.2"}} if says_so else {}
    root = zarr.open_group(path, mode="w", zarr_format=zarr_format, attributes=attributes)  # type: ignore[arg-type]
    root.create_group("tables")
    root.create_group("shapes/cells")
    table = ad.AnnData(np.eye(3, dtype=np.float32))
    table.uns["spatialdata_attrs"] = {"region": "cells", "region_key": "region", "instance_key": "instance_id"}
    with ad.settings.override(zarr_write_format=zarr_format):
        table.write_zarr(path / "tables" / "table")
    _write(path / "shapes" / "cells" / "shapes.parquet", b"PAR1" + bytes(range(200)) + b"PAR1")
    return path


def _rds(path: Path) -> Path:
    # saveRDS output: a gzip stream of R's XDR serialization. The server never
    # parses it, so the header is enough to name it; GEO gzips it once more.
    return _write(path, gzip.compress(b"X\n\x00\x00\x00\x03" + bytes(64)))


@contextmanager
def _serving(path: Path, **identity: str) -> Iterator[tuple[AnnDataServer, str, int]]:
    server = AnnDataServer(
        path,
        host="127.0.0.1",
        port=0,
        quiet=True,
        serve_web_ui=False,
        **({"dataset_name": "Served", "dataset_id": "served"} | identity),
    )
    server.start_background()
    assert server._server is not None
    host, port = server._server.server_address[:2]
    try:
        yield server, host, port
    finally:
        server.stop()


def _get(host: str, port: int, path: str, headers: dict[str, str] | None = None) -> tuple[int, dict[str, str], bytes]:
    connection = http.client.HTTPConnection(host, port, timeout=10)
    try:
        connection.request("GET", path, headers=headers or {})
        response = connection.getresponse()
        return response.status, dict(response.getheaders()), response.read()
    finally:
        connection.close()


# =============================================================================
# Classification
# =============================================================================


@pytest.mark.parametrize(
    ("make", "kind", "layout", "ending"),
    [
        (lambda tmp: _loom(tmp / "cells.loom"), "loom", "file", ".loom"),
        (lambda tmp: _tenx_h5(tmp / "filtered_feature_bc_matrix.h5"), "tenx-h5", "file", ".h5"),
        (lambda tmp: _mudata_h5mu(tmp / "cite.h5mu"), "h5mu", "file", ".h5mu"),
        # The root says MuData whatever the name says.
        (lambda tmp: _mudata_h5mu(tmp / "cite.h5"), "h5mu", "file", ".h5mu"),
        (lambda tmp: _rds(tmp / "pbmc.rds"), "rds", "file", ".rds"),
        (lambda tmp: _write(tmp / "GSM1_obj.rds.gz", gzip.compress(gzip.compress(b"X\n"))), "rds", "file", ".rds.gz"),
        (lambda tmp: _rds(tmp / "objects.RData"), "rda", "file", ".rdata"),
        (lambda tmp: _rds(tmp / "objects.rda.gz"), "rda", "file", ".rda.gz"),
    ],
)
def test_every_registry_file_format_is_named_by_its_registry_id(
    tmp_path: Path, make, kind: str, layout: str, ending: str
) -> None:
    path = make(tmp_path)
    store = classify_anndata_path(path)
    assert (store.kind, store.layout, store.ending) == (kind, layout, ending)
    assert _detect_data_format(path) == kind


def test_an_h5ad_named_h5_is_an_h5ad_by_its_root(tmp_path: Path) -> None:
    path = tmp_path / "cells.h5"
    ad.AnnData(X=np.ones((2, 2), np.float32)).write_h5ad(path)
    store = classify_anndata_path(path)
    assert (store.kind, store.ending) == ("h5ad", ".h5ad")


def test_folders_are_named_by_their_files(tmp_path: Path) -> None:
    mtx = classify_anndata_path(_mtx_folder(tmp_path / "filtered_feature_bc_matrix"))
    assert (mtx.kind, mtx.layout) == ("mtx", "folder")
    assert mtx.files == ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")

    # GEO names each sample's files with its accession.
    geo = classify_anndata_path(
        _mtx_folder(tmp_path / "geo", "GSM4567_PBMC_", features="genes")
    )
    assert geo.kind == "mtx"

    outs = tmp_path / "outs"
    _tenx_h5(outs / "filtered_feature_bc_matrix.h5")
    _write(outs / "analysis" / "umap" / "2_components" / "projection.csv", b"Barcode,UMAP-1,UMAP-2\n")
    _write(outs / ".DS_Store", b"")
    store = classify_anndata_path(outs)
    assert (store.kind, store.layout) == ("tenx-outs", "folder")
    assert store.files == (
        "analysis/umap/2_components/projection.csv",
        "filtered_feature_bc_matrix.h5",
    )

    zarr_folder = tmp_path / "store.zarr"
    ad.AnnData(X=np.ones((2, 2), np.float32)).write_zarr(zarr_folder)
    assert classify_anndata_path(zarr_folder).kind == "zarr"
    assert classify_anndata_path(zarr_folder).files is None

    empty = tmp_path / "nothing"
    _write(empty / "notes.txt", b"")
    with refused("argument-folder-format"):
        classify_anndata_path(empty)


@pytest.mark.skipif(sys.platform == "win32", reason="making a link takes a right on Windows")
def test_a_folder_served_as_it_is_holds_its_files_itself(tmp_path: Path) -> None:
    folder = _mtx_folder(tmp_path / "sample")
    (folder / "names").mkdir()
    (folder / "barcodes.tsv.gz").rename(folder / "names" / "barcodes.tsv.gz")
    (folder / "barcodes.tsv.gz").symlink_to(folder / "names" / "barcodes.tsv.gz")
    with _serving(folder) as (server, _, _):
        assert server._served.kind == "mtx"
    # A file linked from elsewhere would be listed to the viewer, and then not found.
    other = _write(tmp_path / "other" / "genes.tsv.gz", b"")
    (folder / "features.tsv.gz").unlink()
    (folder / "features.tsv.gz").symlink_to(other)
    with refused("argument-folder-link") as refusal, _serving(folder):
        pass
    assert str(other) in str(refusal.value)


def test_the_folder_rule_is_the_web_apps(tmp_path: Path) -> None:
    # Cases of the web app's folderFormatOfPaths (input-formats.js).
    assert folder_format_of_paths(["x.zarr/.zgroup"]) == "zarr"
    assert folder_format_of_paths(["outs/filtered_feature_bc_matrix.h5", "outs/matrix.mtx.gz"]) == "tenx-outs"
    assert folder_format_of_paths(["region/cell_feature_matrix.h5", "region/experiment.xenium", "region/cell_feature_matrix/matrix.mtx.gz"]) == "xenium-outs"
    assert folder_format_of_paths(["f/matrix.mtx"]) == "mtx"
    assert folder_format_of_paths(["f/GSM1_matrix.mtx.gz", "f/GSM1_barcodes.tsv.gz"]) == "mtx"
    assert folder_format_of_paths(["f/GSM1-matrix.mtx.gz", "f/GSM1-features.tsv.gz"]) == "mtx"
    # Any .mtx file, whatever its producer named it, compared without case.
    assert folder_format_of_paths(["f/GSE158055_covid19_counts.mtx.gz", "f/GSE158055_covid19_features.tsv.gz"]) == "mtx"
    assert folder_format_of_paths(["f/cells_x_genes.MTX"]) == "mtx"
    assert folder_format_of_paths(["f/notes.mtx.txt", "f/.mtx"]) is None
    # A sci-RNA-seq3 matrix under a .txt name (GEO GSE119945), as the web app
    # tells it on this computer and from a link; any other .txt is no matrix.
    assert folder_format_of_paths(["f/GSE119945_gene_count.txt.gz", "f/GSE119945_cell_annotate.csv.gz"]) == "mtx"
    assert folder_format_of_paths(["f/GSE1_gene_count.run_13.TXT"]) == "mtx"
    assert folder_format_of_paths(["f/GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz"]) is None
    assert folder_format_of_paths(["f/notes.txt"]) is None


def test_contents_and_identity_are_read_only_where_python_can_read_them(tmp_path: Path) -> None:
    rds = classify_anndata_path(_rds(tmp_path / "pbmc.rds"))
    assert read_anndata_contents(rds) is None
    assert read_cellucid_identity(rds) == (None, None)
    assert browser_undecodable(rds) == []
    loom = classify_anndata_path(_loom(tmp_path / "cells.loom"))
    assert read_anndata_contents(loom) is None

    mudata = classify_anndata_path(_mudata_h5mu(tmp_path / "cite.h5mu"))
    contents = read_anndata_contents(mudata)
    assert contents is not None and contents.modalities is not None
    assert list(contents.modalities) == ["prot", "rna"]
    assert (contents.n_obs, contents.n_vars) == (6, 4)  # rna is the default modality
    assert {"rna:leiden", "rna:measured", "prot:measured"} <= contents.obs_columns
    assert set(contents.obsm) == {"X_umap", "prot:X_umap"}
    assert read_cellucid_identity(mudata) == ("cite-demo", "CITE demo")


@pytest.mark.parametrize("container", ["h5mu", "zarr"])
def test_a_modality_with_no_matrix_has_no_x_and_neither_has_a_root_that_opens_with_it(tmp_path: Path, container: str) -> None:
    mudata = pytest.importorskip("mudata")
    names = [f"c{i}" for i in range(6)]
    bare = ad.AnnData(obs=pd.DataFrame(index=names), var=pd.DataFrame(index=["CD3", "CD4"]), obsm={"X_umap": np.zeros((6, 2))})
    full = ad.AnnData(X=np.ones((6, 3), np.float32), obs=pd.DataFrame(index=names), var=pd.DataFrame(index=["g0", "g1", "g2"]))
    # anndata writes the X of a modality with none as its null element; rna is the modality a MuData opens with.
    for name, modalities, expected in (
        ("bare-rna", {"rna": bare, "prot": full}, {"rna": False, "prot": True}),
        ("bare-adt", {"rna": full, "adt": bare.copy()}, {"rna": True, "adt": False}),
    ):
        path = tmp_path / f"{name}.{'h5mu' if container == 'h5mu' else 'zarr'}"
        data = mudata.MuData(modalities)
        if container == "h5mu":
            data.write_h5mu(path)
        else:
            data.write_zarr(path)
        contents = read_anndata_contents(classify_anndata_path(path))
        assert contents is not None and contents.modalities is not None
        assert {key: value.has_x for key, value in contents.modalities.items()} == expected, name
        assert contents.has_x is expected["rna"], name


def test_an_identity_that_cannot_be_read_is_needed_only_where_the_caller_names_none(
    tmp_path: Path,
) -> None:
    """A damaged ``uns['cellucid']`` id or name refuses the store unless the
    caller names that field itself (cellucid-r's
    ``test-viewer-robustness.R`` holds the same store to the same rule)."""
    import cellucid

    rng = np.random.default_rng(0)
    adata = ad.AnnData(
        X=rng.random((6, 3)).astype(np.float32),
        obs=pd.DataFrame(index=[f"c{i}" for i in range(6)]),
        var=pd.DataFrame(index=["g1", "g2", "g3"]),
    )
    adata.obsm["X_umap"] = rng.random((6, 2)).astype(np.float32)
    path = tmp_path / "f.zarr"
    cellucid.prepare(path, format="zarr", data=adata, dataset_id="orig", dataset_name="Orig")
    # Its value's chunk damaged: the metadata every reader walks is intact.
    (path / "uns" / "cellucid" / "id" / "0").write_bytes(b"not a zlib stream")
    store = classify_anndata_path(path)

    def serve(**identity: str) -> AnnDataServer:
        return AnnDataServer(path, host="127.0.0.1", port=0, quiet=True, serve_web_ui=False, **identity)

    with refused("argument-file-identity"):
        read_cellucid_identity(store)
    with refused("argument-file-identity"):
        serve()
    with refused("argument-file-identity"):
        serve(dataset_name="F")
    assert read_cellucid_identity(store, named=["id"]) == (None, "Orig")
    server = serve(dataset_id="f")
    try:
        assert (server.dataset_id, server.dataset_name) == ("f", "Orig")
    finally:
        server.stop()
    (path / "uns" / "cellucid" / "name" / "0").write_bytes(b"not a zlib stream")
    with refused("argument-file-identity"):
        serve(dataset_id="f")
    server = serve(dataset_id="f", dataset_name="F")
    try:
        assert (server.dataset_id, server.dataset_name) == ("f", "F")
    finally:
        server.stop()


def test_a_mudata_that_shares_features_is_refused_with_what_to_do(tmp_path: Path) -> None:
    path = _mudata_h5mu(tmp_path / "axis.h5mu")
    with h5py.File(path, "r+") as file:
        file.attrs["axis"] = 1
    with refused("argument-mudata-axis"):
        read_anndata_contents(classify_anndata_path(path))


# =============================================================================
# Serving
# =============================================================================


def test_an_r_object_is_served_as_its_bytes_with_ranges_and_null_counts(tmp_path: Path) -> None:
    path = _write(tmp_path / "GSM1_seurat.rds.gz", gzip.compress(gzip.compress(b"X\n" + bytes(4000))))
    with _serving(path) as (server, host, port):
        listing = json.loads(_get(host, port, "/_cellucid/datasets")[2])
        file = listing["datasets"][0]["anndata"]["file"]
        assert file == {
            "url": "_cellucid/anndata/served.rds.gz",
            "kind": "rds",
            "layout": "file",
            "size": path.stat().st_size,
            "etag": path_version(path)[1],
        }
        health = json.loads(_get(host, port, "/_cellucid/health")[2])
        assert health["format"] == "rds"
        assert (health["n_cells"], health["n_genes"]) == (None, None)
        status, headers, body = _get(host, port, f"/{file['url']}", {"Range": "bytes=0-9"})
        assert status == 206
        assert headers["Content-Range"] == f"bytes 0-9/{path.stat().st_size}"
        assert body == path.read_bytes()[:10]


@pytest.mark.parametrize(("zarr_format", "says_so"), [(3, True), (2, True), (2, False)])
def test_a_spatialdata_store_is_told_by_its_root_and_served_as_it_is(tmp_path: Path, zarr_format: int, says_so: bool) -> None:
    """The browser asks which table opens and reads the store in place, the shapes' own file too, in parts."""
    path = _spatialdata(tmp_path / "slide.zarr", zarr_format, says_so=says_so)
    store = classify_anndata_path(path)
    assert (store.kind, store.layout, store.zarr_format) == ("spatialdata", "folder", zarr_format)
    assert classify_anndata_path(path / "tables" / "table").kind == "zarr"
    archive = Path(shutil.make_archive(str(tmp_path / "slide.zarr"), "zip", tmp_path, "slide.zarr"))
    assert (classify_anndata_path(archive).kind, classify_anndata_path(archive).zip_root) == ("spatialdata", "slide.zarr")
    with _serving(path) as (_server, host, port):
        file = json.loads(_get(host, port, "/_cellucid/datasets")[2])["datasets"][0]["anndata"]["file"]
        assert (file["kind"], file["layout"]) == ("spatialdata", "folder")
        status, _headers, body = _get(host, port, f"/{file['url']}{'zarr.json' if zarr_format == 3 else '.zmetadata'}")
        document = json.loads(body)
        held = document["consolidated_metadata"]["metadata"] if zarr_format == 3 else document["metadata"]
        assert status == 200
        assert {"tables/table/X" if zarr_format == 3 else "tables/table/X/.zarray"} <= set(held)
        shapes = path / "shapes" / "cells" / "shapes.parquet"
        status, headers, body = _get(host, port, f"/{file['url']}shapes/cells/shapes.parquet", {"Range": "bytes=4-13"})
        assert (status, headers["Content-Range"]) == (206, f"bytes 4-13/{shapes.stat().st_size}")
        assert body == shapes.read_bytes()[4:14]


@pytest.mark.parametrize("prefix", ["", "GSM4567_"])
def test_a_matrix_market_folder_lists_its_files_and_serves_each(tmp_path: Path, prefix: str) -> None:
    folder = _mtx_folder(tmp_path / "sample", prefix)
    with _serving(folder) as (_server, host, port):
        file = json.loads(_get(host, port, "/_cellucid/datasets")[2])["datasets"][0]["anndata"]["file"]
        assert file["url"] == "_cellucid/anndata/served/"
        assert (file["kind"], file["layout"]) == ("mtx", "folder")
        assert file["files"] == [
            {"path": name, "size": (folder / name).stat().st_size, "etag": path_version(folder / name)[1]}
            for name in sorted(path.name for path in folder.iterdir())
        ]
        for entry in file["files"]:
            status, headers, body = _get(host, port, f"/{file['url']}{entry['path']}")
            assert status == 200
            assert body == (folder / entry["path"]).read_bytes()
            # Each file's bytes are answered with the validator listed for it.
            assert headers["ETag"] == entry["etag"]
        assert _get(host, port, f"/{file['url']}../served/x")[0] == 404
        assert _get(host, port, f"/{file['url']}missing.tsv.gz")[0] == 404


def test_a_cell_ranger_outs_folder_is_served_with_its_analysis_in_priority_order(tmp_path: Path) -> None:
    outs = tmp_path / "outs"
    _tenx_h5(outs / "filtered_feature_bc_matrix.h5")
    _write(outs / "analysis" / "umap" / "2_components" / "projection.csv", b"Barcode,UMAP-1,UMAP-2\nAAAC-1,0,1\n")
    with _serving(outs) as (server, host, port):
        file = json.loads(_get(host, port, "/_cellucid/datasets")[2])["datasets"][0]["anndata"]["file"]
        # The matrix and its analysis, as the browser presents the folder, cells in priority order
        # (tests/test_served_foreign_formats.py checks every value).
        assert (file["kind"], file["layout"]) == ("zarr", "folder")
        assert server.contents is not None and "X_umap" in server.contents.obsm
        status, _headers, body = _get(host, port, f"/{file['url']}obsm/X_umap/.zarray")
        assert status == 200 and json.loads(body)["shape"] == [2, 2]


def test_a_mudata_names_itself_and_is_served_with_its_counts(tmp_path: Path) -> None:
    path = _mudata_h5mu(tmp_path / "cite.h5mu")
    server = AnnDataServer(path, host="127.0.0.1", port=0, quiet=True, serve_web_ui=False)
    assert (server.dataset_id, server.dataset_name) == ("cite-demo", "CITE demo")
    # Not written by prepare(): served as a MuData Zarr store in priority order.
    assert server._datasets_document()["datasets"][0]["anndata"]["file"]["url"] == (
        "_cellucid/anndata/cite-demo.zarr/"
    )
    assert (server.server_info["n_cells"], server.server_info["n_genes"]) == (6, 4)
    assert server.server_info["format"] == "mudata-zarr"
    server.stop()


def test_a_format_python_cannot_read_is_named_after_its_file(tmp_path: Path) -> None:
    server = AnnDataServer(_rds(tmp_path / "pbmc.rds"), host="127.0.0.1", port=0, quiet=True, serve_web_ui=False)
    try:
        assert (server.dataset_id, server.dataset_name) == ("pbmc", "pbmc.rds")
    finally:
        server.stop()


def test_a_zipped_mudata_zarr_is_named_by_its_root(tmp_path: Path) -> None:
    archive = tmp_path / "cite.zarr.zip"
    with zipfile.ZipFile(archive, "w") as file:
        file.writestr("cite.zarr/.zgroup", '{"zarr_format":2}')
        file.writestr("cite.zarr/.zattrs", '{"encoding-type":"MuData","axis":0}')
    store = classify_anndata_path(archive)
    assert (store.kind, store.layout, store.zip_root) == ("mudata-zarr", "zip", "cite.zarr")


@pytest.mark.parametrize("maps", ["numbers", "columns"])
def test_an_in_memory_mudata_is_served_from_a_snapshot_in_priority_order(maps: str) -> None:
    """A MuData object is served as its file would be (a MuData Zarr store in
    priority order), from a snapshot, as an AnnData object is: nothing
    written to disk but the layouts in the store's scratch folder, removed
    with the server; its maps in either form mudata gives them (:mod:`_mudata_maps`)."""
    import mudata
    rng = np.random.default_rng(5)
    names = pd.Index([f"c{i}" for i in range(8)], dtype=object)
    rna = ad.AnnData(X=rng.random((8, 3)).astype(np.float32), obs=pd.DataFrame(index=names))
    rna.obsm["X_umap"] = rng.random((8, 2)).astype(np.float32)
    adt = ad.AnnData(X=rng.random((8, 2)).astype(np.float32), obs=pd.DataFrame(index=names))
    adt.var_names = ["CD3", "CD4"]
    mdata = mudata.MuData({"rna": rna, "prot": adt})
    mdata.obsm["X_umap"] = rng.random((8, 2)).astype(np.float32)
    if maps == "columns":
        with_column_maps(mdata)
    server = AnnDataServer(
        mdata,
        host="127.0.0.1",
        port=0,
        quiet=True,
        serve_web_ui=False,
        dataset_name="CITE",
        dataset_id="cite",
        modality="prot",
    )
    try:
        store = server._served.priority
        assert store is not None and store.layout == "mudata"
        assert (server._served.kind, server._served.layout) == ("mudata-zarr", "folder")
        assert (server.server_info["n_cells"], server.server_info["format"]) == (8, "mudata-zarr")
        assert server.defaults["modality"] == "prot"
        contents = store.contents()
        assert contents is not None and set(contents.modalities or {}) == {"rna", "prot"}
        store.laid_out()
        folder = store._folder.folder
        assert folder is not None and folder.exists()
    finally:
        server.stop()
    assert not folder.exists()
