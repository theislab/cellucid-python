"""The images of tissue sections, from ``data`` or ``spatial=`` to the file.

Scanpy and squidpy keep them in ``uns['spatial']``, the web app draws them from
there (``assets/js/data/anndata/reader/tissue.js`` in ``cellucid``), and
``prepare()`` writes them there: as the bytes the web app draws of them, in
chunks it reads a part of, with no opacity, and nothing else of a section than
its images and scale factors. A full-resolution image is written only when
asked for, with halved copies of itself.
"""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import zarr

from cellucid import prepare
from cellucid.prepare_data._data import Note

CELLS = 6
IDENTITY = {"dataset_id": "section", "dataset_name": "Section"}
SCALES = {"spot_diameter_fullres": 89.5, "fiducial_diameter_fullres": 144.0, "tissue_hires_scalef": 0.17, "tissue_lowres_scalef": 0.05}


def _image(height: int, width: int, colors: int = 3) -> np.ndarray:
    return np.random.default_rng(height * width).integers(0, 256, (height, width, colors), dtype=np.uint8)


def _section(**images: Any) -> dict[str, Any]:
    return {"images": images, "scalefactors": dict(SCALES), "metadata": {"source_image_path": "/home/someone/slide.tif"}}


def _adata(sections: Any, *, key: str = "spatial") -> ad.AnnData:
    adata = ad.AnnData(
        X=np.arange(CELLS * 2, dtype=np.float32).reshape(CELLS, 2),
        obs=pd.DataFrame(index=[f"spot{i}" for i in range(CELLS)]),
        var=pd.DataFrame(index=["A", "B"]),
    )
    adata.obsm[key] = np.arange(CELLS * 2, dtype=np.float64).reshape(CELLS, 2) * 100
    adata.uns["spatial"] = sections
    return adata


def _said(monkeypatch: pytest.MonkeyPatch, call: Any) -> tuple[Path, list[tuple[str, tuple[str, ...]]]]:
    """What a call of ``prepare()`` writes, and the notes it says of tissue."""
    said: list[Note] = []
    for module in ("_prepare", "_mudata"):
        monkeypatch.setattr(f"cellucid.prepare_data.{module}.say_note", said.append)
    return call(), [(note.reason, note.elements) for note in said if note.component == "spatial"]


@pytest.mark.parametrize("name", ["section.h5ad", "section.zarr", "section.zarr.zip"])
def test_a_sections_images_are_written_as_the_bytes_the_viewer_draws(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, name: str) -> None:
    fractions = np.linspace(-0.1, 1.2, 300 * 40 * 3, dtype=np.float32).reshape(300, 40, 3)
    fractions[0, 0, 0] = np.nan
    lowres = _image(20, 30, 4)
    gray = np.arange(12, dtype=np.int16).reshape(3, 4) * 26 - 40
    section = _section(hires=fractions, lowres=lowres, gray=gray, channels=np.moveaxis(_image(8, 9), 2, 0))
    section["scalefactors"].update(tissue_gray_scalef=np.array([1]), tissue_channels_scalef=1)
    adata = _adata({"V1_Section": section})
    form = name.partition(".")[2]
    path, notes = _said(monkeypatch, lambda: prepare(tmp_path / name, format=form, data=adata, **IDENTITY))
    assert notes == []
    written = ad.read_h5ad(path) if form == "h5ad" else ad.read_zarr(zarr.storage.ZipStore(path, mode="r") if form == "zarr.zip" else path)

    held = written.uns["spatial"]["V1_Section"]
    assert sorted(held) == ["images", "scalefactors"]
    assert held["scalefactors"] == {**SCALES, "tissue_gray_scalef": 1.0, "tissue_channels_scalef": 1.0}
    assert {image.dtype for image in held["images"].values()} == {np.dtype(np.uint8)}
    expected = np.rint(np.clip(np.nan_to_num(fractions.astype(np.float64)) * 255, 0, 255))
    np.testing.assert_array_equal(held["images"]["hires"], expected)
    np.testing.assert_array_equal(held["images"]["lowres"], lowres[:, :, :3])
    np.testing.assert_array_equal(held["images"]["gray"], np.clip(gray, 0, 255))
    np.testing.assert_array_equal(held["images"]["channels"], _image(8, 9))

    if form == "h5ad":
        with h5py.File(path, "r") as file:
            assert file["uns/spatial/V1_Section/images/hires"].chunks == (256, 40, 3)

    # The same section given by hand is written byte for byte as the data's.
    by_hand = prepare(
        tmp_path / f"hand-{name}", format=form, **IDENTITY,
        embeddings={"spatial": adata.obsm["spatial"]}, obs=adata.obs, var=adata.var, gene_expression=adata.X, spatial=adata.uns["spatial"],
    )
    if path.is_file():
        assert by_hand.read_bytes() == path.read_bytes()


def test_a_full_resolution_image_is_written_when_asked_for_with_halved_copies(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    fullres = _image(4101, 11)
    adata = _adata({"V1": _section(hires=_image(20, 5), fullres=fullres)})
    left_out, notes = _said(monkeypatch, lambda: prepare(tmp_path / "small.h5ad", format="h5ad", data=adata, **IDENTITY))
    assert notes == [("fullres-image", ("uns['spatial']['V1']['images']['fullres']",))]
    assert list(ad.read_h5ad(left_out).uns["spatial"]["V1"]["images"]) == ["hires"]

    path, notes = _said(monkeypatch, lambda: prepare(tmp_path / "large.h5ad", format="h5ad", data=adata, fullres_images=True, **IDENTITY))
    assert notes == []
    section = ad.read_h5ad(path).uns["spatial"]["V1"]
    assert sorted(section["images"]) == ["fullres", "fullres_2", "fullres_4", "hires"]
    np.testing.assert_array_equal(section["images"]["fullres"], fullres)
    larger = fullres
    for times in (2, 4):
        rows, columns = larger.shape[0] // 2, larger.shape[1] // 2
        mean = larger[: 2 * rows, : 2 * columns].reshape(rows, 2, columns, 2, 3).astype(float).mean(axis=(1, 3))
        larger = section["images"][f"fullres_{times}"]
        np.testing.assert_array_equal(larger, np.floor(mean + 0.5))
        assert section["scalefactors"][f"tissue_fullres_{times}_scalef"] == 1 / times

    # Prepared again, the copies are made again, or left out with their image.
    again = prepare(tmp_path / "again.h5ad", format="h5ad", data=ad.read_h5ad(path), fullres_images=True)
    np.testing.assert_equal(ad.read_h5ad(again).uns["spatial"], ad.read_h5ad(path).uns["spatial"])
    without, notes = _said(monkeypatch, lambda: prepare(tmp_path / "without.h5ad", format="h5ad", data=ad.read_h5ad(path)))
    np.testing.assert_equal(ad.read_h5ad(without).uns["spatial"], ad.read_h5ad(left_out).uns["spatial"])
    assert [reason for reason, _ in notes] == ["fullres-image"]


def test_an_image_placed_by_four_numbers_and_a_stain_are_written_as_the_viewer_draws_them(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """What a copy the web app saves of a SpatialData store holds: an image that begins beside the coordinates' origin,
    and one of more values than a byte's, drawn over the range of its coarsest size."""
    stain = np.arange(6 * 5, dtype=np.uint16).reshape(6, 5) * 100
    section = {
        "images": {"fullres": _image(2100, 6), "stain": stain, "stain_half": stain[1:3, 1:3], "lost": _image(4, 4), "odd": _image(4, 4)},
        "scalefactors": {
            "tissue_fullres_placement": np.array([0.5, 0.25, 1000, -20]), "tissue_stain_scalef": 2, "tissue_stain_half_scalef": 1,
            "tissue_lost_placement": np.array([0, 1, 0, 0]), "tissue_odd_placement": np.array([1, 1]),
        },
    }
    adata = _adata({"cells": section})
    path, notes = _said(monkeypatch, lambda: prepare(tmp_path / "a.h5ad", format="h5ad", data=adata, fullres_images=True, **IDENTITY))
    of = "uns['spatial']['cells']"
    assert notes == [
        ("not-an-image", tuple(f"{of}['images'][{name!r}]" for name in ("lost", "odd"))),
        ("no-stored-value", (f"{of}['scalefactors']['tissue_odd_placement']",)),
    ]
    written = ad.read_h5ad(path).uns["spatial"]["cells"]
    np.testing.assert_array_equal(written["scalefactors"]["tissue_fullres_placement"], [0.5, 0.25, 1000, -20])
    np.testing.assert_array_equal(written["scalefactors"]["tissue_fullres_2_placement"], [0.25, 0.125, 1000, -20])
    assert "tissue_fullres_2_scalef" not in written["scalefactors"]
    drawn = np.rint(np.clip((stain.astype(float) - 600) * 255 / 600, 0, 255))
    np.testing.assert_array_equal(written["images"]["stain"], drawn)
    np.testing.assert_array_equal(written["images"]["stain_half"], drawn[1:3, 1:3])


def test_no_single_pixel_decides_how_bright_a_stain_is(tmp_path: Path) -> None:
    """Two of a thousand values are cut at each end, and none where that leaves no range."""
    spread = (1000 + np.arange(10_000) * 37 % 1000).astype(np.uint16).reshape(100, 100)
    # One of the darkest values gone dead, one of the brightest hot.
    assert (spread[0, 0], spread[0, 27]) == (1000, 1999)
    hot = spread.copy()
    hot[0, [0, 27]] = 0, 65_535
    sparse = np.zeros_like(spread)
    sparse[0, :10] = 5000 + np.arange(10) * 100
    stains = {"spread": spread, "hot": hot, "sparse": sparse, "flat": np.full_like(spread, 4000)}
    adata = _adata({name: {"images": {"stain": stain}, "scalefactors": {"tissue_stain_scalef": 1}} for name, stain in stains.items()})
    held = ad.read_h5ad(prepare(tmp_path / "stains.h5ad", format="h5ad", data=adata, **IDENTITY)).uns["spatial"]
    written = {name: held[name]["images"]["stain"] for name in stains}
    # Each of the thousand values stands ten times, so twenty at an end are two values.
    np.testing.assert_array_equal(written["spread"], np.rint(np.clip((spread.astype(float) - 1002) * 255 / 995, 0, 255)))
    np.testing.assert_array_equal(written["hot"], written["spread"])
    np.testing.assert_array_equal(written["sparse"], np.rint(sparse * (255 / 5900)))
    assert not written["flat"].any()


def test_what_the_viewer_cannot_place_is_left_out_of_data_and_named(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    section = _section(hires=_image(9, 9), unscaled=_image(9, 9), flat=np.zeros(4), pages=np.zeros((5, 5, 5)))
    section["scalefactors"].update(tissue_flat_scalef=1, tissue_pages_scalef=1, slide="V1", absent=None, unknown=np.nan)
    sections = {"V1": section, "a/b": _section(hires=_image(9, 9)), "is_single": True, "empty": {}}
    path, notes = _said(monkeypatch, lambda: prepare(tmp_path / "a.h5ad", format="h5ad", data=_adata(sections), **IDENTITY))
    of = "uns['spatial']['V1']"
    assert notes == [
        ("not-an-image", tuple(f"{of}['images'][{name!r}]" for name in ("unscaled", "flat", "pages"))),
        ("no-stored-value", tuple(f"{of}['scalefactors'][{name!r}]" for name in ("slide", "absent", "unknown"))),
        ("not-a-store-key", ("uns['spatial']['a/b']",)),
    ]
    written = ad.read_h5ad(path).uns["spatial"]
    assert list(written) == ["V1"]
    assert list(written["V1"]["images"]) == ["hires"]

    # With no coordinates written for the images to lie under, none is.
    path, notes = _said(monkeypatch, lambda: prepare(tmp_path / "b.h5ad", format="h5ad", data=_adata(sections, key="X_umap"), **IDENTITY))
    assert "spatial" not in ad.read_h5ad(path).uns
    assert notes == [("image-without-coordinates", ("uns['spatial']",))]

    # Images given take the place of the data's, and their notes with them.
    given = {"mine": _section(hires=_image(7, 7))}
    path, notes = _said(monkeypatch, lambda: prepare(tmp_path / "c.h5ad", format="h5ad", data=_adata(sections), spatial=given, **IDENTITY))
    assert list(ad.read_h5ad(path).uns["spatial"]) == ["mine"]
    assert notes == []
    path = prepare(tmp_path / "d.h5ad", format="h5ad", data=_adata(sections), spatial={}, **IDENTITY)
    assert "spatial" not in ad.read_h5ad(path).uns


def test_images_given_are_checked(tmp_path: Path) -> None:
    whole = {"V1": _section(hires=_image(9, 9))}
    for sections, arguments, code in (
        ([_image(9, 9)], {}, "argument-spatial-record"),
        ({"V1": _image(9, 9)}, {}, "argument-spatial-record"),
        ({"V1": _section(unscaled=_image(9, 9))}, {}, "argument-spatial-part"),
        ({"V1": {**_section(), "scalefactors": {"slide": "V1"}}}, {}, "argument-spatial-part"),
        ({"a/b": _section(hires=_image(9, 9))}, {}, "argument-spatial-part"),
        (whole, {"embeddings": {"X_umap": np.zeros((CELLS, 2))}}, "argument-spatial-without-coordinates"),
        (whole, {"fullres_images": True}, "argument-fullres-images-none"),
    ):
        with pytest.raises(ValueError) as raised:
            prepare(
                tmp_path / "refused.h5ad", format="h5ad", spatial=sections,
                **{"embeddings": {"spatial": np.zeros((CELLS, 2))}, **IDENTITY, **arguments},  # type: ignore[arg-type]
            )
        assert getattr(raised.value, "code", None) == code
    assert not (tmp_path / "refused.h5ad").exists()


def test_a_mudata_keeps_the_images_of_its_root_and_of_each_modality(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import mudata as md

    rna, prot = _adata({"rna": _section(hires=_image(9, 9))}), _adata({"prot": _section(hires=_image(8, 8), fullres=_image(12, 12))})
    rna.var_names, prot.var_names = ["R1", "R2"], ["P1", "P2"]
    del rna.obsm["spatial"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mdata = md.MuData({"rna": rna, "prot": prot})
    mdata.uns["spatial"] = {"slide": _section(hires=_image(7, 7))}
    path, notes = _said(monkeypatch, lambda: prepare(tmp_path / "m.h5mu", format="h5mu", data=mdata, **IDENTITY))
    assert notes == [
        # The modality has images and no coordinates; the root's lie under the other modality's.
        ("image-without-coordinates", ("mdata.mod['rna'].uns['spatial']",)),
        ("fullres-image", ("mdata.mod['prot'].uns['spatial']['prot']['images']['fullres']",)),
    ]
    with h5py.File(path, "r") as file:
        assert list(file["uns/spatial"]) == ["slide"]
        assert "spatial" not in file["mod/rna/uns"]
        assert list(file["mod/prot/uns/spatial/prot/images"]) == ["hires"]

    # One modality as an AnnData: its own images, or the root's where it has none.
    one = prepare(tmp_path / "prot.h5ad", format="h5ad", data=mdata, modalities=["prot"], fullres_images=True, **IDENTITY)
    assert {name: sorted(held["images"]) for name, held in ad.read_h5ad(one).uns["spatial"].items()} == {"prot": ["fullres", "hires"]}
    del mdata.mod["prot"].uns["spatial"]
    one = prepare(tmp_path / "root.h5ad", format="h5ad", data=mdata, modalities=["prot"], **IDENTITY)
    assert list(ad.read_h5ad(one).uns["spatial"]) == ["slide"]
