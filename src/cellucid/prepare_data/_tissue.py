"""The images of tissue sections, as ``prepare()`` writes them.

Scanpy and squidpy keep what Space Ranger says of a section in
``uns['spatial'][<section>]``: its ``images`` by name (``hires``, ``lowres``,
and with some tools ``fullres``) and its ``scalefactors``, numbers, of which
``tissue_<image>_scalef`` is the pixels of an image a unit of
``obsm['spatial']`` is long. An image that begins elsewhere than the
coordinates, or whose pixels are not square, has four numbers instead, in
``tissue_<image>_placement``: its pixels a unit along x and along y, and the x
and y of its first pixel's corner (a copy the web app saves of a SpatialData
store holds them). The web app draws the images under the cells from
there, so they are written there: as bytes, the values the web app draws of
them, in chunks it can read a part of.

A full-resolution image can be larger than everything else of a dataset, so it
is written only when asked for, and then with halved copies of itself
(``fullres_2``, ``fullres_4``, ...), each with its own scale, so that a view of
the whole section reads a small one. Scanpy reads every one of them
(``sc.pl.spatial(adata, img_key="fullres_4")``).
"""

from __future__ import annotations

import re
from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from .._contracts import ArgumentError
from ._data import Note, NoteReason
from ._inputs import require_element_key

#: The key of ``uns`` that holds the sections.
TISSUE_RECORD = "spatial"

#: The ``obsm`` arrays whose units the scale factors are counted in: the web
#: app draws the images under these (``IMAGE_ARRAYS``, assets/js/data/tissue.js).
TISSUE_KEYS = ("spatial", "X_spatial")

#: The image whose pixels the coordinates are, and its halved copies.
FULL_RESOLUTION = "fullres"
_HALVED_COPY = re.compile(rf"{FULL_RESOLUTION}_\d+")

#: The scale factor that places an image by four numbers.
_PLACEMENT = re.compile(r"tissue_.+_placement")

#: The longest side of an image the web app reads whole
#: (``LONGEST_TILE_SIDE``, assets/js/data/tissue.js): halving stops there.
WHOLE_IMAGE_SIDE = 2048

#: The colors a pixel can have: gray, red-green-blue, and with an opacity.
_COLORS = (1, 3, 4)

#: One of how many values is cut at each end of a range told from the values (CUT_ONE_OF, assets/js/data/anndata/reader/tissue.js).
_CUT_ONE_OF = 500

#: Rows converted at a time, so that a large image is never held twice as float64.
_ROWS_AT_ONCE = 1024


@dataclass(frozen=True)
class TissueImages:
    """``uns['spatial']`` as ``data`` holds it, or as ``spatial=`` gives it.

    ``label`` names it in a sentence. What cannot be written of ``data``'s is
    left out and named in a note; of an argument's (``explicit``) it is refused.
    """

    sections: Any
    label: str
    explicit: bool


def held_tissue(uns: Mapping[str, Any], *, where: str) -> dict[str, TissueImages]:
    """The ``spatial`` component of what an object's ``uns`` holds; empty without one."""
    sections = uns.get(TISSUE_RECORD)
    return {"spatial": TissueImages(sections, f"{where}[{TISSUE_RECORD!r}]", explicit=False)} if isinstance(sections, Mapping) else {}


def _named(name: str) -> bool:
    """Whether a store on any platform holds an element of this name."""
    try:
        require_element_key(name, "A name")
    except ArgumentError:
        return False
    return True


def _drawn_values(image: Any) -> np.ndarray | None:
    """The values of an image the web app draws: ``rows x columns``, or
    ``rows x columns x 3``; None for what is no image. An opacity is not drawn."""
    values = np.asarray(image)
    if values.dtype.kind not in "iuf" or values.ndim not in (2, 3) or 0 in values.shape:
        return None
    if values.ndim == 3:
        if values.shape[2] not in _COLORS:
            if values.shape[0] not in _COLORS:
                return None
            values = np.moveaxis(values, 0, 2)
        values = values[:, :, 0] if values.shape[2] == 1 else values[:, :, :3]
    return values


def _drawn_range(images: Collection[np.ndarray]) -> tuple[float, float]:
    """The whole numbers a section's images are drawn black and white at: 0 and
    255, or where numbers wider than a byte pass 255 those that cut two of
    every thousand values at each end of the coarsest image of them, so that no
    single pixel decides (``drawnRange``, assets/js/data/anndata/reader/tissue.js)."""
    wide = [image for image in images if image.dtype.kind in "iu" and image.dtype.itemsize > 1]
    if not wide:
        return 0.0, 255.0
    coarsest = min(wide, key=lambda image: image.shape[0] * image.shape[1])
    smallest, largest = float(coarsest.min()), float(coarsest.max())
    if largest <= 255:
        return 0.0, 255.0
    cut = coarsest.size // _CUT_ONE_OF
    black, white = (float(value) for value in np.partition(coarsest, (cut, coarsest.size - 1 - cut), axis=None)[[cut, -1 - cut]])
    # A stain on fewer pixels than are cut is drawn over its whole range, and an image of one value is black.
    return (black, white) if black < white else (smallest, max(largest, smallest + 1))


def _drawn_bytes(values: np.ndarray, whole: tuple[float, float]) -> np.ndarray:
    """An image as the web app draws it, in bytes: fractions count from 0 to 1,
    whole numbers from the first of ``whole`` to the second."""
    if values.dtype == np.uint8:
        return np.ascontiguousarray(values)
    drawn = np.empty(values.shape, dtype=np.uint8)
    black, white = (0.0, 1.0) if values.dtype.kind == "f" else (0.0, 255.0) if values.dtype.itemsize == 1 else whole
    scale = 255.0 / (white - black)
    for start in range(0, values.shape[0], _ROWS_AT_ONCE):
        rows = (np.nan_to_num(values[start : start + _ROWS_AT_ONCE].astype(np.float64), nan=0.0) - black) * scale
        drawn[start : start + _ROWS_AT_ONCE] = np.rint(np.clip(rows, 0, 255))
    return drawn


def _halved(image: np.ndarray) -> np.ndarray:
    """Each pixel the mean of two by two, a last odd row or column left out."""
    rows, columns = image.shape[0] // 2, image.shape[1] // 2
    halved = np.empty((rows, columns, *image.shape[2:]), dtype=np.uint8)
    for start in range(0, rows, _ROWS_AT_ONCE):
        block = image[2 * start : 2 * min(rows, start + _ROWS_AT_ONCE), : 2 * columns].astype(np.uint16)
        total = block[0::2, 0::2] + block[1::2, 0::2] + block[0::2, 1::2] + block[1::2, 1::2]
        halved[start : start + _ROWS_AT_ONCE] = (total + 2) // 4
    return halved


def _scale_factors(factors: object, label: str, left: list[str]) -> dict[str, float | np.ndarray]:
    """The numbers of ``scalefactors``, and the four that place an image; what is neither is added to ``left``."""
    written: dict[str, float | np.ndarray] = {}
    for key, value in (factors.items() if isinstance(factors, Mapping) else ()):
        name, number = str(key), np.asarray(value)
        places = _PLACEMENT.fullmatch(name) is not None
        if not _named(name) or number.size != (4 if places else 1) or number.dtype.kind not in "iuf" or not np.isfinite(number).all():
            left.append(f"{label}[{name!r}]")
        else:
            written[name] = number.astype(np.float64).reshape(4) if places else float(number.item())
    return written


def _placement(name: str, factors: Mapping[str, float | np.ndarray]) -> tuple[str, float | np.ndarray] | None:
    """What places an image, by the ending of its scale factor (``placementOf``, assets/js/data/tissue.js); None where nothing does."""
    placed = factors.get(f"tissue_{name}_placement")
    if isinstance(placed, np.ndarray):
        return ("placement", placed) if (placed[:2] > 0).all() else None
    scale = factors.get(f"tissue_{name}_scalef", 1.0 if name == FULL_RESOLUTION else 0.0)
    return ("scalef", scale) if scale > 0 else None


def _section(section: Mapping[str, Any], label: str, *, fullres: bool, left: dict[NoteReason, list[str]]) -> dict[str, Any]:
    """One section's images and scale factors as written; what is left out is added to ``left`` by its reason."""
    held = section.get("images")
    given = {str(key): image for key, image in held.items()} if isinstance(held, Mapping) else {}
    factors = _scale_factors(section.get("scalefactors"), f"{label}['scalefactors']", left["no-stored-value"])
    # Halved copies are made again from their image, or left out with it.
    copies = [name for name in given if FULL_RESOLUTION in given and _HALVED_COPY.fullmatch(name)]
    for name in copies:
        del given[name]
        for ending in ("scalef", "placement"):
            factors.pop(f"tissue_{name}_{ending}", None)
    images: dict[str, np.ndarray] = {}
    values = {name: _drawn_values(image) for name, image in given.items() if fullres or name != FULL_RESOLUTION}
    whole = _drawn_range([value for value in values.values() if value is not None])
    for name in given:
        place = f"{label}['images'][{name!r}]"
        if name == FULL_RESOLUTION and not fullres:
            left["fullres-image"].append(place)
            continue
        value, placed = values[name], _placement(name, factors)
        if value is None or placed is None or not _named(name):
            left["not-an-image"].append(place)
            continue
        drawn = images[name] = _drawn_bytes(value, whole)
        times = 1
        while name == FULL_RESOLUTION and max(drawn.shape[:2]) > WHOLE_IMAGE_SIDE and min(drawn.shape[:2]) > 1:
            drawn, times = _halved(drawn), times * 2
            images[f"{name}_{times}"] = drawn
            ending, scale = placed
            # The corner of a halved copy is its image's.
            factors[f"tissue_{name}_{times}_{ending}"] = scale / np.array([times, times, 1, 1]) if ending == "placement" else scale / times
    return {
        **({"images": images} if images else {}),
        **({"scalefactors": factors} if factors else {}),
    }


#: Why a part is left out, as its note says it after the parts.
_LEFT_OUT: dict[NoteReason, str] = {
    "not-an-image": "no image the viewer places: rows by columns of one, three or four colors, with its scale in scalefactors",
    "no-stored-value": "no number under a name every store holds",
    "not-a-store-key": "a store cannot hold an element of this name on every platform",
    "fullres-image": "the full-resolution image; pass fullres_images=True to write it",
}


def written_tissue(tissue: TissueImages | None, *, keys: Collection[str], fullres: bool) -> tuple[dict[str, Any], list[Note]]:
    """``uns['spatial']`` as ``prepare()`` writes it, and its notes.

    Of each section its images and its scale factors, nothing else (Space
    Ranger's ``metadata`` names files of the machine it ran on). ``keys``: the
    ``obsm`` arrays written; without one the images lie on
    (:data:`TISSUE_KEYS`) nothing would draw them, and they are not written.
    """
    if tissue is None:
        return {}, []
    sections, label = tissue.sections, tissue.label
    if not isinstance(sections, Mapping) or (tissue.explicit and not all(isinstance(section, Mapping) for section in sections.values())):
        raise ArgumentError(
            "argument-spatial-record",
            f"{label} must be a mapping of sections as Scanpy keeps them in uns['spatial'], {{section: {{'images': ..., 'scalefactors': ...}}}}.",
        )
    left: dict[NoteReason, list[str]] = {reason: [] for reason in _LEFT_OUT}
    written: dict[str, Any] = {}
    for key, section in sections.items():
        name = str(key)
        if not isinstance(section, Mapping):
            continue
        if not _named(name):
            left["not-a-store-key"].append(f"{label}[{name!r}]")
            continue
        kept = _section(section, f"{label}[{name!r}]", fullres=fullres, left=left)
        if kept:
            written[name] = kept
    if tissue.explicit:
        for reason in ("not-a-store-key", "not-an-image", "no-stored-value"):
            if left[reason]:
                raise ArgumentError("argument-spatial-part", f"{left[reason][0]} cannot be written: {_LEFT_OUT[reason]}.")
    if written and not any(key in keys for key in TISSUE_KEYS):
        what = f"no coordinates to lie under: obsm holds neither {TISSUE_KEYS[0]!r} nor {TISSUE_KEYS[1]!r}"
        if tissue.explicit:
            raise ArgumentError("argument-spatial-without-coordinates", f"The images of {label} have {what}.")
        return {}, [Note("spatial", "image-without-coordinates", (label,), f"{label} not written: {what}.")]
    notes = [
        Note("spatial", reason, tuple(parts), f"{parts} not written: {_LEFT_OUT[reason]}.")
        for reason, parts in left.items() if parts
    ]
    return ({TISSUE_RECORD: written} if written else {}), notes


def require_fullres(written: Sequence[Mapping[str, Any]], *, asked: bool) -> None:
    """``fullres_images=True`` writes at least one of the images it asks for (``written``: what each object's :func:`written_tissue` gave)."""
    held = any(FULL_RESOLUTION in section.get("images", ()) for tissue in written for section in tissue.get(TISSUE_RECORD, {}).values())
    if asked and not held:
        raise ArgumentError(
            "argument-fullres-images-none",
            f"fullres_images asks for the full-resolution images, and no section holds one: an image named {FULL_RESOLUTION!r} in its 'images'.",
        )
