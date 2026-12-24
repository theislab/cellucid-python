"""What Space Ranger writes of a slide beside its matrix (``outs/spatial/``),
as the web app presents it and scanpy's ``read_visium`` reads it.

The web app's ``assets/js/data/anndata/views/space-ranger.js`` twin:

======================================================  ==============================================
In ``spatial/``                                         Becomes
======================================================  ==============================================
``tissue_positions.csv`` (Space Ranger 2 and later),    ``obsm['spatial']``; ``obs['in_tissue']``,
``tissue_positions_list.csv`` (1, with no header        ``obs['array_row']``, ``obs['array_col']``
line), ``tissue_positions.parquet`` (Visium HD)
``tissue_hires_image.png``, ``tissue_lowres_image.png``  ``uns['spatial'][<library>]['images']``
``scalefactors_json.json``                              ``uns['spatial'][<library>]['scalefactors']``
======================================================  ==============================================

A spot's position is its pixel's column and row (x, y) in the full-resolution
image. Every spot of the slide is listed; rows are matched to the matrix by
barcode, and a cell not listed has no position and no place on the grid.

A Visium HD slide is written once for each resolution, each a folder with its
matrix and its ``spatial/``: the bins of three sizes
(``binned_outputs/square_008um/``), and the cells found in the picture
(``segmented_outputs/``), which have no positions but outlines
(``cell_segmentations.geojson``): a cell is at the middle of its own.
"""

from __future__ import annotations

import json
import re
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ._contracts import ArgumentError
from ._parquet import read_parquet_table
from ._png import PngError, read_png
from .prepare_data._data import Note

_POSITIONS = re.compile(r"^spatial/tissue_positions(_list)?\.(?:csv|parquet)$")
_OUTLINES = "cell_segmentations.geojson"
#: The folder of one resolution of a Visium HD slide: bins of so many micrometers a side, or cells.
_RESOLUTION = re.compile(r"^(.*?)(?:(?:binned_outputs/)?square_\d+um|segmented_outputs)/$")
_IMAGE = re.compile(r"^spatial/tissue_(hires|lowres)_image\.png$")
_SCALE_FACTORS = "spatial/scalefactors_json.json"

#: The columns of the positions after the barcode, by their place: every release writes the same six.
_GRID = {"in_tissue": 1, "array_row": 2, "array_col": 3}
_PIXEL_ROW, _PIXEL_COLUMN = 4, 5


@dataclass
class Slide:
    """A slide's obs columns, obsm arrays and ``uns`` entries, each empty where the folder holds none."""

    obs: dict[str, Any] = field(default_factory=dict)
    obsm: dict[str, Any] = field(default_factory=dict)
    uns: dict[str, Any] = field(default_factory=dict)
    #: A picture that could not be read.
    notes: list[Note] = field(default_factory=list)


def _centroid(polygons: list[list[list[list[float]]]]) -> tuple[float, float] | None:
    """The centroid of polygons, each its outline and its holes, as shapely gives it; None where they enclose nothing."""
    if not polygons or not polygons[0] or not polygons[0][0]:
        return None
    # From the first corner, so that places far from the origin lose nothing.
    origin = np.asarray(polygons[0][0][0][:2], dtype=np.float64)
    area, total = 0.0, np.zeros(2)
    for rings in polygons:
        for index, ring in enumerate(rings):
            corners = np.asarray([corner[:2] for corner in ring], dtype=np.float64) - origin
            following = np.roll(corners, -1, axis=0)
            cross = corners[:, 0] * following[:, 1] - following[:, 0] * corners[:, 1]
            # A ring is written either way round.
            sign = (-1 if cross.sum() < 0 else 1) * (1 if index == 0 else -1)
            area += sign * float(cross.sum())
            total += sign * ((corners + following) * cross[:, None]).sum(axis=0)
    if area <= 0:
        return None
    x, y = origin + total / (3 * area)
    return float(x), float(y)


def _outline_places(path: Path, label: str, cell_of: dict[str, int], n_cells: int) -> np.ndarray:
    """The middle of each segmented cell's outline, NaN where the file has none."""
    features = json_record(path, label, "outlines of cells").get("features")
    places = np.full((n_cells, 2), np.nan)
    for feature in features if isinstance(features, list) else []:
        cell = cell_of.get(f"cellid_{(feature.get('properties') or {}).get('cell_id')!s:0>9}-1", -1)
        geometry = feature.get("geometry") or {}
        if cell >= 0 and geometry.get("type") in ("Polygon", "MultiPolygon"):
            middle = _centroid([geometry["coordinates"]] if geometry["type"] == "Polygon" else geometry["coordinates"])
            if middle is not None:
                places[cell] = middle
    return places


def _spots(
    path: Path,
    label: str,
    *,
    named: bool,
    cell_of: dict[str, int],
    parse_csv: Callable[[str, str], tuple[list[str], list[list[str]]]],
    number: Callable[[str], float],
) -> tuple[list[Any], np.ndarray]:
    """The columns of the positions, by their place, and the cell each row is of, or -1; ``named``: whether a text table names its columns."""
    if path.suffix == ".parquet":
        table = read_parquet_table(path, label)
        width, names = len(table.columns), table.iloc[:, 0]
        columns: list[Any] = [table.iloc[:, column].to_numpy() for column in range(width)]
    else:
        first, rows = parse_csv(path.read_text(encoding="utf-8"), label)
        spots = rows if named else [first, *rows]
        width, names = len(first), pd.Series([row[0] for row in spots], dtype=object)
        columns = [None, *([number(row[column]) for row in spots] for column in range(1, min(width, _PIXEL_COLUMN + 1)))]
    if width <= _PIXEL_COLUMN:
        raise ArgumentError(
            "file-layout-refused",
            f"{label} holds no spot positions: its fifth and sixth columns must be the pixel row and column of each spot.",
        )
    return columns, names.map(cell_of).fillna(-1).to_numpy(dtype=np.int64)


def _places(columns: list[Any], cells: np.ndarray, n_cells: int) -> tuple[dict[str, Any], dict[str, Any]]:
    """The grid's columns and the positions of the cells, from the columns of every spot; ``cells``: each row's cell, or -1."""
    listed = cells >= 0

    def of_cells(column: int) -> np.ndarray:
        values = np.full(n_cells, np.nan)
        values[cells[listed]] = np.asarray(columns[column], dtype=np.float64)[listed]
        return values

    obs: dict[str, Any] = {}
    for name, column in _GRID.items():
        values = of_cells(column)
        # Whole numbers, as they are written, unless a cell has none.
        obs[name] = values.astype(np.int32) if np.all(values == np.floor(values)) else values
    return obs, {"spatial": np.column_stack([of_cells(_PIXEL_COLUMN), of_cells(_PIXEL_ROW)])}


def tissue_entries(section: str, *, images: dict[str, np.ndarray], scale_factors: dict[str, float]) -> dict[str, Any]:
    """The tissue an object keeps in ``uns``, as scanpy keeps one section, under its name (a key of a store holds no slash)."""
    return {"spatial": {section.replace("/", "_"): {"images": images, "scalefactors": scale_factors}}}


def are_resolutions(folders: list[str]) -> bool:
    """Whether these folders, each of a matrix, are one Visium HD slide at several resolutions."""
    slides = [None if (found := _RESOLUTION.search(folder)) is None else found.group(1) for folder in folders]
    return None not in slides and len(set(slides)) == 1


def json_record(path: Path, label: str, what: str) -> dict[str, Any]:
    """The record a JSON file holds; ``what``: what it should hold (``scale factors``)."""
    try:
        read = json.loads(path.read_text(encoding="utf-8"))
    except ValueError:
        read = None
    if not isinstance(read, dict):
        raise ArgumentError("file-layout-refused", f"{label} holds no {what}: it is no JSON object.")
    return read


def read_slide(
    folder: Path,
    files: tuple[str, ...],
    base: str,
    *,
    library: str,
    cell_of: dict[str, int],
    n_cells: int,
    parse_csv: Callable[[str, str], tuple[list[str], list[list[str]]]],
    number: Callable[[str], float],
) -> Slide:
    """The slide of a Space Ranger folder over its matrix's ``n_cells`` cells, which ``cell_of`` numbers by barcode.

    ``library``: the name the slide is kept under; ``parse_csv(text, label)``:
    a table's first line and the others; ``number``: a field as the browser
    reads one.
    """
    positions: dict[bool, str] = {}
    outlines: str | None = None
    images: dict[str, str] = {}
    scale_factors: str | None = None
    for path in files:
        if not path.startswith(base):
            continue
        inside = path[len(base) :]
        if (listed := _POSITIONS.search(inside)) is not None:
            positions[listed.group(1) is None] = path
        elif (image := _IMAGE.search(inside)) is not None:
            images[image.group(1)] = path
        elif inside == _OUTLINES:
            outlines = path
        elif inside == _SCALE_FACTORS:
            scale_factors = path
    slide = Slide()
    if positions:
        # Of both names, the one that names its columns.
        named = True in positions
        path = positions[named]
        columns, cells = _spots(folder / path, path, named=named, cell_of=cell_of, parse_csv=parse_csv, number=number)
        slide.obs, slide.obsm = _places(columns, cells, n_cells)
    elif outlines is not None:
        slide.obsm = {"spatial": _outline_places(folder / outlines, outlines, cell_of, n_cells)}
    if not images and scale_factors is None:
        return slide
    pictures: dict[str, np.ndarray] = {}
    for name, path in images.items():
        try:
            pictures[name] = read_png((folder / path).read_bytes(), path)
        except PngError as error:
            slide.notes.append(Note(
                "uns", "values-not-stored", (f"uns['spatial'][{library!r}]['images'][{name!r}]",), f"The tissue's image was left out: {error}"
            ))
    record = {} if scale_factors is None else json_record(folder / scale_factors, scale_factors, "scale factors")
    factors = {name: float(value) for name, value in record.items() if isinstance(value, (int, float)) and not isinstance(value, bool)}
    slide.uns = tissue_entries(library, images=pictures, scale_factors=factors)
    return slide
