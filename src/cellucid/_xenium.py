"""What a Xenium instrument writes of a region of a slide beside its matrix,
as the web app presents it.

The web app's ``assets/js/data/anndata/views/xenium.js`` twin:

=====================  =======================================================
File                   Becomes
=====================  =======================================================
``cells.csv.gz``, or   ``obsm['spatial']`` of the centroids (µm); every other
``cells.parquet``      column an ``obs`` column
without it
``experiment.xenium``  the name the tissue is kept under in ``uns['spatial']``,
                       with the length of a unit (1 µm)
=====================  =======================================================

Rows are matched to the matrix by the cell's name. The photograph of the
region is a JPEG 2000 image, which is not read; a note says so.
"""

from __future__ import annotations

import contextlib
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ._contracts import ArgumentError
from ._parquet import read_parquet_table
from ._space_ranger import Slide, json_record, tissue_entries
from .prepare_data._data import Note

_EXPERIMENT = "experiment.xenium"
#: The same table twice, as text and as Parquet: a folder may be copied with either.
_CELLS = ("cells.csv.gz", "cells.csv", "cells.parquet")
#: The photograph in its several releases: one file, or a folder of one a stain.
_PHOTOGRAPH = re.compile(r"^morphology(_mip|_focus)?(\.ome\.tif|/.+\.ome\.tif)$")
_CENTROID = ["x_centroid", "y_centroid"]
#: What a table says for no value (``transcode/tables.js``).
_MISSING = ["", "NA", "NaN", "nan", "N/A", "null", "NULL"]


def _obs_column(values: pd.Series) -> Any:
    """A table's column as the browser reads one: numbers where every value is one, else labels in their order.

    A Parquet table says which of its columns are labels, whatever they look like.
    """
    if isinstance(values.dtype, pd.CategoricalDtype):
        values = values.astype(object)
    else:
        with contextlib.suppress(ValueError):
            return values.to_numpy(dtype=np.float64, na_value=np.nan)
    return pd.Categorical(values, categories=pd.Index(sorted(values.dropna().unique()), dtype=object))


def _table(path: Path, label: str) -> pd.DataFrame:
    if path.suffix == ".parquet":
        return read_parquet_table(path, label)
    try:
        return pd.read_csv(path, dtype=str, keep_default_na=False, na_values=_MISSING)
    except ValueError as error:
        raise ArgumentError("file-layout-refused", f"{label} is no table of the cells: {error}") from error


def _read_cells(path: Path, label: str, barcodes: np.ndarray) -> tuple[dict[str, Any], dict[str, Any]]:
    table = _table(path, label)
    rows = table.drop_duplicates(table.columns[0], keep="last").set_index(table.columns[0]).reindex([str(barcode) for barcode in barcodes])
    columns = {str(name): _obs_column(rows[name]) for name in rows.columns}
    places = [columns.pop(name, None) for name in _CENTROID]
    if not all(isinstance(place, np.ndarray) for place in places):
        raise ArgumentError(
            "file-layout-refused",
            f"{label} holds no places of the cells: it must have the columns {' and '.join(_CENTROID)}, in micrometers.",
        )
    return columns, {"spatial": np.column_stack(places)}


def read_region(folder: Path, files: tuple[str, ...], base: str, *, name: str, barcodes: np.ndarray) -> Slide:
    """The region a Xenium folder is of, over the cells of its matrix; ``name``: what the tissue is called where the experiment names no region."""
    slide = Slide()
    cells = next((f"{base}{file}" for file in _CELLS if f"{base}{file}" in files), None)
    if cells is None:
        return slide
    slide.obs, slide.obsm = _read_cells(folder / cells, cells, barcodes)
    region = json_record(folder / base / _EXPERIMENT, f"{base}{_EXPERIMENT}", "the experiment").get("region_name")
    region = region if isinstance(region, str) and region else name
    slide.uns = tissue_entries(region, images={}, scale_factors={"microns_per_pixel": 1.0})
    photograph = next((path[len(base) :] for path in files if path.startswith(base) and _PHOTOGRAPH.search(path[len(base) :])), None)
    if photograph is not None:
        slide.notes.append(Note(
            "uns", "values-not-stored", (photograph,),
            f"The photograph of the tissue ({photograph}) is not shown: it is a JPEG 2000 image, which Cellucid does not read.",
        ))
    return slide
