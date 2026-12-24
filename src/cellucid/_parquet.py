"""Parquet tables beside a matrix, as the web app reads them.

The web app's ``assets/js/data/anndata/transcode/parquet-table.js`` twin. The
file says what its columns are: whole numbers and fractions become
``float64``, a missing one NaN; text, booleans (``true``, ``false``) and whole
numbers some of which no ``float64`` holds become labels.

Reading one needs pyarrow (``pip install "cellucid[parquet]"``).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ._contracts import ArgumentError

#: The whole numbers a ``float64`` holds, every one (JavaScript's safe integers).
_EXACT = 2**53 - 1


def _text(column: Any) -> pd.Series:
    """A column as text, as the browser writes one."""
    import pyarrow as pa

    if pa.types.is_boolean(column.type):
        return column.to_pandas().map({True: "true", False: "false"}).astype(object)
    if pa.types.is_integer(column.type):
        return column.cast(pa.string()).to_pandas().astype(object)
    values = column.to_pandas().astype(object)
    return values.map(lambda value: value.decode() if isinstance(value, bytes) else None if value == "" else value)


def _numbers(column: Any) -> np.ndarray | None:
    """A column's numbers; None for one of labels."""
    import pyarrow as pa
    import pyarrow.compute as pc

    if pa.types.is_integer(column.type):
        bounds = pc.min_max(column).as_py()
        if bounds["min"] is not None and max(-bounds["min"], bounds["max"]) > _EXACT:
            return None
    elif not pa.types.is_floating(column.type):
        return None
    return np.asarray(column.cast(pa.float64()).to_pandas(), dtype=np.float64)


def read_parquet_table(path: Path, label: str) -> pd.DataFrame:
    """The table a Parquet file holds, its first column as text, which names the rows; ``label``: what messages call the file."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    try:
        # The file itself: `read_table` would take a folder named `a=b` above it for a column.
        table = pq.ParquetFile(path).read()
    except (pa.ArrowException, OSError) as error:
        raise ArgumentError("file-layout-refused", f"{label} could not be read as Parquet: {error}") from error
    read: dict[str, Any] = {}
    for place, name in enumerate(table.column_names):
        column = table.column(place)
        numbers = None if place == 0 else _numbers(column)
        read[name] = _text(column) if place == 0 else pd.Categorical(_text(column)) if numbers is None else numbers
    return pd.DataFrame(read)
