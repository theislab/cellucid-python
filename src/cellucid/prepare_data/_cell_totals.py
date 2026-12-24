"""
What the first cells of an expression matrix add up to, said of the matrix by
whoever writes it by gene.

Values that never were whole numbers (TPM) show that they are logged by one
sign alone: undone in the right base, every cell's add up to the same total. A
file stored by cell shows the viewer that in its first rows; stored by gene,
as ``prepare()`` writes every expression matrix and a server presents one,
whole cells lie all over it. So the writer keeps what the first cells it was
given add up to, read as they stand and as the log1p in e, 2 and 10
(:data:`CELL_TOTALS_ATTRIBUTE`): numbers alone, which the viewer judges by the
rule it applies to the rows it reads itself
(``assets/js/data/anndata/cell-totals.js``, ``log1p-evidence.js``).

cellucid-r writes the same numbers (``R/cell-totals.R``), to the last digits in
which two math libraries differ; one fixture holds the three to it
(``tests/fixtures/cell_totals_conformance.json``), and the specification says
what the attribute holds (09_cellucid_ready_anndata_specification.md).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

__all__ = ["CELL_TOTALS_ATTRIBUTE", "TOTALED_CELLS", "cell_totals", "dense_cell_totals"]

#: The attribute of an expression matrix (``X``, a layer, ``raw/X``) that says it.
CELL_TOTALS_ATTRIBUTE = "cellucid_cell_totals"

#: How many cells are totaled, the first ones: as many as tell a
#: half-precision matrix, whose totals are the least exact.
TOTALED_CELLS = 32

#: The ways the values are read: as they stand (None), or as the log1p in e, 2
#: and 10, each by what turns a value into its natural log.
_READ_AS = (None, 1.0, math.log(2), math.log(10))

#: The largest total recorded: one past it, which JSON may not hold, is said
#: as it. No data adds up to it.
_LARGEST_TOTAL = 1e300


def cell_totals(cells: np.ndarray, values: np.ndarray, n_cells: int) -> dict[str, Any]:
    """The attribute of a matrix whose first ``n_cells`` cells hold ``values``,
    each of the cell ``cells`` says: a row a cell, how many values above 0 it
    holds, the largest, and what they add up to read each way. Nothing for
    whole numbers alone (counts), nor where one lies below 0 (a scaled
    matrix), which no log1p gives."""
    if values.dtype.kind != "f" or np.any(values < 0) or np.all((np.floor(values) == values) | np.isnan(values)):
        return {}
    held = values > 0
    cells, values = np.asarray(cells[held], dtype=np.int64), values[held].astype(np.float64)
    largest = np.zeros(n_cells)
    np.maximum.at(largest, cells, values)
    with np.errstate(over="ignore"):
        totals = [
            np.bincount(cells, weights=values if scale is None else np.expm1(values * scale), minlength=n_cells)
            for scale in _READ_AS
        ]
    columns = np.column_stack([np.bincount(cells, minlength=n_cells), largest, *totals])
    return {CELL_TOTALS_ATTRIBUTE: np.minimum(columns, _LARGEST_TOTAL).tolist()}


def dense_cell_totals(rows: np.ndarray) -> dict[str, Any]:
    """:func:`cell_totals` of a dense matrix's first ``rows``, every gene of them."""
    rows = np.asarray(rows)
    return cell_totals(np.repeat(np.arange(rows.shape[0]), rows.shape[1]), rows.reshape(-1), rows.shape[0])
