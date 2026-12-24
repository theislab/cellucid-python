"""
Each cell's total count: ``obs['total_counts']`` and ``uns['cellucid']['totalCounts']``.

A Cellucid-ready AnnData whose ``X`` holds counts records each cell's total
count -- its library size, the ``t`` of library-size normalization
(``x * 10,000 / t``, scanpy's ``normalize_total(target_sum=1e4)``) -- so the
viewer normalizes a gene from one column instead of reading every gene once
to sum them. The record says what the totals cover:

- ``"all genes"``: the caller's own column (``prepare(total_counts=...)``),
  each cell's total over every gene measured, before any gene was selected
  (scanpy's ``calculate_qc_metrics`` run before subsetting, Seurat's
  ``nCount_RNA``). At least the sum of the stored genes, cell by cell.
- ``"source panel"``: the caller's own column, each cell's total over every
  gene of the source's gene panel (``prepare(total_counts=...,
  total_counts_over="source panel")``): a targeted or integration panel
  (the built-in atlases' 8,192 genes), more genes than are stored but not the
  whole transcriptome. Checked as ``"all genes"`` is.
- ``"stored genes"``: the sum of each row of ``X`` as written, which
  :func:`stored_row_totals` computes when no column is named.

``X`` holds counts when every value it stores is a whole number of at least
zero (an integer type, or floats that are all whole), a missing one (NaN)
aside, or when it shows counts a program estimated, some of them fractions
(:mod:`._estimated_counts`): the caller's column is recorded for them too, and
may hold fractions as they do, but no column is computed, since a sum of
fractions depends on the order it is added in. Whole counts are
summed in float64, so the sum of integer counts below 2^53 is exact
and both writers store the same bytes (an R double and a NumPy float64 are
both ``<f8``). A cell with a missing value has no sum: the genes measured
are not its library, and a gene divided by their total would come out too
high. No column is then computed; one the caller names is recorded.

cellucid-r computes and checks the same in ``R/total-counts.R``.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from typing import Any

import numpy as np
from scipy import sparse

from .._contracts import ArgumentError
from .._plural import plural
from .._scratch import Scratch
from .._source_arrays import is_lazy_sparse, sparse_source
from ._estimated_counts import FirstCells
from ._gene_major import PASS_ENTRIES, GeneMajor, value_range, whole_numbers
from ._priority import ORIGINAL_POSITION_COLUMN

__all__ = [
    "OVER_ALL_GENES",
    "OVER_SOURCE_PANEL",
    "OVER_STORED_GENES",
    "TOTAL_COUNTS_COLUMN",
    "require_counts",
    "require_totals_column",
    "stored_row_totals",
    "total_counts_column",
    "total_counts_columns",
    "total_counts_over",
    "total_counts_over_by_modality",
    "with_total_counts",
]

#: The obs column the writers compute totals into.
TOTAL_COUNTS_COLUMN = "total_counts"
#: What a record's totals cover.
OVER_ALL_GENES = "all genes"
OVER_SOURCE_PANEL = "source panel"
OVER_STORED_GENES = "stored genes"
#: What a caller's named column may cover (``total_counts_over=``).
NAMED_OVER = (OVER_ALL_GENES, OVER_SOURCE_PANEL)

#: How far below the stored genes' sum a named total may be and still be one
#: (a float32 total of a cell rounds above 2^24).
_RELATIVE_TOLERANCE = 1e-6
#: How far one more gene may round a float32 total that holds fractions, as
#: scanpy adds one up over a matrix stored by gene.
_ROUNDING_PER_GENE = 2.0**-24


class _Counts:
    """Whether a matrix holds counts, asked block by block: whole numbers of at
    least zero or missing ones (NaN), and, with ``estimates``, also those a
    program estimated (:mod:`._estimated_counts`), known once every block was seen."""

    def __init__(self, *, estimates: bool) -> None:
        self._estimates = estimates
        self._whole = True
        self._first = FirstCells()

    def take(self, values: np.ndarray, rows: np.ndarray | None) -> bool:
        """One block, its values and the row of each (None without ``estimates``): False when the matrix holds no counts, whatever follows."""
        extent = value_range(values)
        if extent is not None:
            if extent[0] < 0:
                return False
            if self._whole and not (values.dtype.kind in "iu" or whole_numbers(values)):
                self._whole = False
            if not self._whole and not self._estimates:
                return False
        if rows is not None and self._estimates and values.dtype.kind == "f":
            self._first.add(rows, values)
        return True

    def held(self) -> bool:
        return self._whole or self._first.show_counts()


def stored_row_totals(matrix: Any, n_rows: int, *, estimates: bool = False) -> np.ndarray | None:
    """Each row's sum (float64; NaN for a row with a missing value) when the
    matrix holds counts, else None. ``estimates``: estimated counts too, whose
    sums a column of totals the caller names is held against.

    ``matrix`` is an expression matrix as :func:`._inputs.resolve_expression`
    gives it (a dense array, any scipy sparse matrix, a backed or lazily read
    one) or as :func:`._inputs.stored_expression` lays it out
    (:class:`._gene_major.GeneMajor`, a dense array). Read one block of
    :data:`._gene_major.PASS_ENTRIES` values at a time. Integer and boolean
    values are whole numbers by type (as the stored type is decided, and as
    cellucid-r reads a logical matrix: 0 and 1).
    """
    if matrix is None:
        return None
    totals = np.zeros(n_rows, dtype=np.float64)
    counts = _Counts(estimates=estimates)
    if isinstance(matrix, np.ndarray):
        if matrix.dtype.kind not in "biuf":
            return None
        rows = max(1, PASS_ENTRIES // max(1, matrix.shape[1]))
        for start in range(0, matrix.shape[0], rows):
            block = np.asarray(matrix[start : start + rows])
            of = np.repeat(np.arange(start, start + block.shape[0]), block.shape[1]) if estimates else None
            if not counts.take(block.reshape(-1), of):
                return None
            totals[start : start + rows] = block.sum(axis=1, dtype=np.float64)
        return totals if counts.held() else None
    if isinstance(matrix, GeneMajor):
        data, indices, nnz = matrix.data, matrix.indices, matrix.nnz
        if np.dtype(data.dtype).kind not in "biuf":
            return None
        for start in range(0, nnz, PASS_ENTRIES):
            values = np.asarray(data[start : start + PASS_ENTRIES])
            rows = np.asarray(indices[start : start + PASS_ENTRIES])
            if not counts.take(values, rows):
                return None
            totals += np.bincount(rows, weights=values.astype(np.float64), minlength=n_rows)
        return totals if counts.held() else None
    if not (sparse.issparse(matrix) or is_lazy_sparse(matrix) or hasattr(matrix, "group") or hasattr(matrix, "attrs")):
        raise ArgumentError("argument-expression-type", f"{type(matrix).__name__} is not an expression matrix.")
    scratch = Scratch()
    try:
        source = sparse_source(matrix, scratch)
        if np.dtype(source.data.dtype).kind not in "biuf":
            return None
        pointers = np.asarray(source.indptr(), dtype=np.int64) if source.form == "csr" else None
        for start in range(0, source.nnz, PASS_ENTRIES):
            end = min(source.nnz, start + PASS_ENTRIES)
            values = np.asarray(source.data.span(start, end))
            if pointers is None:
                rows = np.asarray(source.indices.span(start, end))
            else:
                rows = np.searchsorted(pointers, np.arange(start, end, dtype=np.int64), side="right") - 1
            if not counts.take(values, rows):
                return None
            totals += np.bincount(rows, weights=values.astype(np.float64), minlength=n_rows)
        return totals if counts.held() else None
    finally:
        scratch.close()


def total_counts_column(value: object) -> str | None:
    """``total_counts=`` of an AnnData: the obs column holding each cell's total count over all genes."""
    if value is None:
        return None
    if not isinstance(value, str) or not value:
        raise ArgumentError(
            "argument-total-counts",
            "total_counts names the obs column holding each cell's total count over all genes "
            "(computed before any gene was selected), for example total_counts='total_counts'."
        )
    return value


def total_counts_columns(value: object) -> dict[str, str]:
    """``total_counts=`` of a MuData: each modality's column of its cells' totals."""
    if value is None:
        return {}
    if not isinstance(value, Mapping) or not value:
        raise ArgumentError(
            "argument-total-counts-modalities",
            "With a MuData, total_counts maps a modality to the column of each cell's total "
            "count over all its genes, for example {'rna': 'total_counts'} (a column of the "
            "MuData's obs, or 'rna:total_counts' for one of mdata.mod['rna'].obs)."
        )
    named: dict[str, str] = {}
    for modality, column in value.items():
        if not isinstance(modality, str) or not isinstance(column, str) or not column:
            raise ArgumentError("argument-total-counts-modalities", "total_counts maps modality names to column names (text).")
        named[modality] = column
    return named


def total_counts_over(value: object, *, named: bool) -> str:
    """``total_counts_over=``: what the column ``total_counts=`` names covers
    (``"all genes"`` when None); refused without a named column, since the
    totals the writer sums itself are over the stored genes."""
    if value is None:
        return OVER_ALL_GENES
    if value not in NAMED_OVER:
        raise ArgumentError(
            "argument-total-counts-over",
            f"total_counts_over must be {NAMED_OVER[0]!r} (every gene measured) or {NAMED_OVER[1]!r} "
            f"(every gene of the source's gene panel, more than are stored), got {value!r}."
        )
    if not named:
        raise ArgumentError(
            "argument-total-counts-over-alone",
            "total_counts_over says what the column total_counts names covers, and no total_counts was "
            "given; name the column of each cell's total count with total_counts=."
        )
    return str(value)


def total_counts_over_by_modality(value: object, named: Mapping[str, str]) -> dict[str, str]:
    """``total_counts_over=`` of a MuData: what each named modality's column
    covers -- one value for every one, or a mapping of modality to value
    (a modality left out: ``"all genes"``)."""
    if value is None or isinstance(value, str):
        over = total_counts_over(value, named=bool(named))
        return {modality: over for modality in named}
    if not isinstance(value, Mapping):
        raise ArgumentError(
            "argument-total-counts-over-modalities",
            "With a MuData, total_counts_over is 'all genes' or 'source panel' for every column "
            "total_counts names, or a mapping of modality to one of them, for example {'rna': 'source panel'}."
        )
    unnamed = sorted(str(modality) for modality in value if modality not in named)
    if unnamed:
        raise ArgumentError(
            "argument-total-counts-over-unnamed",
            f"total_counts_over names {unnamed}, for which total_counts names no column: {sorted(named)}."
        )
    return {modality: total_counts_over(value.get(modality), named=True) for modality in named}


def require_totals_column(
    values: Any, name: str, sums: np.ndarray, cell_names: np.ndarray, *, n_genes: int, measured: np.ndarray | None = None
) -> None:
    """A named column holds each cell's total, at least the stored genes' sum
    where the cell has one (``sums`` over ``n_genes``, :func:`stored_row_totals`)."""
    label = f"total_counts names obs column {name!r}, which"
    if not isinstance(values, np.ndarray) or values.dtype.kind not in "iuf":
        raise ArgumentError("argument-total-counts-not-numbers", f"{label} is not a column of numbers.")
    numbers = values.astype(np.float64)
    if measured is not None:
        numbers = numbers[measured]
    bad = np.flatnonzero(~np.isfinite(numbers) | (numbers < 0))
    if bad.size:
        raise ArgumentError(
            "argument-total-counts-missing",
            f"{label} has {bad.size:,} {plural(int(bad.size), 'cell')} with no total of 0 or more "
            f"(first {cell_names[int(bad[0])]!r}: {float(numbers[int(bad[0])])!r})."
        )
    # Whole counts add up to a whole number exactly; estimated ones to what their type rounds each addition to.
    fractions = bool(np.any(sums % 1 > 0))
    tolerance = max(_RELATIVE_TOLERANCE, n_genes * _ROUNDING_PER_GENE) if fractions else _RELATIVE_TOLERANCE
    short = np.flatnonzero(numbers < sums * (1 - tolerance) - tolerance)
    if short.size:
        cell = int(short[0])
        raise ArgumentError(
            "argument-total-counts-below",
            f"{label} is below the sum of the genes stored for {short.size:,} "
            f"{plural(int(short.size), 'cell')} (first {cell_names[cell]!r}: {numbers[cell]:g} against "
            f"{sums[cell]:g}), so it is not each cell's total count over all genes. Name the column "
            "of total counts (scanpy's calculate_qc_metrics writes total_counts), not a log of it."
        )


def require_counts(sums: np.ndarray | None, *, has_matrix: bool) -> np.ndarray:
    """``sums`` (:func:`stored_row_totals`): a named total needs a matrix of counts."""
    if not has_matrix:
        raise ArgumentError(
            "argument-total-counts-without-expression",
            "total_counts names each cell's total count of gene_expression, and no "
            "gene_expression was supplied."
        )
    if sums is None:
        raise ArgumentError(
            "argument-total-counts-not-counts",
            "total_counts names each cell's total count, and the expression matrix does not "
            "hold counts (whole numbers of at least 0, or counts a program such as RSEM or Salmon "
            "estimated, which hold fractions): the totals normalize "
            "counts, so write the counts as X (for example adata.layers['counts'])."
        )
    return sums


def with_total_counts(
    obs: dict[str, Any],
    sums: np.ndarray | None,
    named: str | None,
    *,
    cell_names: np.ndarray,
    field_name: Callable[[str], str] | None = None,
    n_genes: int | None,
    over: str = OVER_ALL_GENES,
) -> tuple[dict[str, Any], dict[str, str] | None]:
    """``obs`` with the cells' totals, and the record of them (None: none).

    ``sums`` are :func:`stored_row_totals` of the matrix as written (None: it
    holds no counts, or there is none) over its ``n_genes`` (None: no
    matrix), each row a cell of ``obs`` in its order; ``named`` the caller's column (``total_counts=``), recorded as
    covering ``over`` (:func:`total_counts_over`); ``field_name``
    the name the viewer shows a column of ``obs`` under (a MuData modality's:
    ``<modality>:<column>``), the column itself when None.
    """
    def show(column: str) -> str:
        return column if field_name is None else field_name(column)

    if named is not None:
        counts = require_counts(sums, has_matrix=n_genes is not None)
        if named not in obs:
            raise ArgumentError("argument-total-counts-column", f"total_counts names obs column {named!r}, which obs does not hold: {sorted(obs)}.")
        require_totals_column(obs[named], named, counts, cell_names, n_genes=n_genes or 0)
        return obs, {"field": show(named), "over": over}
    if sums is None or np.isnan(sums).any():
        return obs, None
    taken = [column for column in obs if column.lower() == TOTAL_COUNTS_COLUMN]
    if taken:
        # The data's own column: recorded only when it is exactly the stored genes' sums.
        own = obs[taken[0]]
        if (
            taken[0] == TOTAL_COUNTS_COLUMN
            and isinstance(own, np.ndarray)
            and own.dtype.kind in "iuf"
            and np.array_equal(own.astype(np.float64), sums)
        ):
            return obs, {"field": show(TOTAL_COUNTS_COLUMN), "over": OVER_STORED_GENES}
        return obs, None
    # Before the original positions, which a file in priority order keeps last.
    written = {key: values for key, values in obs.items() if key != ORIGINAL_POSITION_COLUMN}
    written[TOTAL_COUNTS_COLUMN] = sums
    if ORIGINAL_POSITION_COLUMN in obs:
        written[ORIGINAL_POSITION_COLUMN] = obs[ORIGINAL_POSITION_COLUMN]
    return written, {"field": show(TOTAL_COUNTS_COLUMN), "over": OVER_STORED_GENES}
