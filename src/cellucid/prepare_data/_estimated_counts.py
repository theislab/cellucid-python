"""
Whether a matrix's values, not all whole, are counts a program estimated.

RSEM, kallisto, Salmon, alevin and STARsolo's EM share a read several genes
might have given among them, so their counts hold fractions. A cell's total of
such counts holds them too, and a column of totals the caller names
(``total_counts=``) is recorded for them as for whole counts
(:mod:`._totals`).

The rule is the web app's, which asks it of every matrix it opens
(``assets/js/data/anndata/log1p-evidence.js`` ``showsCounts``): among a few
cells' values, whole numbers of several sizes, more than an accident leaves
and with no common divisor, beside values that are no function of whole
numbers (a square root, a log1p). Values scaled, smoothed or corrected for
ambient reads do not show it. cellucid-r judges the same
(``R/estimated-counts.R``); one fixture holds the three to it
(``tests/fixtures/estimated_counts_conformance.json``).
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np

__all__ = ["FEW_CELLS", "FEW_VALUES", "FirstCells", "few_cells", "show_counts"]

#: How many cells are looked at, and how many of each one's distinct values,
#: its smallest and of the larger ones; and how many values that makes, of
#: more cells where each holds few.
FEW_CELLS = 16
FEW_VALUES = 16
FEW_FURTHER = 48
FEW_LOOKED_AT = FEW_CELLS * (FEW_VALUES + FEW_FURTHER)
#: The matrix's first cells those are taken from: enough where most droplets are empty.
_FIRST_CELLS = 256
#: So few different whole numbers may be a ceiling or a marker, not counts.
_DIFFERENT = 3
#: log10 of the chance of an accident under which values show something.
_BY_ACCIDENT = -12
#: A cell whose smallest value is of two, three or four counts still shows its unit.
_UNITS = (1, 2, 3, 4)
#: What turns a value logged in e, 2 or 10 into its natural log.
_LOG_SCALES = (1.0, math.log(2), math.log(10))


def few_cells(values: np.ndarray, cells: np.ndarray) -> list[list[float]]:
    """The distinct values above 0, ascending, the smallest :data:`FEW_VALUES`
    and :data:`FEW_FURTHER` spread evenly over the larger ones, of the
    :data:`FEW_CELLS` cells that hold most different ones, and of more where
    that makes fewer than :data:`FEW_LOOKED_AT` values; ``cells`` says which
    cell each of ``values`` is of."""
    held = values > 0
    values, cells = values[held], cells[held]
    if len(values) == 0:
        return []
    order = np.lexsort((values, cells))
    values, cells = values[order], cells[order]
    distinct = np.concatenate(([True], (np.diff(cells) != 0) | (np.diff(values) != 0)))
    values, cells = values[distinct], cells[distinct]
    _, starts, counts = np.unique(cells, return_index=True, return_counts=True)
    few: list[list[float]] = []
    taken = 0
    for i in np.argsort(-counts, kind="stable"):
        if len(few) >= FEW_CELLS and taken >= FEW_LOOKED_AT:
            break
        cell = values[starts[i] : starts[i] + int(counts[i])]
        larger = len(cell) - FEW_VALUES
        if larger > FEW_FURTHER:
            cell = np.concatenate((cell[:FEW_VALUES], cell[FEW_VALUES + np.arange(FEW_FURTHER) * larger // FEW_FURTHER]))
        few.append(cell.tolist())
        taken += len(cell)
    return few


def _rounding(dtype: np.dtype) -> float:
    """The rounding of one value of this type, a share of the value; a double is held to a single, which most were computed in."""
    return float(2.0 ** (-11 if dtype == np.float16 else -24))


def _nearest(numbers: np.ndarray) -> np.ndarray:
    return np.floor(numbers + 0.5)


def _decimal_step(values: np.ndarray, half: float) -> float:
    """The step of the decimals the values are rounded to (0.001), or 0: exact to their type."""
    for decimals in range(1, 7):
        scaled = values * 10.0**decimals
        if np.all(np.abs(scaled - _nearest(scaled)) <= 2 * half * scaled):
            return float(10.0**-decimals)
    return 0.0


def _multiples_by_accident(cell: np.ndarray, scale: float | None, half: float, step: float) -> float | None:
    """log10 of the chance that one cell's values, undone by ``scale``, are
    whole multiples of one number by accident; NaN when they are not, None
    when they cannot tell."""
    off = np.maximum(2 * half * cell, step / 2)
    if scale is None:
        number, share = cell, off / cell
    else:
        number = np.expm1(cell * scale)
        share = (number + 1) * scale * off / number + 2 * half
    ratio = number[1:] / number[0]
    error = ratio * (share[1:] + share[0])
    # Two values their rounding alone sets apart are one; a ratio known to an eighth at best may fit any unit.
    told = (error < 1 / 8) & (ratio - 1 > 2 * error)
    ratio, error = ratio[told], error[told]
    if len(ratio) == 0:
        return None
    for unit in _UNITS:
        if np.all(np.abs(ratio * unit - _nearest(ratio * unit)) <= error * unit):
            return float(math.log10(len(_UNITS)) + np.log10(np.minimum(1, 2 * error * unit)).sum())
    return math.nan


def _are_multiples(cells: Sequence[np.ndarray], scale: float | None, half: float, step: float) -> bool:
    """Whether most cells that can tell hold whole multiples of one number, read so, and could not by accident."""
    telling = [chance for cell in cells if (chance := _multiples_by_accident(cell, scale, half, step)) is not None]
    fitting = [chance for chance in telling if not math.isnan(chance)]
    return 2 * len(fitting) > len(telling) and sum(fitting) <= _BY_ACCIDENT


def _whole_by_accident(numbers: np.ndarray, off: np.ndarray, within: np.ndarray) -> float:
    """log10 of the chance that as many of ``numbers`` are whole by accident
    (its upper bound, Chernoff's), 0 when no more are than expected:
    ``within``, how close to a whole number one is it; ``off``, how far off it
    may be. One known to an eighth at best tells nothing."""
    known = 2 * off < 1 / 8
    expected = float((2 * off[known]).sum())
    whole = int(np.count_nonzero(_is_whole(numbers[known], within[known])))
    return 0.0 if whole <= expected else (whole - expected + whole * math.log(expected / whole)) / math.log(10)


def _is_whole(numbers: np.ndarray, within: np.ndarray) -> np.ndarray:
    nearest = _nearest(numbers)
    return np.asarray((nearest > 0) & (np.abs(numbers - nearest) <= within))


def show_counts(few: Sequence[Sequence[float]], dtype: np.dtype) -> bool:
    """Whether a few cells' values (:func:`few_cells`), stored in ``dtype`` and
    not all whole, are counts all the same, some of them estimates."""
    cells = [np.asarray(cell, dtype=np.float64) for cell in few]
    if not cells:
        return False
    half = _rounding(np.dtype(dtype))
    with np.errstate(over="ignore", invalid="ignore"):
        smallest = [cell[:FEW_VALUES] for cell in cells[:FEW_CELLS]]
        step = _decimal_step(np.concatenate(smallest), half)
        read_so = [scale for scale in (None, *_LOG_SCALES) if _are_multiples(smallest, scale, half, step)]
        # Log1p of whole multiples of one number, in one base and in no other reading.
        if len(read_so) == 1 and read_so[0] is not None:
            return False
        return _mostly_whole(cells, half, multiples=read_so == [None])


def _mostly_whole(cells: Sequence[np.ndarray], half: float, *, multiples: bool) -> bool:
    """``multiples``: each cell's values are whole multiples of one number, as
    counts times a half or a third are: counts only where most cells hold whole ones."""
    values = np.concatenate(cells)
    exact = 2 * half * values
    whole = _is_whole(values, exact)
    wholes = np.unique(values[whole])
    if len(wholes) < _DIFFERENT or math.gcd(*(int(number) for number in _nearest(wholes))) > 1:
        return False
    others = 1 - np.count_nonzero(whole) / len(values)
    expected = sum(1.0 if multiples else 1 - others ** len(cell) for cell in cells)
    if 2 * sum(bool(part.any()) for part in np.split(whole, np.cumsum([len(cell) for cell in cells])[:-1])) <= expected:
        return False
    off = np.maximum(exact, _decimal_step(values, half) / 2)
    if _whole_by_accident(values, off, exact) > _BY_ACCIDENT:
        return False
    # The fractions are not made of whole numbers in a way that leaves some whole: a square root, a log1p.
    fractions, off = values[~whole], off[~whole]
    makings = [(fractions**2, 2 * fractions)]
    for scale in _LOG_SCALES:
        number = np.expm1(fractions * scale)
        makings.append((number, (number + 1) * scale))
    for number, slope in makings:
        far = slope * off + 2 * half * number
        if _whole_by_accident(number, far, far) <= _BY_ACCIDENT:
            return False
    return True


class FirstCells:
    """The values of a matrix's first cells, kept while a pass goes over it block by block."""

    def __init__(self) -> None:
        self._parts: list[tuple[np.ndarray, np.ndarray]] = []

    def add(self, cells: np.ndarray, values: np.ndarray) -> None:
        """One block's ``values``, each of the cell ``cells`` says."""
        near = np.flatnonzero(cells < _FIRST_CELLS)
        if len(near):
            self._parts.append((cells[near], values[near]))

    def show_counts(self) -> bool:
        """Whether they are counts, some of them estimates (:func:`show_counts`)."""
        if not self._parts:
            return False
        cells, values = (np.concatenate(part) for part in zip(*self._parts, strict=True))
        return show_counts(few_cells(values, cells), values.dtype)
