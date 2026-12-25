"""Integer columns that hold identifiers: whole numbers past 2^53.

No double holds an integer past 2^53 exactly, and such integers are
identifiers (a database id, a barcode hashed to an integer), never
measurements. The web app therefore reads an obs column of 64-bit integers
holding one as its exact decimal text, a text column (``values.js``
``readExactIntegers``; a categorical's integer labels likewise), and says
why. What this package hands the viewer or writes back from it reads such a
column the same way: the labels a session names are those texts.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

#: The largest integer a double holds exactly together with its neighbors (2^53 - 1):
#: JavaScript's Number.MAX_SAFE_INTEGER. The viewer reads numbers as doubles, so a
#: larger integer would reach it rounded; such a column is carried as text instead.
SAFE_INTEGER_MAX = 2**53 - 1

#: Why such a column is text, as the viewer says it (``UNSAFE_INTEGERS_AS_TEXT``).
UNSAFE_INTEGERS_AS_TEXT = (
    "Read as text: it holds whole numbers past 2^53, which are identifiers, not measurements, "
    "and no number holds them exactly."
)


def holds_unsafe_integers(values: Any) -> bool:
    """Whether a NumPy or pandas integer column (including Arrow-backed columns)
    holds a value past the safe integers (beyond +/-(2^53 - 1)); missing values
    are not data. Any other column holds none."""
    dtype = getattr(values, "dtype", None)
    if dtype is None:
        values = np.asarray(values)
        dtype = values.dtype
    numpy_dtype = getattr(dtype, "numpy_dtype", dtype)
    if not isinstance(numpy_dtype, np.dtype) or numpy_dtype.kind not in "iu":
        return False
    if isinstance(values, (pd.Series, pd.Index, pd.api.extensions.ExtensionArray)):
        # A missing value can promote the whole column to float64. Zero is safe for both bounds.
        present = values.to_numpy(dtype=numpy_dtype, na_value=0)
    else:
        present = np.asarray(values)
    if present.size == 0:
        return False
    if numpy_dtype.kind == "u":
        return bool(present.max() > SAFE_INTEGER_MAX)
    return bool(present.max() > SAFE_INTEGER_MAX or present.min() < -SAFE_INTEGER_MAX)


def as_exact_text(series: pd.Series) -> pd.Series:
    """An integer column as its exact decimal texts (None where missing), same index."""
    missing = series.isna().to_numpy()
    numbers = series.to_numpy(dtype=getattr(series.dtype, "numpy_dtype", series.dtype), na_value=0)
    text = np.array([None if gone else str(int(number)) for number, gone in zip(numbers, missing, strict=True)], dtype=object)
    return pd.Series(text, index=series.index, name=series.name)
