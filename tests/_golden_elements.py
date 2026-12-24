"""An element of an object against the shared expected values of a golden session
(``fixtures/history_golden/*.expected.json``): what an apply writes, as the golden says it, on the object's rows.
The computed results' tests (``test_session_computed.py``) and the round-trip driver
(``test_anndata_round_trip.py``) hold an object to them alike."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp


def element(obj: Any, name: str) -> Any:
    """The element ``[<modality>:]slot/key`` of an object (a modality's in ``mod``, the raw matrix's in ``raw``)."""
    modality, _, path = name.rpartition(":")
    slot, _, key = path.partition("/")
    owner = obj.mod[modality] if modality else obj
    if slot.startswith("raw."):
        owner, slot = owner.raw, slot.removeprefix("raw.")
    holder = getattr(owner, slot)
    return holder[key]


def same_number(have: Any, want: Any) -> bool:
    if want is None:
        return have is None or have is pd.NA or (isinstance(have, float) and math.isnan(have))
    # A number of the golden is a double, whatever JSON's spelling of it: a large one is written without a point, and an
    # infinity, which JSON has no number for, by its name ("-Infinity").
    if isinstance(want, (int, str)) and isinstance(have, float):
        want = float(want)
    return bool(have == want)


def assert_record(have: Any, want: Any, where: str) -> None:
    """A record as scanpy keeps it: its arrays (``{shape, values}``, by ``same_number``) as numpy arrays of the type the
    session carries, a sparse matrix (``{$sparse, shape, indptr, indices, data}``) as scipy's."""
    if isinstance(want, dict) and "$sparse" in want:
        assert sp.issparse(have) and have.format == want["$sparse"] and list(have.shape) == want["shape"], where
        assert have.indptr.tolist() == want["indptr"] and have.indices.tolist() == want["indices"], where
        assert all(same_number(float(value), expected) for value, expected in zip(have.data, want["data"], strict=True)), where
        return
    if isinstance(want, dict) and set(want) == {"shape", "values"}:
        assert isinstance(have, np.ndarray) and list(have.shape) == want["shape"], where
        flat = have.reshape(-1).tolist()
        assert all(same_number(value, expected) for value, expected in zip(flat, want["values"], strict=True)), where
        return
    if isinstance(want, dict):
        assert isinstance(have, dict) and sorted(have) == sorted(want), where
        for key, item in want.items():
            assert_record(have[key], item, f"{where}.{key}")
        return
    if isinstance(want, list):
        assert len(have) == len(want), where
        # A list of nothing is text, as the web app's copy writes it (anndata would write an empty list as float64).
        if not want:
            assert np.asarray(have).dtype.kind in "OUT", where
        for index, item in enumerate(want):
            assert_record(have[index], item, f"{where}[{index}]")
        return
    assert have == want, where


def assert_element(obj: Any, name: str, want: dict[str, Any], *, relabel: dict[str, str] | None = None) -> None:
    """The element ``name`` of ``obj`` holds what the shared expected values say, on the object's rows."""
    have = element(obj, name)
    if "categories" in want:
        assert isinstance(have.dtype, pd.CategoricalDtype) and not have.cat.ordered, name
        assert have.cat.categories.tolist() == [(relabel or {}).get(category, category) for category in want["categories"]], name
        assert have.cat.codes.tolist() == want["codes"], name
    elif "encoding" in want:
        # Whole numbers or booleans with rows outside: pandas' nullable dtype, those rows masked.
        assert str(have.dtype) == ("boolean" if want["encoding"] == "nullable-boolean" else str(have.dtype)), name
        assert isinstance(have.dtype, pd.api.extensions.ExtensionDtype), name
        assert [None if value is pd.NA else value for value in have.tolist()] == want["values"], name
    elif "dtype" in want:
        assert str(have.dtype) == want["dtype"], name
        assert all(same_number(value, expected) for value, expected in zip(have.tolist(), want["values"], strict=True)), name
    elif "of" in want:
        # Counts without their ambient RNA: float32, in whatever layout the object's own counts are.
        assert have.dtype == np.float32 and list(have.shape) == want["shape"], name
        rows = sp.csr_matrix(have)
        rows.sort_indices()
        assert rows.nnz == want["nnz"], name
        assert float(rows.data.astype(np.float64).sum()) == pytest.approx(want["data_sum"], rel=1e-9), name
        for cell, row in want["rows"].items():
            line = slice(rows.indptr[int(cell)], rows.indptr[int(cell) + 1])
            assert rows.indices[line].tolist() == row["indices"], f"{name} row {cell}"
            assert all(same_number(value, wanted) for value, wanted in zip(rows.data[line].tolist(), row["data"], strict=True)), f"{name} row {cell}"
    elif "rows" in want and isinstance(want["rows"], list):
        if "columns" in want:
            # A table: a data frame indexed by the object's names on its axis, its columns named.
            assert isinstance(have, pd.DataFrame) and have.columns.tolist() == want["columns"], name
            have = have.to_numpy()
        assert isinstance(have, np.ndarray) and list(have.shape) == want["shape"], name
        for row, expected in zip(have, want["rows"], strict=True):
            if expected is None:
                assert np.isnan(row).all(), name
            else:
                assert all(same_number(value, wanted) for value, wanted in zip(row.tolist(), expected, strict=True)), name
    elif "table" in want:
        # A table of rows of its own: its columns in their order, text as text and numbers in their own type; a column of
        # a labeling's categories by the names an apply gave them.
        assert isinstance(have, pd.DataFrame) and have.columns.tolist() == [column["name"] for column in want["table"]], name
        for column in want["table"]:
            held, where = have[column["name"]], f"{name}[{column['name']}]"
            if column["dtype"] == "text":
                names = (relabel or {}) if column["name"] in want["labels"] else {}
                assert pd.api.types.is_string_dtype(held), where
                assert held.tolist() == [names.get(value, value) for value in column["values"]], where
            else:
                assert str(held.dtype) == column["dtype"], where
                assert all(same_number(value, expected) for value, expected in zip(held.tolist(), column["values"], strict=True)), where
    elif "nnz" in want:
        assert sp.issparse(have) and have.format == "csr" and have.dtype == np.float32, name
        assert list(have.shape) == want["shape"] and have.nnz == want["nnz"], name
        assert have.indptr.tolist() == want["indptr"], name
        assert int(have.indices.astype(np.int64).sum()) == want["index_sum"], name
        assert float(have.data.astype(np.float64).sum()) == pytest.approx(want["data_sum"], rel=1e-6), name
        for cell, row in want["rows"].items():
            start, end = have.indptr[int(cell)], have.indptr[int(cell) + 1]
            assert have.indices[start:end].tolist() == row["indices"] and [float(value) for value in have.data[start:end]] == row["data"], name
    else:
        assert_record(have, want["value"], name)


def codec_record(value: Any) -> Any:
    """A record of ``apply.analyses`` as an object holds it: ``$records`` a record array, ``$frame`` a data frame."""
    if isinstance(value, dict) and "$records" in value:
        fields = value["$records"]["fields"]
        return [(field["name"], field["values"]) for field in fields]
    if isinstance(value, dict) and "$frame" in value:
        frame = value["$frame"]
        return pd.DataFrame({column["name"]: column["values"] for column in frame["columns"]}, index=pd.Index(frame["index"]))
    return value


def assert_analysis(held: Any, want: dict[str, Any], where: str) -> None:
    """An analysis's record in ``uns``, as the shared expected values say: scanpy's of a Marker genes result, or an
    enrichment's."""
    (assert_enrichment if "table" in want else assert_rank_genes_groups)(held, want, where)


def assert_enrichment(held: Any, want: dict[str, Any], where: str) -> None:
    """A record ``uns['enrichment']``: its settings, its library file and its table, text as text, a number there is
    none of NaN."""
    assert isinstance(held, dict) and sorted(held) == sorted(want), where
    assert_record({key: item for key, item in held.items() if key != "table"}, {key: item for key, item in want.items() if key != "table"}, where)
    frame, expected = held["table"], codec_record(want["table"])
    assert isinstance(frame, pd.DataFrame) and frame.index.tolist() == expected.index.tolist(), where
    assert frame.columns.tolist() == expected.columns.tolist(), where
    for name in frame.columns:
        assert all(same_number(value, item) for value, item in zip(frame[name].tolist(), expected[name].tolist(), strict=True)), f"{where}.{name}"


def assert_rank_genes_groups(held: Any, want: dict[str, Any], where: str) -> None:
    """A record ``uns['rank_genes_groups']`` as scanpy keeps it, and as the shared expected values say."""
    # anndata reads a dict back with its keys sorted.
    assert isinstance(held, dict) and sorted(held) == sorted(want), where
    assert held["params"] == want["params"], where
    widths = {"scores": "<f4", "logfoldchanges": "<f4", "pvals": "<f8", "pvals_adj": "<f8"}
    for key in ("names", "scores", "logfoldchanges", "pvals", "pvals_adj"):
        array = np.asarray(held[key])
        fields = codec_record(want[key])
        assert array.dtype.names == tuple(name for name, _ in fields), f"{where}.{key}"
        for name, values in fields:
            column = array[name]
            if key == "names":
                # Fixed-width text as written; anndata reads text fields back as objects.
                assert column.dtype.kind in ("U", "O") and [str(item) for item in column] == values, f"{where}.{key}.{name}"
            else:
                assert column.dtype == np.dtype(widths[key]), f"{where}.{key}.{name}"
                assert all(same_number(float(have), value) for have, value in zip(column, values, strict=True)), f"{where}.{key}.{name}"
    for key in ("pts", "pts_rest"):
        if key not in want:
            continue
        frame, expected = held[key], codec_record(want[key])
        assert isinstance(frame, pd.DataFrame) and frame.index.tolist() == expected.index.tolist(), f"{where}.{key}"
        assert frame.columns.tolist() == expected.columns.tolist() and (frame.dtypes == np.float64).all(), f"{where}.{key}"
        assert np.array_equal(frame.to_numpy(), expected.to_numpy(dtype=np.float64)), f"{where}.{key}"
