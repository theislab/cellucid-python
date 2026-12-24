"""The obsm column name rule (``cellucid.anndata_session._obsm_fields``).

One column of one ``obsm`` element is a field of the cells, ``<key>[<i>]``
for an array's column (from 0) and ``<key>[<name>]`` for a data frame's. The
web app (``data/obsm-column-fields.js``) and cellucid-r (``R/obsm-fields.R``)
hold the same rule; ``obsm_column_fields.json`` is the cases the three run,
the web app's byte for byte. An object's ``obsm`` gives the rule its entries,
and a field named by it is read from the column it names.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import pytest
from _refusals import refused
from _web_root import assert_shared_file
from scipy import sparse

from cellucid.anndata_session._mudata import MuDataSessionView
from cellucid.anndata_session._obsm_fields import (
    obsm_column_fields,
    obsm_column_names,
    obsm_column_values,
    obsm_entries_of,
    obsm_name_lists,
    parse_obsm_column_key,
    unlisted_obsm_column_words,
)

FIXTURE = Path(__file__).parent / "fixtures" / "obsm_column_fields.json"
CASES = json.loads(FIXTURE.read_text(encoding="utf-8"))


def test_the_cases_are_the_web_apps_byte_for_byte() -> None:
    assert_shared_file("tests/fixtures/obsm_column_fields.json", "tests/fixtures/obsm-column-fields.json")


@pytest.mark.core
@pytest.mark.parametrize("case", CASES["cases"], ids=[case["name"] for case in CASES["cases"]])
def test_the_rule_gives_the_shared_cases_fields_unlisted_columns_and_parses(case: dict[str, Any]) -> None:
    assert CASES["schema"] == 1
    fields, unlisted = obsm_column_fields(case["entries"], case["obsKeys"])
    assert fields == case["fields"]
    assert unlisted == case["unlisted"]
    for parse in case["parse"]:
        named = parse_obsm_column_key(parse["key"], case["entries"])
        want = parse["names"]
        assert named == (None if want is None else (want["key"], want["column"])), parse["key"]


@pytest.mark.core
def test_the_uns_lists_that_may_name_an_arrays_columns_and_which_list_names_them() -> None:
    for case in CASES["nameLists"]:
        assert obsm_name_lists(case["key"]) == case["lists"], case["key"]
    for case in CASES["names"]:
        assert obsm_column_names(case["list"], case["width"]) == case["names"], case["list"]
        assert obsm_column_names(np.asarray(case["list"], dtype=object), case["width"]) == case["names"], case["list"]
    # A table, or a list of anything but text, names nothing.
    assert obsm_column_names(np.asarray([[1.0, 2.0]]), 1) is None
    assert obsm_column_names([1, 2], 2) is None
    assert obsm_column_names("ab", 2) is None


@pytest.mark.core
def test_an_entry_the_rule_cannot_read_is_refused() -> None:
    with refused("argument-obsm-entry"):
        obsm_column_fields([{"key": "", "kind": "array", "width": 1}], [])
    with refused("argument-obsm-entry"):
        parse_obsm_column_key("X[0]", [{"key": "X", "kind": "array", "width": -1}])
    with refused("argument-obsm-entry"):
        obsm_column_fields([{"key": "X", "kind": "frame", "columns": [0]}], [])
    with refused("argument-obsm-entry"):
        obsm_column_fields([{"key": "X", "kind": "sparse"}], [])


@pytest.mark.core
def test_an_objects_obsm_gives_the_entries_and_a_column_is_read_by_its_name() -> None:
    fates = pd.DataFrame({"Alpha": [0.1, 0.2, 0.3], "Beta cells": [0.9, 0.8, 0.7]}, index=["c0", "c1", "c2"])
    adata = ad.AnnData(obs=pd.DataFrame(index=["c0", "c1", "c2"]))
    adata.obsm["X_pca"] = np.arange(9, dtype=np.float32).reshape(3, 3)
    adata.obsm["fates"] = fates
    adata.obsm["velocity_length"] = np.array([5.0, 6.0, 7.0])
    adata.obsm["X_sparse"] = sparse.csr_matrix(np.array([[0.0, 1.0], [2.0, 0.0], [0.0, 3.0]]))
    # An array of text has no column the viewer offers.
    adata.obsm["labels"] = np.array([["a"], ["b"], ["c"]], dtype=object)
    # totalVI's proteins: an array, its columns' names in uns.
    adata.obsm["protein_expression"] = np.array([[1, 2], [3, 4], [5, 6]])
    adata.uns["protein_names"] = np.array(["CD3", "CD19"], dtype=object)
    # Coordinates stacked from column vectors: two columns, an axis of one entry after them; and four values a cell in two axes.
    adata.obsm["stacked"] = np.arange(6, dtype=np.float32).reshape(3, 2, 1)
    adata.obsm["cube"] = np.zeros((3, 2, 2))
    entries = obsm_entries_of(adata)
    assert entries == [
        {"key": "X_pca", "kind": "array", "width": 3},
        {"key": "fates", "kind": "frame", "columns": ["Alpha", "Beta cells"]},
        {"key": "velocity_length", "kind": "array", "width": 1},
        {"key": "X_sparse", "kind": "array", "width": 2},
        {"key": "protein_expression", "kind": "frame", "columns": ["CD3", "CD19"]},
        {"key": "stacked", "kind": "array", "width": 2},
    ]

    def read(key: str) -> list[float]:
        named = parse_obsm_column_key(key, entries)
        assert named is not None, key
        return [float(value) for value in obsm_column_values(adata, named)]

    assert read("X_pca[2]") == [2.0, 5.0, 8.0]
    assert read("fates[Beta cells]") == [0.9, 0.8, 0.7]
    assert read("velocity_length[0]") == [5.0, 6.0, 7.0]
    assert read("X_sparse[1]") == [1.0, 0.0, 3.0]
    assert read("protein_expression[CD19]") == [2.0, 4.0, 6.0]
    assert read("stacked[1]") == [1.0, 3.0, 5.0]
    assert parse_obsm_column_key("protein_expression[0]", entries) is None
    assert parse_obsm_column_key("labels[0]", entries) is None
    assert unlisted_obsm_column_words({"key": "X_pca[0]", "obsm": "X_pca", "column": 0, "reason": "obs"}) == (
        "obsm['X_pca'] column 0 is not listed: obs holds a column named X_pca[0]."
    )
    assert unlisted_obsm_column_words({"key": "t[a]", "obsm": "t", "column": "a", "reason": "ambiguous"}) == (
        "obsm['t'] column 'a' is not listed: t[a] names a column of another obsm element too."
    )


@pytest.mark.core
def test_a_mudatas_modality_array_is_named_under_its_modality_on_the_shared_cells() -> None:
    names = ["c0", "c1", "c2"]
    rna = ad.AnnData(X=np.zeros((3, 1), dtype=np.float32), obs=pd.DataFrame(index=names), var=pd.DataFrame(index=["g"]))
    rna.obsm["X_pca"] = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    prot = ad.AnnData(X=np.zeros((2, 1), dtype=np.float32), obs=pd.DataFrame(index=["c0", "c2"]), var=pd.DataFrame(index=["p"]))
    prot.obsm["X_pca"] = np.array([[7.0], [8.0]])
    prot.obsm["stacked"] = np.array([[[1.0], [2.0]], [[3.0], [4.0]]])
    prot.obsm["scores"] = np.array([[1.0, 2.0], [3.0, 4.0]])
    prot.uns["scores_columns"] = ["a", "b"]
    view = MuDataSessionView(md.MuData({"rna": rna, "prot": prot}), "rna")
    entries = obsm_entries_of(view)
    # The masks of what each modality measured (boolean) are no entry.
    assert {entry["key"] for entry in entries} == {"rna:X_pca", "prot:X_pca", "prot:stacked", "prot:scores"}
    named = parse_obsm_column_key("prot:X_pca[0]", entries)
    assert named == ("prot:X_pca", 0)
    values = obsm_column_values(view, named)
    # A cell the modality did not measure has no value.
    assert values[[0, 2]].tolist() == [7.0, 8.0] and np.isnan(values[1])
    # Its array's columns are named in its own uns.
    assert obsm_column_values(view, ("prot:scores", "b"))[[0, 2]].tolist() == [2.0, 4.0]
    assert obsm_column_values(view, ("prot:stacked", 1))[[0, 2]].tolist() == [2.0, 4.0]
