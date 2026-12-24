"""Every copy the package makes of an ``uns``, or causes anndata or mudata to make, copies an array of numpy's
``StringDType`` (strings read from a Zarr store) as the array copies itself, never by ``deepcopy``, which ends the
process before numpy 2.2.5.
"""

from __future__ import annotations

from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from _serverless_viewer import serverless_viewer
from test_session_computed import GOLDEN, MUDATA_GOLDEN, golden_adata, golden_mudata

from cellucid import (
    add_transition_drift_to_obsm,
    apply_cellucid_session_to_anndata,
    prepare,
    restore_original_order,
)

WORDS = ["B cell", "", "a name longer than the sixteen bytes an entry holds itself"]


class NotByDeepcopy(np.ndarray):
    """An array that says when it is deep-copied: on every numpy, where only some end the process."""

    def __deepcopy__(self, memo: dict[int, Any]) -> np.ndarray:
        raise AssertionError("an array of strings was copied by deepcopy")


def with_strings(data: Any) -> Any:
    """``data`` with such an array in each ``uns``: beside the others, in ``uns['cellucid']`` and in a list."""
    strings = getattr(np.dtypes, "StringDType", None)
    if strings is None:
        pytest.skip("this numpy has no StringDType")
    for owner in [data, *(data.mod.values() if hasattr(data, "mod") else [])]:
        words = np.array(WORDS, dtype=strings()).view(NotByDeepcopy)
        owner.uns["words"] = words
        owner.uns["cellucid"] = {**owner.uns.get("cellucid", {}), "words": words}
        owner.uns["lists"] = [words, {"of": words}]
    return data


def assert_strings(data: Any, given: Any) -> None:
    """Each ``uns`` of ``data`` holds the strings, in arrays that are not those of ``given``."""
    for owner, source in zip([data, *(data.mod.values() if hasattr(data, "mod") else [])],
                             [given, *(given.mod.values() if hasattr(given, "mod") else [])], strict=True):
        for words, before in [
            (owner.uns["words"], source.uns["words"]),
            (owner.uns["cellucid"]["words"], source.uns["cellucid"]["words"]),
            (owner.uns["lists"][1]["of"], source.uns["lists"][1]["of"]),
        ]:
            assert type(words) is np.ndarray and words.dtype == before.dtype
            assert words.tolist() == WORDS
            assert not np.shares_memory(words, before)


def test_cells_put_back_in_their_order(tmp_path) -> None:
    given = with_strings(ad.read_zarr(prepare(tmp_path / "data.zarr", format="zarr", data=golden_adata(), dataset_id="d", dataset_name="D")))
    restored = restore_original_order(given)
    assert restored.obs_names.tolist() == golden_adata().obs_names.tolist()
    assert_strings(restored, given)


def test_cells_of_a_mudata_put_back_in_their_order(tmp_path) -> None:
    md = pytest.importorskip("mudata")
    given = with_strings(md.read_zarr(prepare(tmp_path / "data.zarr", format="zarr", data=golden_mudata(), dataset_id="d", dataset_name="D")))
    restored = restore_original_order(given)
    assert restored.obs_names.tolist() == golden_mudata().obs_names.tolist()
    assert_strings(restored, given)


@pytest.mark.parametrize("of", [golden_adata, golden_mudata])
def test_the_cells_selected_in_the_viewer(of) -> None:
    given = with_strings(of())
    # Of a view, too: the object's own strings are read by both, and copied by neither.
    for shown in (given, given[np.arange(given.n_obs - 1)]):
        viewer = serverless_viewer()
        viewer._handle_frontend_message({"type": "selection", "cells": bytearray(np.array([1, 4], "<u4").tobytes()), "source": "lasso"})
        cells = viewer.subset(shown)
        assert cells.obs_names.tolist() == given.obs_names[[1, 4]].tolist()
        assert_strings(cells, given)
    assert type(given.uns["words"]) is NotByDeepcopy


@pytest.mark.parametrize(("of", "session"), [(golden_adata, GOLDEN), (golden_mudata, MUDATA_GOLDEN)])
def test_a_session_applied(of, session) -> None:
    given = with_strings(of())
    # A view becomes an object of its own at the first write, by a copy of the object it is of.
    view = given[np.arange(given.n_obs)]
    assert apply_cellucid_session_to_anndata(view, session, dry_run=False).applied
    assert not view.is_view and "cellucid" in view.uns
    assert_strings(view, given)
    assert apply_cellucid_session_to_anndata(given, session, dry_run=False).applied
    assert given.uns["cellucid"]["words"].tolist() == WORDS
    pd.testing.assert_frame_equal(view.obs, given.obs)


def test_a_drift_written_to_a_view() -> None:
    given = with_strings(ad.AnnData(np.zeros((3, 1), dtype=np.float32), obs=pd.DataFrame(index=list("abc"))))
    given.obsm["X_umap"] = np.array([[0, 0], [1, 0], [0, 1]], dtype=np.float32)
    view = given[np.arange(3)]
    written = add_transition_drift_to_obsm(view, np.eye(3, dtype=np.float32), basis="umap", normalize_rows=False)
    assert view.obsm[written].shape == (3, 2)
    assert_strings(view, given)
