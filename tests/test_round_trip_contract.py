"""The round trip: what a person made in the viewer, pulled into an AnnData in
one call, and columns and gene sets pushed into the viewer.

The viewer's side is played by a fake that sends what ``app/viewer-host/results.js``
sends -- a snapshot (every result, then the ``results`` inventory), then each
change -- through the notebook's own event path (``_handle_frontend_message``),
frames and all. Nothing in the round trip asks the viewer and waits: every
call reads what it already sent.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from _serverless_viewer import serverless_viewer
from _web_root import assert_shared_file

import cellucid
import cellucid.jupyter as jupyter
from cellucid._category_colors import default_category_color
from cellucid.anndata_session._results import field_push_params, read_obs_names
from cellucid.jupyter import _wire as wire

N_OBS = 6
#: The epoch of the fake page's results (one page's account of one dataset).
EPOCH = "0123456789abcdef"
OBS_NAMES = [f"cell-{index}" for index in range(N_OBS)]


def _adata() -> ad.AnnData:
    # CELLxGENE-shaped: the var index is Ensembl ids, the symbols in feature_name.
    return ad.AnnData(
        X=np.zeros((N_OBS, 2), dtype=np.float32),
        obs=pd.DataFrame({"leiden": pd.Categorical(["0", "1", "0", "2", "1", "0"])}, index=OBS_NAMES),
        var=pd.DataFrame({"feature_name": ["CD3E", "MS4A1"]}, index=["ENSG00000198851", "ENSG00000156738"]),
    )


def _result(
    kind: str,
    result_id: str,
    meta: dict[str, Any],
    *,
    cells: list[int] | None,
    values: np.ndarray | None = None,
    revision: int = 1,
    n_obs: int = N_OBS,
    epoch: str = EPOCH,
) -> dict[str, Any]:
    """One ``result`` event as the channel hands it over: header fields and body."""
    body = b""
    if cells is not None:
        body += np.asarray(cells, dtype="<u4").tobytes()
    value_type = None
    if values is not None:
        value_type = {"u1": "uint8", "u2": "uint16", "u4": "uint32", "f4": "float32", "f8": "float64"}[
            values.dtype.str[1:]
        ]
        body += values.astype(values.dtype.newbyteorder("<")).tobytes()
    return {
        "type": "result",
        "epoch": epoch,
        "revision": revision,
        "kind": kind,
        "id": result_id,
        "nObs": n_obs,
        "meta": meta,
        "cells": None if cells is None else len(cells),
        "values": value_type,
        "body": bytearray(body),
    }


def _highlight(result_id: str, cells: list[int], **meta: Any) -> dict[str, Any]:
    return _result(
        "highlight",
        result_id,
        {"label": meta.get("label", "Lasso selection"), "tool": "lasso", "pageId": "page_1",
         "pageName": "Page 1", "color": "#e41a1c", "enabled": True},
        cells=cells,
    )


def _viewer_results(*, open_cells: list[int] | None = None) -> list[dict[str, Any]]:
    """What a viewer holds: two highlights, a label field, a score, a pushed
    column, two columns a computation made (Leiden's labels beside the file's
    own ``leiden``, and a count of each cell), a gene set, the visible cells
    and the open cells."""
    if open_cells is None:
        open_count = N_OBS
        cats = np.array([0, 1, 0, 255, 1, 0], dtype=np.uint8)
    else:
        open_count = len(open_cells)
        cats = np.array([0, 1, 255, 1][:open_count], dtype=np.uint8)
    return [
        _result("subset", "open", {"digest": "0123456789abcdef"}, cells=open_cells),
        _highlight("highlight_1", [0, 2]),
        _highlight("highlight_2", [3], label="Picked"),
        _result("categorical", "user_cat_1", {"key": "annotation", "categories": ["B", "T"],
                                              "colors": ["#123456", "#0077c8"], "origin": "user"},
                cells=open_cells, values=cats),
        # A Gene signature's score: a computed column, NaN where a cell has no score.
        _result("continuous", "obs/T_cells", {"key": "T_cells", "origin": "computed"},
                cells=open_cells, values=np.array([np.nan, 0.5, np.nan, -1.0, np.nan, np.nan][:open_count], dtype=np.float32)),
        _result("continuous", "user_obs_value_1", {"key": "leiden_copy", "origin": "notebook"},
                cells=open_cells, values=np.zeros(open_count, dtype=np.float32)),
        _result("categorical", "obs/leiden_2", {"key": "leiden_2", "categories": ["0", "1"],
                                                "colors": ["#1f77b4", "#ff7f0e"], "origin": "computed"},
                cells=open_cells, values=np.arange(open_count, dtype=np.uint8) % 2),
        _result("continuous", "obs/total_counts", {"key": "total_counts", "origin": "computed"},
                cells=open_cells, values=np.arange(open_count, dtype=np.float32) * 100),
        _result("geneSet", "gene_set_1", {"name": "T", "description": "", "genes": ["ENSG00000198851"],
                                          "symbols": ["CD3E"], "origin": "notebook"},
                cells=[]),
        _result("visibility", "visible", {}, cells=[0, 1, 2]),
    ]


def send_snapshot(viewer: Any, held: list[dict[str, Any]], *, epoch: str = EPOCH, dataset: str = "demo") -> None:
    """What the viewer sends once its dataset opened: every result, then the inventory."""
    items = []
    for revision, event in enumerate(held, start=1):
        viewer._handle_frontend_message({**event, "epoch": epoch, "revision": revision})
        items.append({"kind": event["kind"], "id": event["id"], "revision": revision})
    viewer._handle_frontend_message(
        {"type": "results", "epoch": epoch, "dataset": dataset, "revision": len(held), "nObs": N_OBS, "items": items}
    )


class FakeViewer:
    """The viewer: its snapshot sent, and its answers to the actions sent to it
    (a pushed column and a gene set publish their result, then the action's
    answer; any other action is answered with no outcome)."""

    def __init__(self, viewer: Any, held: list[dict[str, Any]]) -> None:
        self.viewer = viewer
        self.sent: list[Any] = []
        viewer.state.ready = {"n_cells": N_OBS, "n_obs": N_OBS, "dimensions": 2}
        viewer._obs_names_cache = pd.Index(OBS_NAMES)
        send_snapshot(viewer, held)

    def send(self, message: dict[str, Any]) -> bool:
        frame = wire._require_frontend_message(message)
        self.sent.append((message, frame))
        if message["type"] != "action":
            return True
        params = message["params"]
        outcome: Any = None
        if message["action"] == "field.push":
            meta = (
                {"key": params["key"], "categories": params["categories"],
                 "colors": [default_category_color(index) for index in range(len(params["categories"]))],
                 "origin": "notebook"}
                if params["kind"] == "categorical"
                else {"key": params["key"], "origin": "notebook"}
            )
            cells = None if params["cells"] is None else np.asarray(params["cells"]).tolist()
            self.viewer._handle_frontend_message(
                _result(params["kind"], f"pushed:{params['key']}", meta, cells=cells,
                        values=np.asarray(params["values"]), revision=50)
            )
            outcome = {"name": params["key"], "kind": params["kind"], "id": f"pushed:{params['key']}"}
        elif message["action"] == "gene-set.save":
            self.viewer._handle_frontend_message(
                _result("geneSet", "gene_set_1", {"name": params["name"], "description": params["description"],
                                                  "genes": params["genes"], "symbols": None,
                                                  "origin": "notebook"},
                        cells=[], revision=51)
            )
        body = bytearray(json.dumps(outcome).encode("utf-8"))
        self.viewer._handle_frontend_message({
            "type": "action_result", "requestId": message["requestId"],
            "step": {"id": "s1", "label": message["action"]}, "unrecorded": None, "body": body,
        })
        return True


@pytest.fixture
def connected(monkeypatch: pytest.MonkeyPatch):
    def make(held: list[dict[str, Any]] | None = None):
        viewer = serverless_viewer()
        fake = FakeViewer(viewer, _viewer_results() if held is None else held)
        monkeypatch.setattr(viewer, "send_message", fake.send)
        return viewer, fake

    return make


def test_one_pull_writes_every_highlight_label_and_score_with_one_naming_scheme(connected) -> None:
    viewer, _fake = connected()
    adata = _adata()
    summary = viewer.pull(adata)
    obs = adata.obs
    assert obs["cellucid_highlight__Page_1__Lasso_selection"].tolist() == [True, False, True, False, False, False]
    assert obs["cellucid_highlight__Page_1__Lasso_selection"].dtype == bool
    assert obs["cellucid_highlight__Page_1__Picked"].tolist() == [False, False, False, True, False, False]
    assert list(obs["annotation"].cat.categories) == ["B", "T"]
    assert obs["annotation"].astype(object).where(obs["annotation"].notna(), None).tolist() == [
        "B", "T", "B", None, "T", "B",
    ]
    assert obs["T_cells"].dtype == np.float32
    np.testing.assert_array_equal(obs["T_cells"].to_numpy(), [np.nan, 0.5, np.nan, -1.0, np.nan, np.nan])
    # A column the notebook pushed comes back only when asked for, and the
    # visible cells only when asked for.
    assert "leiden_copy" not in obs and "cellucid_visible" not in obs
    assert summary.skipped == {"continuous:user_obs_value_1": "pushed from a notebook (include_pushed=True brings it back)"}
    # Leiden's labels and a count a computation made in the viewer, each under
    # its key: the labels in the colors the viewer shows them in.
    assert list(obs["leiden_2"].cat.categories) == ["0", "1"]
    assert obs["leiden_2"].astype(str).tolist() == ["0", "1", "0", "1", "0", "1"]
    assert adata.uns["leiden_2_colors"] == ["#1f77b4", "#ff7f0e"]
    assert obs["total_counts"].dtype == np.float32
    np.testing.assert_array_equal(obs["total_counts"].to_numpy(), [0, 100, 200, 300, 400, 500])
    assert adata.uns["cellucid"]["pulled"]["total_counts"] == {
        "kind": "continuous", "id": "obs/total_counts", "pulled_from": "viewer", "key": "total_counts",
        "origin": "computed"}
    assert set(summary.columns) == {
        "cellucid_highlight__Page_1__Lasso_selection", "cellucid_highlight__Page_1__Picked", "annotation", "T_cells",
        "leiden_2", "total_counts",
    }
    assert summary.columns["cellucid_highlight__Page_1__Picked"]["label"] == "Picked"
    assert adata.uns["cellucid"]["gene_sets"] == {"T": {
        "genes": ["ENSG00000198851"], "symbols": ["CD3E"], "description": "", "origin": "notebook",
        "pulled_from": "viewer", "id": "gene_set_1"}}
    # The genes name rows of var as this object names them (CELLxGENE: Ensembl ids).
    assert set(adata.uns["cellucid"]["gene_sets"]["T"]["genes"]) <= set(adata.var_names)
    assert list(adata.var.loc[adata.uns["cellucid"]["gene_sets"]["T"]["genes"], "feature_name"]) == ["CD3E"]
    assert set(adata.uns["cellucid"]["pulled"]) == set(summary.columns)
    assert adata.uns["cellucid"]["pulled"]["annotation"] == {
        "kind": "categorical", "id": "user_cat_1", "pulled_from": "viewer", "key": "annotation", "origin": "user"}
    # The colors the viewer shows the field in (its result carries them);
    # a column of no categories takes none.
    assert adata.uns["annotation_colors"] == ["#123456", "#0077c8"]
    assert not any(key.endswith("_colors") for key in adata.uns if key not in {"annotation_colors", "leiden_2_colors"})


def test_computed_columns_are_fields_a_pull_leaves_out_with_fields_false(connected) -> None:
    viewer, _fake = connected()
    adata = _adata()
    summary = viewer.pull(adata, fields=False)
    assert "leiden_2" not in adata.obs and "total_counts" not in adata.obs and "annotation" not in adata.obs
    # A Gene signature's score is a computed column as any other.
    assert "T_cells" not in adata.obs and set(summary.columns) == {"cellucid_highlight__Page_1__Lasso_selection", "cellucid_highlight__Page_1__Picked"}
    # The computed result gone from the viewer (removed there): its column goes at the next pull.
    viewer.pull(adata)
    assert "leiden_2" in adata.obs
    viewer._handle_frontend_message({"type": "result_removed", "epoch": EPOCH, "revision": 20, "kind": "categorical",
                                     "id": "obs/leiden_2"})
    summary = viewer.pull(adata)
    assert summary.removed == ["leiden_2"] and "leiden_2" not in adata.obs and "leiden_2_colors" not in adata.uns


def test_a_second_pull_replaces_its_own_columns_and_removes_the_gone_ones(connected) -> None:
    viewer, _fake = connected()
    adata = _adata()
    viewer.pull(adata, visibility=True)
    assert adata.obs["cellucid_visible"].tolist() == [True, True, True, False, False, False]
    # The person deletes a highlight: the viewer says so, and the next pull removes its column.
    viewer._handle_frontend_message({"type": "result_removed", "epoch": EPOCH, "revision": 20, "kind": "highlight", "id": "highlight_2"})
    summary = viewer.pull(adata)
    assert "cellucid_highlight__Page_1__Picked" not in adata.obs
    # The visible cells were left out of this pull, not removed in the viewer.
    assert "cellucid_visible" in adata.obs
    assert summary.removed == ["cellucid_highlight__Page_1__Picked"]
    assert "cellucid_highlight__Page_1__Lasso_selection" in adata.obs


def test_prune_removes_only_what_the_viewer_no_longer_holds(connected) -> None:
    viewer, _fake = connected()
    adata = _adata()
    viewer.pull(adata, include_pushed=True)
    assert "leiden_copy" in adata.obs
    # Results left out of a pull keep their columns: highlights, pushed fields.
    summary = viewer.pull(adata, highlights=False)
    assert summary.removed == [] and "cellucid_highlight__Page_1__Lasso_selection" in adata.obs and "leiden_copy" in adata.obs
    # The viewer drops its gene set: the next pull drops it from uns too.
    viewer._handle_frontend_message({"type": "result_removed", "epoch": EPOCH, "revision": 30, "kind": "geneSet",
                                     "id": "gene_set_1"})
    summary = viewer.pull(adata)
    assert summary.removed_gene_sets == ["T"] and adata.uns["cellucid"]["gene_sets"] == {}


def test_a_file_pull_and_a_viewer_pull_keep_each_others_columns(connected, tmp_path: Path) -> None:
    viewer, _fake = connected()
    adata = _adata()
    (tmp_path / "groups.csv").write_text('obs_name,groups\nkind,categorical\ncategories,"[""a"",""b""]"\ncell-0,a\ncell-1,b\n', encoding="utf-8")
    cellucid.pull(adata, tmp_path / "groups.csv")
    summary = viewer.pull(adata)
    assert "groups" in adata.obs and summary.removed == []
    assert adata.uns["cellucid"]["pulled"]["groups"]["pulled_from"] == "groups.csv"
    # A file column of a name the viewer wants is another source's: a conflict.
    (tmp_path / "annotation.csv").write_text('obs_name,annotation\nkind,categorical\ncategories,"[""a""]"\ncell-0,a\n', encoding="utf-8")
    with pytest.raises(ValueError, match="'annotation'"):
        cellucid.pull(adata, tmp_path / "annotation.csv")


def test_a_suffixed_column_is_written_again_where_it_was(connected) -> None:
    viewer, _fake = connected()
    adata = _adata()
    adata.obs["annotation"] = "mine"
    for _ in range(3):
        summary = viewer.pull(adata, on_conflict="suffix")
        assert "annotation_2" in summary.columns and summary.removed == []
    assert [column for column in adata.obs if column.startswith("annotation")] == ["annotation", "annotation_2"]
    for _ in range(2):
        viewer.pull(adata, on_conflict="suffix", prune=False)
    assert [column for column in adata.obs if column.startswith("annotation")] == ["annotation", "annotation_2"]


def test_a_column_cellucid_did_not_write_is_a_conflict_settled_by_on_conflict(connected) -> None:
    viewer, _fake = connected()
    adata = _adata()
    adata.obs["annotation"] = "mine"
    with pytest.raises(ValueError, match="'annotation'.*on_conflict='replace'"):
        viewer.pull(adata)
    assert list(adata.obs.columns) == ["leiden", "annotation"]
    viewer.pull(adata, on_conflict="suffix")
    assert (adata.obs["annotation"] == "mine").all()
    assert "annotation_2" in adata.obs
    summary = viewer.pull(adata, on_conflict="replace")
    assert list(adata.obs["annotation"].cat.categories) == ["B", "T"]
    # The same result, now under the name asked for: its suffixed column goes.
    assert summary.removed == ["annotation_2"] and "annotation_2" not in adata.obs


def test_a_subsampled_viewer_leaves_its_unopened_cells_unknown(connected) -> None:
    viewer, _fake = connected(_viewer_results(open_cells=[0, 2, 3, 4]))
    adata = _adata()
    viewer.pull(adata)
    highlight = adata.obs["cellucid_highlight__Page_1__Lasso_selection"]
    assert str(highlight.dtype) == "boolean"
    assert highlight.tolist() == [True, pd.NA, True, False, False, pd.NA]
    annotation = adata.obs["annotation"].astype(object)
    assert annotation.where(annotation.notna(), None).tolist() == ["B", None, "T", None, "T", None]


def test_a_pull_into_another_dataset_is_refused(connected) -> None:
    viewer, _fake = connected()
    with pytest.raises(ValueError, match="dataset of 6 cells and this object has 5"):
        viewer.pull(_adata()[:5].copy())


def test_before_its_snapshot_or_with_one_short_the_viewer_holds_no_results() -> None:
    viewer = serverless_viewer()
    with pytest.raises(RuntimeError, match="has not sent what it holds yet"):
        viewer.pull(_adata())
    viewer._handle_frontend_message(
        {"type": "results", "epoch": EPOCH, "dataset": "demo", "revision": 1, "nObs": N_OBS,
         "items": [{"kind": "highlight", "id": "highlight_1", "revision": 1}]}
    )
    with pytest.raises(RuntimeError, match="incomplete"):
        viewer.gene_sets()


def test_live_results_keep_the_newest_revision_and_a_resync_drops_the_rest() -> None:
    viewer = serverless_viewer()
    send_snapshot(viewer, [])
    viewer._handle_frontend_message({**_highlight("highlight_1", [0]), "revision": 3})
    viewer._handle_frontend_message({**_highlight("highlight_1", [1]), "revision": 2})
    assert [result.cells.tolist() for result in viewer.results] == [[0]]
    viewer._handle_frontend_message({**_highlight("highlight_2", [2]), "revision": 4})
    viewer._handle_frontend_message({"type": "result_removed", "epoch": EPOCH, "revision": 5, "kind": "highlight", "id": "highlight_1"})
    assert [result.id for result in viewer.results] == ["highlight_2"]
    viewer._handle_frontend_message(
        {"type": "results", "epoch": EPOCH, "dataset": "demo", "revision": 6, "nObs": N_OBS, "items": []}
    )
    assert viewer.results == []


def test_a_new_page_replaces_the_old_ones_results_whatever_their_revisions() -> None:
    # The review's case: page 1 sent revisions 15 and 16; the page reloads (or
    # the viewer is shown again in another output) and counts from 1 again.
    viewer = serverless_viewer()
    send_snapshot(viewer, [_highlight("highlight_1", [1, 2, 3]), _result("visibility", "visible", {}, cells=[0, 1])])
    viewer._handle_frontend_message({**_highlight("highlight_1", [1, 2, 3]), "revision": 15})
    viewer._handle_frontend_message({**_result("visibility", "visible", {}, cells=[0, 1]), "revision": 16})
    second = "fedcba9876543210"
    send_snapshot(viewer, [_highlight("highlight_1", [4, 5]), _result("visibility", "visible", {}, cells=[0, 1, 2, 3, 4])],
                  epoch=second)
    assert {result.kind: result.cells.tolist() for result in viewer.results} == {
        "highlight": [4, 5], "visibility": [0, 1, 2, 3, 4]}
    # A late frame of the old page is not mixed in: it starts its own epoch,
    # incomplete until its snapshot ends, and is refused until then.
    viewer._handle_frontend_message({**_highlight("highlight_9", [0]), "revision": 40})
    with pytest.raises(RuntimeError, match="has not sent what it holds yet"):
        _ = viewer.results


def test_results_of_another_dataset_are_refused_until_the_hosts_is_open_again() -> None:
    viewer = serverless_viewer()
    viewer._served_dataset_id = "demo"
    send_snapshot(viewer, [_highlight("highlight_1", [0])])
    assert len(viewer.results) == 1
    viewer._handle_frontend_message(
        {"type": "results", "epoch": "1111111111111111", "dataset": None, "revision": 0, "nObs": 2700, "items": []}
    )
    with pytest.raises(RuntimeError, match="did not open: another one was opened in it.*'demo'"):
        viewer.pull(_adata())
    with pytest.raises(RuntimeError, match="did not open"):
        viewer.gene_sets()
    send_snapshot(viewer, [_highlight("highlight_1", [0])], epoch="2222222222222222", dataset="other")
    with pytest.raises(RuntimeError, match="describe the dataset 'other', and this viewer serves 'demo'"):
        viewer.subset(_adata(), "highlight_1")
    send_snapshot(viewer, [_highlight("highlight_2", [1])], epoch="3333333333333333")
    assert [result.id for result in viewer.results] == ["highlight_2"]


def test_selection_subset_and_gene_sets(connected) -> None:
    viewer, _fake = connected()
    viewer._handle_frontend_message({"type": "selection", "cells": bytearray(np.array([1, 4], "<u4").tobytes()),
                                     "source": "lasso"})
    selection = viewer.selection
    assert selection is not None and len(selection) == 2
    assert list(selection.obs_names) == ["cell-1", "cell-4"]
    adata = _adata()
    assert list(viewer.subset(adata).obs_names) == ["cell-1", "cell-4"]
    assert list(viewer.subset(adata, "Picked").obs_names) == ["cell-3"]
    assert list(viewer.subset(adata, "highlight_1").obs_names) == ["cell-0", "cell-2"]
    assert list(viewer.subset(adata, "visible").obs_names) == ["cell-0", "cell-1", "cell-2"]
    with pytest.raises(ValueError, match="names 0 highlight groups.*highlight_1 \\(Lasso selection\\)"):
        viewer.subset(adata, "nothing")
    # By identifier (the var index), or by the names shown: here those of a
    # var column (feature_name) the viewer's data mapping names the genes by.
    assert viewer.gene_sets() == {"T": ["ENSG00000198851"]}
    assert viewer.gene_sets(symbols=True) == {"T": ["CD3E"]}
    # Named by the var index, the viewer sends no symbols: the names shown
    # are the identifiers.
    viewer._handle_frontend_message(_result("geneSet", "markers:B", {
        "name": "B", "description": "Marker genes", "genes": ["ENSG00000156738"], "symbols": None, "origin": "markers",
    }, cells=[], revision=40))
    assert viewer.gene_sets()["B"] == ["ENSG00000156738"]
    assert viewer.gene_sets(symbols=True)["B"] == ["ENSG00000156738"]


def _pushed(viewer: Any, result_id: str) -> Any:
    return next(result for result in viewer.results if result.id == result_id)


def test_push_aligns_a_column_by_obs_names_and_sends_it_at_once(connected) -> None:
    viewer, fake = connected()
    adata = _adata()
    request = viewer.push(adata.obs["leiden"])
    assert request.result(timeout=0) == {"name": "leiden", "kind": "categorical", "id": "pushed:leiden"}
    assert request.step == {"id": "s1", "label": "field.push"}
    result = _pushed(viewer, "pushed:leiden")
    assert result.kind == "categorical" and result.meta["categories"] == ["0", "1", "2"]
    assert result.values.tolist() == [0, 1, 0, 2, 1, 0]
    # Some cells, in another order: the cells named carry their values.
    viewer.push(pd.Series([2.5, -1.0], index=["cell-4", "cell-1"], name="score"))
    result = _pushed(viewer, "pushed:score")
    assert result.kind == "continuous"
    assert result.cells.tolist() == [1, 4] and result.values.tolist() == [-1.0, 2.5]
    with pytest.raises(ValueError, match="not cells of the viewer's dataset"):
        viewer.push(pd.Series([1.0], index=["nope"], name="x"))
    with pytest.raises(ValueError, match="Name the field"):
        viewer.push(np.zeros(N_OBS))
    # A gene set is the gene-set.save action, from any sequence of names.
    viewer.gene_set_save(name="T cells", genes=pd.Index(["CD3E", "CD3D"]), description="markers")
    assert viewer.gene_sets()["T cells"] == ["CD3E", "CD3D"]
    frames = [frame for message, frame in fake.sent if message.get("action") == "field.push"]
    assert frames and all(isinstance(frame, bytearray) for frame in frames)


def test_a_refused_push_is_reported_where_the_notebook_looks(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    viewer = serverless_viewer()
    viewer.state.ready = {"n_cells": N_OBS, "n_obs": N_OBS, "dimensions": 2}
    viewer._obs_names_cache = pd.Index(OBS_NAMES)

    def refuse(message: dict[str, Any]) -> bool:
        viewer._handle_frontend_message(
            {"type": "command_error", "command": "action", "requestId": message["requestId"],
             "reason": 'A field named "leiden" exists already'}
        )
        return True

    monkeypatch.setattr(viewer, "send_message", refuse)
    request = viewer.push(_adata().obs["leiden"])
    assert "viewer.field_push(...) did not take effect in the viewer" in capsys.readouterr().err
    with pytest.raises(jupyter.ActionError, match="exists already") as refused:
        request.result(timeout=0)
    assert refused.value.action == "field.push" and refused.value.reason == 'A field named "leiden" exists already'




def test_run_all_a_push_before_the_viewer_opened_goes_when_it_says_its_cells(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A format only the browser reads: the cell count comes with `ready`.
    viewer = serverless_viewer()
    viewer._obs_names_cache = pd.Index(OBS_NAMES)
    sent: list[dict[str, Any]] = []
    monkeypatch.setattr(viewer, "send_message", sent.append)
    errors: list[dict[str, Any]] = []
    viewer.on_command_error(errors.append)
    waiting = viewer.push(_adata().obs["leiden"])
    short = viewer.push(np.arange(2), key="short")
    assert sent == [] and not waiting.done and not short.done
    viewer._handle_frontend_message({"type": "ready", "n_cells": N_OBS, "n_obs": N_OBS, "dimensions": 2})
    # The column goes with the request id handed out before; the one that does
    # not fit fails its own request.
    assert [(message["action"], message["params"]["key"], message["requestId"]) for message in sent] == [
        ("field.push", "leiden", waiting.request_id)
    ]
    assert [(error["command"], error["requestId"]) for error in errors] == [("action", short.request_id)]
    assert "2 values" in errors[0]["reason"]
    with pytest.raises(jupyter.ActionError, match="2 values"):
        short.result(timeout=0)
    # A dataset this process reads: its cell count is known, nothing waits.
    served = serverless_viewer()
    served._served_cell_count = N_OBS
    served._obs_names_cache = pd.Index(OBS_NAMES)
    out: list[dict[str, Any]] = []
    monkeypatch.setattr(served, "send_message", out.append)
    served.push(_adata().obs["leiden"])
    assert len(out) == 1


def test_an_embedding_is_pushed_as_rows_of_two_or_three_coordinates_aligned_to_the_cells() -> None:
    from cellucid.anndata_session._results import embedding_push_params

    obs_names = pd.Index(OBS_NAMES)
    rows = np.arange(N_OBS * 2, dtype=np.float64).reshape(N_OBS, 2)
    params = embedding_push_params(rows, "X_tsne", n_obs=N_OBS, obs_names=obs_names)
    assert params["key"] == "X_tsne" and params["n_obs"] == N_OBS and params["cells"] is None
    assert params["dimensions"] == 2 and params["values"].dtype == np.float32
    assert params["values"].tolist() == rows.reshape(-1).tolist()
    # Some cells, in another order: the cells named carry their rows, ascending.
    some = pd.DataFrame([[1.0, 2.0, 3.0], [4.0, np.nan, 6.0]], index=["cell-4", "cell-1"])
    params = embedding_push_params(some, "X_some", n_obs=N_OBS, obs_names=obs_names)
    assert params["cells"].dtype == np.uint32 and params["cells"].tolist() == [1, 4]
    assert params["dimensions"] == 3
    np.testing.assert_array_equal(params["values"], np.array([4, np.nan, 6, 1, 2, 3], dtype=np.float32))
    with pytest.raises(ValueError, match="2 or 3 coordinates"):
        embedding_push_params(np.zeros((N_OBS, 4)), "X", n_obs=N_OBS, obs_names=obs_names)
    with pytest.raises(ValueError, match="rows and the viewer's dataset"):
        embedding_push_params(np.zeros((N_OBS - 1, 2)), "X", n_obs=N_OBS, obs_names=obs_names)
    with pytest.raises(ValueError, match="not cells of the viewer's dataset"):
        embedding_push_params(pd.DataFrame([[0.0, 0.0]], index=["nope"]), "X", n_obs=N_OBS, obs_names=obs_names)
    with pytest.raises(ValueError, match="finite coordinates"):
        embedding_push_params(np.full((N_OBS, 2), np.inf), "X", n_obs=N_OBS, obs_names=obs_names)
    with pytest.raises(TypeError, match="2-D array"):
        embedding_push_params(np.zeros(N_OBS), "X", n_obs=N_OBS, obs_names=obs_names)


def test_a_graph_is_pushed_in_compressed_rows_over_every_cell() -> None:
    from scipy import sparse

    from cellucid.anndata_session._results import graph_push_params

    ring = sparse.lil_matrix((N_OBS, N_OBS), dtype=np.float64)
    for row in range(N_OBS):
        ring[row, (row + 1) % N_OBS] = 0.5
        ring[row, (row - 1) % N_OBS] = 0.5
    params = graph_push_params(ring.tocsc(), "connectivities", n_obs=N_OBS)
    assert params["key"] == "connectivities" and params["n_obs"] == N_OBS and params["cells"] is None
    assert [params[name].dtype for name in ("indptr", "indices", "data")] == [np.uint32, np.uint32, np.float32]
    assert params["indptr"].tolist() == [2 * row for row in range(N_OBS + 1)]
    assert params["indices"][:2].tolist() == [1, N_OBS - 1], "each row's neighbors in the order of their columns"
    assert set(params["data"].tolist()) == {0.5}
    # A dense square array is read as its entries; a stored zero is no entry.
    dense = graph_push_params(ring.toarray(), "dense", n_obs=N_OBS)
    assert dense["indices"].tolist() == params["indices"].tolist()
    with pytest.raises(ValueError, match="a row and a column a cell"):
        graph_push_params(sparse.eye(N_OBS - 1), "bad", n_obs=N_OBS)
    with pytest.raises(TypeError, match="SciPy sparse matrix"):
        graph_push_params("connectivities", "bad", n_obs=N_OBS)


def test_an_embedding_and_a_graph_are_sent_as_their_actions_at_once_or_once_the_viewer_says_its_cells(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from scipy import sparse

    served = serverless_viewer()
    served._served_cell_count = N_OBS
    served._obs_names_cache = pd.Index(OBS_NAMES)
    out: list[dict[str, Any]] = []
    monkeypatch.setattr(served, "send_message", out.append)
    embedding = served.push_embedding(np.zeros((N_OBS, 2)), "X_tsne")
    graph = served.push_graph(sparse.eye(N_OBS, format="csr"), " diagonal ")
    assert [(message["action"], message["params"]["key"], message["requestId"]) for message in out] == [
        ("embedding.push", "X_tsne", embedding.request_id), ("graph.push", "diagonal", graph.request_id),
    ]
    assert sorted(out[1]["params"]) == ["cells", "data", "indices", "indptr", "key", "n_obs"]
    # The viewer's answer is handed back as it came, what its landing did included: its notes, and, asked to show
    # it (the action's own method takes show), whether it was shown. Each key is one the catalog's result declares.
    shown = served.embedding_push(
        key="X_shown", n_obs=N_OBS, cells=None, dimensions=2, values=np.zeros(N_OBS * 2, np.float32), show=True,
    )
    assert out.pop()["params"]["show"] is True
    def landed(key: str, **what: Any) -> dict[str, Any]:
        return {"result": "0" * 64, "name": key, "arrays": [{"slot": "obsm", "key": key}], "cells": N_OBS, **what}

    answers = {
        embedding.request_id: landed("X_tsne", notes=[]),
        shown.request_id: landed("X_shown", notes=["No dataset is shown now, so it is not shown."], shown=False),
    }
    declared = set(jupyter.action_catalog()["embedding.push"]["result"]["properties"])
    for request_id, answer in answers.items():
        assert set(answer) <= declared
        served._handle_frontend_message({
            "type": "action_result", "requestId": request_id,
            "step": {"id": "s1", "label": f"Added the embedding {answer['name']}"}, "unrecorded": None,
            "body": bytearray(json.dumps(answer).encode("utf-8")),
        })
    assert [embedding.result(timeout=0), shown.result(timeout=0)] == list(answers.values())
    with pytest.raises(ValueError, match="Name the embedding"):
        served.push_embedding(np.zeros((N_OBS, 2)), " ")
    with pytest.raises(ValueError, match="2 or 3 coordinates"):
        served.push_embedding(np.zeros((N_OBS, 5)), "X_wide")
    assert len(out) == 2, "what is refused here is never sent"
    # A format only the browser reads: both wait for the viewer's cell count.
    waiting = serverless_viewer()
    waiting._obs_names_cache = pd.Index(OBS_NAMES)
    sent: list[dict[str, Any]] = []
    monkeypatch.setattr(waiting, "send_message", sent.append)
    later = waiting.push_embedding(np.ones((N_OBS, 3)), "X_later")
    assert sent == [] and not later.done
    waiting._handle_frontend_message({"type": "ready", "n_cells": N_OBS, "n_obs": N_OBS, "dimensions": 2})
    assert [(message["action"], message["params"]["dimensions"]) for message in sent] == [("embedding.push", 3)]


@pytest.mark.parametrize(
    ("values", "kind", "expected"),
    [
        (pd.Series([True, False, True, True, False, False]), "categorical", [1, 0, 1, 1, 0, 0]),
        (pd.Series(["a", None, "b", "a", "b", "a"], dtype="string"), "categorical", [0, 255, 1, 0, 1, 0]),
        (np.arange(N_OBS, dtype=np.int64), "continuous", [0, 1, 2, 3, 4, 5]),
        (pd.Series([0.5, np.nan, 1, 1, 1, 1]), "continuous", [0.5, np.nan, 1, 1, 1, 1]),
    ],
)
def test_push_dtype_rules(values: Any, kind: str, expected: list[float]) -> None:
    params = field_push_params(values, "k", n_obs=N_OBS, obs_names=None)
    assert params["kind"] == kind and params["n_obs"] == N_OBS
    np.testing.assert_array_equal(params["values"], np.asarray(expected, dtype=params["values"].dtype))
    frame = wire._require_frontend_message(
        {"type": "action", "requestId": "r", "action": "field.push", "params": params, "turn": None, "turnLabel": None}
    )
    assert isinstance(frame, bytearray)


def test_push_refuses_what_it_cannot_carry() -> None:
    with pytest.raises(ValueError, match="infinity"):
        field_push_params(np.array([1.0, np.inf, 0, 0, 0, 0]), "k", n_obs=N_OBS, obs_names=None)
    with pytest.raises(ValueError, match="5 values"):
        field_push_params(np.zeros(5), "k", n_obs=N_OBS, obs_names=None)


def test_highlight_cells_takes_obs_names(connected) -> None:
    viewer, fake = connected()
    viewer.highlight_cells(cells=pd.Index(["cell-5", "cell-1"]), label="Two")
    message, frame = fake.sent[-1]
    assert message["params"]["label"] == "Two" and message["params"]["cells"].tolist() == [5, 1]
    with pytest.raises(ValueError, match="not in the viewer's dataset"):
        viewer.highlight_cells(cells=["cell-9"])


def test_gmt_round_trip(tmp_path: Path) -> None:
    path = cellucid.write_gmt(
        {"T cells": ["CD3E", "CD3D", "CD3E"], "B\tcells": ["MS4A1"], "B\r\ncells": ["CD79A"], "a  b": ["X"]},
        tmp_path / "sets.gmt", descriptions={"T cells": "markers"},
    )
    # Each run of tabs and line breaks one space, never other whitespace; a
    # name that then repeats one is written as read_gmt names it.
    assert path.read_text(encoding="utf-8") == "T cells\tmarkers\tCD3E\tCD3D\nB cells\t\tMS4A1\nB cells (2)\t\tCD79A\na  b\t\tX\n"
    assert cellucid.read_gmt(path) == {
        "T cells": ["CD3E", "CD3D"], "B cells": ["MS4A1"], "B cells (2)": ["CD79A"], "a  b": ["X"]}


#: The files the web app, this package and cellucid-r each read in their round-trip tests.
SHARED_FIXTURES = Path(__file__).parent / "fixtures"


@pytest.mark.parametrize(("ours", "theirs"), [("gene_sets.gmt", "gene-sets.gmt"), ("obs_columns.csv", "obs-columns.csv")])
def test_the_shared_round_trip_fixtures_are_the_web_apps_byte_for_byte(ours: str, theirs: str) -> None:
    assert_shared_file(f"tests/fixtures/{ours}", f"tests/fixtures/{theirs}")


def test_the_shared_gmt_fixture_reads_as_the_web_app_and_r_read_it() -> None:
    path = SHARED_FIXTURES / "gene_sets.gmt"
    assert cellucid.read_gmt(path) == {
        "T cells": ["CD3E", "CD3D"], "Set 2": ["X"], "T cells (2)": ["CD2"], "B": ["MS4A1"]}


def test_the_shared_obs_column_csv_fixture_keeps_every_declared_kind() -> None:
    path = SHARED_FIXTURES / "obs_columns.csv"
    adata = ad.AnnData(obs=pd.DataFrame(index=["c0", "c,1", "c2", "c3", "c4", "c5"]))
    summary = cellucid.pull(adata, path)
    obs = adata.obs
    assert str(obs["cellucid_highlight__QC__Doublets"].dtype) == "boolean"
    assert obs["cellucid_highlight__QC__Doublets"].tolist() == [True, False, True, pd.NA, False, pd.NA]
    # Labels that read as numbers, or as True/False, stay labels; the
    # categories are the categories row's, in its order (not the rows'),
    # one no cell holds among them.
    assert list(obs["leiden"].cat.categories) == ["10", "1", "0", 'unused, "quoted"']
    leiden = obs["leiden"].astype(object)
    assert leiden.where(leiden.notna(), None).tolist() == ["0", "1", "10", "1", None, None]
    assert list(obs["flag"].cat.categories) == ["False", "True"]
    flag = obs["flag"].astype(object)
    assert flag.where(flag.notna(), None).tolist() == ["True", "False", "True", None, "False", None]
    np.testing.assert_array_equal(obs["score"].to_numpy(), [0.5, np.nan, -1.25, 3.0, 1000.0, np.nan])
    assert {info["kind"] for info in summary.columns.values()} == {"highlight", "categorical", "continuous"}


def test_a_fields_csv_keeps_the_fields_category_order_and_its_empty_categories(tmp_path: Path) -> None:
    # Categories come back in the field's order, never the rows' order of
    # first appearance, and a category no cell holds is kept.
    path = tmp_path / "stage.csv"
    path.write_text(
        'obs_name,stage\nkind,categorical\ncategories,"[""Pre-endocrine"",""Progenitor"",""Endocrine"",""Unassigned""]"\n'
        "cell-0,Endocrine\ncell-1,Progenitor\ncell-2,Pre-endocrine\ncell-3,\n", encoding="utf-8")
    adata = _adata()
    cellucid.pull(adata, path)
    stage = adata.obs["stage"]
    assert list(stage.cat.categories) == ["Pre-endocrine", "Progenitor", "Endocrine", "Unassigned"]
    assert stage.astype(object).where(stage.notna(), None).tolist() == [
        "Endocrine", "Progenitor", "Pre-endocrine", None, None, None]
    # The categories row is the file's word on each column; anything else is refused.
    for categories_row, cells, refusal in [
        ('categories,"[""a""]"', "cell-0,b", "categorical column 'x' holds 'b'"),
        ("categories,", "cell-0,a", "categorical column 'x' lists no categories"),
        ('categories,"[""a"",1]"', "cell-0,a", "not a JSON array of strings"),
        ('categories,"[""a"""', "cell-0,a", "not a JSON array of strings"),
        ('categories,"{""a"":1}"', "cell-0,a", "not a JSON array of strings"),
        ('categories,"[""a"",""a""]"', "cell-0,a", "lists the category 'a' twice"),
        # A label is the categories row's exactly: " a" is not "a".
        ('categories,"[""a""]"', "cell-0, a", "holds ' a'"),
    ]:
        path.write_text(f"obs_name,x\nkind,categorical\n{categories_row}\n{cells}\n", encoding="utf-8")
        with pytest.raises(ValueError, match=re.escape(refusal)):
            cellucid.pull(_adata(), path)
    path.write_text('obs_name,x\nkind,continuous\ncategories,"[""a""]"\ncell-0,1\n', encoding="utf-8")
    with pytest.raises(ValueError, match="continuous column 'x' lists categories"):
        cellucid.pull(_adata(), path)
    # The two-row layout (no categories row) is not an obs-column CSV.
    path.write_text("obs_name,x\nkind,categorical\ncell-0,a\n", encoding="utf-8")
    with pytest.raises(ValueError, match="categories row"):
        cellucid.pull(_adata(), path)


def test_the_web_apps_exports_pull_in_one_call(tmp_path: Path) -> None:
    (tmp_path / "highlight.csv").write_text(
        "obs_name,cellucid_highlight__QC__Doublets\nkind,highlight\ncategories,\n" + "".join(
            f"cell-{index},{'true' if index in {0, 2} else 'false'}\n" for index in range(N_OBS)), encoding="utf-8")
    (tmp_path / "annotation.csv").write_text('obs_name,annotation\nkind,categorical\ncategories,"[""B"",""T""]"\ncell-0,T\ncell-1,B\ncell-5,T\n', encoding="utf-8")
    (tmp_path / "score.csv").write_text("obs_name,T score\nkind,continuous\ncategories,\ncell-3,1.5\ncell-1,\n", encoding="utf-8")
    cellucid.write_gmt({"T": ["CD3E"]}, tmp_path / "markers.gmt")
    adata = _adata()
    summary = cellucid.pull(adata, tmp_path)
    obs = adata.obs
    assert obs["cellucid_highlight__QC__Doublets"].tolist() == [True, False, True, False, False, False]
    annotation = obs["annotation"].astype(object)
    assert annotation.where(annotation.notna(), None).tolist() == ["T", "B", None, None, None, "T"]
    assert list(obs["annotation"].cat.categories) == ["B", "T"]
    np.testing.assert_array_equal(obs["T score"].to_numpy(), [np.nan, np.nan, np.nan, 1.5, np.nan, np.nan])
    assert summary.gene_sets == {"T": ["CD3E"]}
    # Again: the columns and gene sets it wrote are replaced, not conflicts.
    again = cellucid.pull(adata, tmp_path, on_conflict="suffix")
    assert set(again.columns) == set(summary.columns)
    assert list(adata.uns["cellucid"]["gene_sets"]) == ["T"]
    (tmp_path / "bad.csv").write_text("obs_name,x\nkind,continuous\ncategories,\ncell-99,1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="not in this object"):
        cellucid.pull(adata, tmp_path / "bad.csv")
    (tmp_path / "bad.csv").write_text("obs_name,x\ncell-1,1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="kind row"):
        cellucid.pull(adata, tmp_path / "bad.csv")
    (tmp_path / "bad.csv").write_text("obs_name,x\nkind,continuous\ncategories,\ncell-1,one\n", encoding="utf-8")
    with pytest.raises(ValueError, match="continuous column 'x' holds 'one'"):
        cellucid.pull(adata, tmp_path / "bad.csv")
    (tmp_path / "bad.csv").write_text("obs_name,x\nkind,label\ncategories,\ncell-1,one\n", encoding="utf-8")
    with pytest.raises(ValueError, match="of kind 'label'"):
        cellucid.pull(adata, tmp_path / "bad.csv")


def test_gene_sets_of_one_name_are_named_by_one_rule() -> None:
    from cellucid.anndata_session._results import ViewerResult, _gene_sets_of

    def gene_set(result_id: str, origin: str) -> ViewerResult:
        return ViewerResult(kind="geneSet", id=result_id, revision=1, n_obs=1,
                            meta={"name": "T", "description": "", "genes": [result_id], "origin": origin},
                            cells=np.empty(0, dtype=np.uint32), values=None)

    named = _gene_sets_of([gene_set("a", "markers"), gene_set("b", "markers"), gene_set("c", "notebook")])
    assert [name for _, name, _ in named] == ["T", "T (2)", "T (3)"]


def test_a_bool_column_is_pushed_with_the_labels_r_pushes() -> None:
    params = field_push_params(pd.Series([True, False, None], dtype="boolean"), "flag", n_obs=3, obs_names=None)
    assert params["categories"] == ["false", "true"]
    assert params["values"].tolist() == [1, 0, 255]
    params = field_push_params(np.array([True, True]), "flag", n_obs=2, obs_names=None)
    assert params["categories"] == ["true"]


def test_identifiers_past_2_53_are_pushed_as_their_exact_text() -> None:
    # As the viewer reads such a column: text, never the nearest float32.
    ids = np.array([2**60 + 1, 2**60 + 3, 2**60 + 1], dtype=np.int64)
    params = field_push_params(ids, "donor_id", n_obs=3, obs_names=None)
    assert params["kind"] == "categorical"
    assert params["categories"] == [str(2**60 + 1), str(2**60 + 3)]
    assert params["values"].tolist() == [0, 1, 0]
    nullable = pd.Series(pd.array([2**62, None, 5], dtype="Int64"))
    params = field_push_params(nullable, "donor_id", n_obs=3, obs_names=None)
    assert params["categories"] == [str(2**62), "5"]
    assert params["values"].tolist() == [0, 255, 1]
    params = field_push_params(np.array([2**53 - 1, 0, 1], dtype=np.int64), "count", n_obs=3, obs_names=None)
    assert params["kind"] == "continuous"


@pytest.mark.parametrize("dtype", ["int64[pyarrow]", "uint64[pyarrow]"])
def test_arrow_identifiers_with_missing_values_keep_their_exact_text(dtype: str) -> None:
    pytest.importorskip("pyarrow")
    ids = pd.Series([2**60 + 1, None, 2**60 + 3], dtype=dtype)
    params = field_push_params(ids, "donor_id", n_obs=3, obs_names=None)
    assert params["kind"] == "categorical"
    assert params["categories"] == [str(2**60 + 1), str(2**60 + 3)]
    assert params["values"].tolist() == [0, 255, 1]


def test_a_modality_column_of_identifiers_is_placed_on_the_cells_as_text() -> None:
    from cellucid.anndata_session._mudata import _placed_column

    rows = np.array([1, -1, 0])
    placed = _placed_column(pd.Series(np.array([2**60 + 7, 2**60 + 9], dtype=np.int64)), rows)
    assert list(placed) == [str(2**60 + 9), None, str(2**60 + 7)]
    numbers = _placed_column(pd.Series(np.array([3, 4], dtype=np.int64)), rows)
    assert numbers.dtype == np.float64


def test_pull_reads_obs_names_of_a_file_alone(tmp_path: Path) -> None:
    path = tmp_path / "data.h5ad"
    _adata().write_h5ad(path)
    assert list(read_obs_names(path)) == OBS_NAMES
    assert list(read_obs_names(_adata())) == OBS_NAMES


def test_mudata_takes_the_pull_on_its_global_obs(connected) -> None:
    md = pytest.importorskip("mudata")
    viewer, _fake = connected()
    mdata = md.MuData({"rna": _adata(), "atac": _adata()}, axis=-1)
    if int(mdata.n_obs) != N_OBS:
        pytest.skip("the two modalities share their cells")
    viewer.pull(mdata)
    assert "cellucid_highlight__Page_1__Lasso_selection" in mdata.obs


@pytest.mark.parametrize("colors", [
    ["#123456"],  # one short
    ["#123456", "#0077C8"],  # not lowercase
    ["#123", "#0077c8"],  # not #rrggbb
    "#123456",  # not a list
    None,
])
def test_a_categorical_results_colors_are_one_lowercase_hex_color_a_category(colors: Any) -> None:
    meta = {"key": "annotation", "categories": ["B", "T"], "colors": colors, "origin": "user"}
    with pytest.raises((ValueError, TypeError), match=r"colors must be one #rrggbb color"):
        wire._require_result_meta("categorical", meta)
    assert wire._require_result_meta("categorical", {**meta, "colors": ["#123456", "#0077c8"]})["colors"] == [
        "#123456", "#0077c8"]


def test_the_protocol_document_lists_every_result_kind() -> None:
    fixture = json.loads((Path(__file__).parent / "fixtures" / "viewer_protocol.json").read_text(encoding="utf-8"))
    assert set(fixture["results"]["kinds"]) == set(wire._RESULT_META_FIELDS)


def _prepared(tmp_path: Path, file_format: str) -> tuple[Path, ad.AnnData]:
    """A Cellucid-ready file of 40 cells (priority order) and the object it was written from."""
    n_obs = 40
    rng = np.random.default_rng(3)
    adata = ad.AnnData(
        X=rng.poisson(1.0, size=(n_obs, 3)).astype(np.float32),
        obs=pd.DataFrame({"group": pd.Categorical(rng.choice(["a", "b"], n_obs))},
                         index=[f"cell-{index}" for index in range(n_obs)]),
        var=pd.DataFrame(index=["g0", "g1", "g2"]),
    )
    adata.obsm["X_umap"] = rng.normal(size=(n_obs, 2)).astype(np.float32)
    path = tmp_path / f"prepared.{file_format}"
    cellucid.prepare(path, format=file_format, data=adata, dataset_id="prepared", dataset_name="Prepared")
    return path, adata


@pytest.mark.parametrize("file_format", ["h5ad", "zarr", "zarr.zip"])
def test_a_priority_ordered_files_obs_names_are_read_in_original_order(tmp_path: Path, file_format: str) -> None:
    # The viewer names a cell by its original position, whatever order the
    # file stores the cells in: names read from the file follow that order.
    path, adata = _prepared(tmp_path, file_format)
    if file_format != "zarr.zip":
        stored = ad.read_h5ad(path) if file_format == "h5ad" else ad.read_zarr(path)
        assert list(stored.obs_names) != list(adata.obs_names), "prepare() stores cells in priority order"
    assert list(read_obs_names(path)) == list(adata.obs_names)


def test_a_viewer_of_a_priority_ordered_file_names_cells_by_original_position(
    connected, tmp_path: Path
) -> None:
    path, adata = _prepared(tmp_path, "zarr")
    viewer, fake = connected([])
    viewer.data = str(path)
    del viewer._obs_names_cache  # read from the file, as a real viewer of it does
    viewer.state.ready = {"n_cells": 40, "n_obs": 40, "dimensions": 2}
    viewer._handle_frontend_message({"type": "selection", "cells": bytearray(np.array([3, 17], "<u4").tobytes()),
                                     "source": "lasso"})
    selection = viewer.selection
    assert selection is not None and list(selection.obs_names) == ["cell-3", "cell-17"]
    assert viewer._action_cells(pd.Index(["cell-17", "cell-3"]), "cells").tolist() == [17, 3]
    # A column pushed by obs names lands on the cells of those names.
    params = field_push_params(pd.Series([1.0, 2.0], index=["cell-17", "cell-3"]), "score", n_obs=40,
                               obs_names=viewer.obs_names)
    assert params["cells"].tolist() == [3, 17] and params["values"].tolist() == [2.0, 1.0]
    # The object restored to its original order is what pull and subset take;
    # the file read as stored is refused, never written in the wrong rows.
    stored = ad.read_zarr(path)
    with pytest.raises(ValueError, match="restore_original_order"):
        viewer.subset(stored)
    with pytest.raises(ValueError, match="restore_original_order"):
        viewer.pull(stored)
    with pytest.raises(ValueError, match="restore_original_order"):
        cellucid.pull(stored, viewer)
    restored = cellucid.restore_original_order(stored)
    assert list(viewer.subset(restored).obs_names) == ["cell-3", "cell-17"]


def test_the_object_a_viewer_shows_is_pulled_into_in_its_own_order(connected) -> None:
    # An object is served in its own row order, an earlier file's position
    # column or not: pulling into that very object is in order.
    viewer, _fake = connected()
    adata = _adata()
    adata.obs["cellucid_original_position"] = np.arange(N_OBS, dtype=np.uint32)[::-1]
    viewer.data = adata
    viewer.pull(adata)
    assert adata.obs["cellucid_highlight__Page_1__Lasso_selection"].tolist()[:3] == [True, False, True]
    # The same cells in another order (sorted since, say) are refused, never
    # written in the wrong rows; another dataset's cells too.
    with pytest.raises(ValueError, match="another order.*adata\\[viewer.obs_names\\]"):
        viewer.pull(_adata()[::-1].copy())
    with pytest.raises(ValueError, match="another order"):
        viewer.subset(_adata()[::-1].copy(), "highlight_1")
    renamed = _adata()
    renamed.obs_names = [f"other-{index}" for index in range(N_OBS)]
    with pytest.raises(ValueError, match="6 of this object's cells are not cells of the viewer's dataset"):
        viewer.pull(renamed)
