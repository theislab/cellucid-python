"""cellucid-python and cellucid-r are peers: one public surface, two languages.

Every public name of this package has its twin among cellucid-r's exports, or
the stated reason it has none; every hand-written export of cellucid-r is the
twin of a name here, or stated as R's own. The actions' functions are made
from the one action catalog on both sides and must agree name for name.
``prepare()`` and ``cellucid_prepare()`` take the same arguments, and a file
served from either states the same launch defaults. A capability added to one
package fails this test until the other has it or the reason is written here.
"""

from __future__ import annotations

import inspect
import json
import re
from pathlib import Path

import pytest
from _r_package import evaluated_by_r

import cellucid
from cellucid.anndata_server import AnnDataServer, serve_anndata
from cellucid.anndata_session import ApplyPlan
from cellucid.history import History
from cellucid.jupyter import (
    ActionRequest,
    AnnDataViewer,
    LiveHistory,
    LoadSessionRequest,
    SessionRequest,
    ViewerActions,
    show_anndata,
)
from cellucid.prepare_data import prepare
from cellucid.session import CellucidSession

#: Each public name of this package and its cellucid-r twin; a value starting
#: with "-" is the stated reason R has no function of its own for it.
TWINS: dict[str, str] = {
    # cellucid
    "prepare": "cellucid_prepare",
    "restore_original_order": "cellucid_restore_original_order",
    "show_anndata": "cellucid_view",
    "Widget": "- the viewer cellucid_view() returns in a Jupyter notebook (pane = \"notebook\")",
    "AnnDataViewer": "- the viewer object cellucid_view() returns",
    "viewers": "cellucid_viewers",
    "stop_all": "cellucid_stop_all",
    "replay": "- cellucid_replay_session() in a viewer: R holds no unseen browser, which is driven over two more pipes than R gives a process",
    "Replay": "- what cellucid_load_session_result() returns for a replay",
    "library_file": "cellucid_library_file",
    "serve_anndata": "cellucid_serve",
    "AnnDataServer": "- the viewer object cellucid_serve() returns",
    "read_session": "cellucid_read_session",
    "CellucidSession": "- the cellucid_session object cellucid_read_session() returns",
    "SessionFileError": "- the condition class cellucid_session_error (its `code`)",
    "ArgumentError": "- the condition class cellucid_argument_error (its `code`)",
    "RoundTripError": "- the condition class cellucid_round_trip_error (its `code`)",
    "ViewerError": "- the condition class cellucid_viewer_error (its `code`)",
    "DataMappingError": "- the condition class cellucid_data_mapping_error (its `code`)",
    "ServerBindError": "- the condition class cellucid_viewer_error (\"viewer-port-taken\")",
    "WebCacheError": "- the condition class cellucid_web_cache_error (its `code`)",
    "WriteError": "- the condition class cellucid_write_error (its `code`)",
    "SubsampleError": "- the condition class cellucid_subsample_error (its `code`)",
    "apply_cellucid_session_to_anndata": "cellucid_apply_session",
    "ApplyPlan": "- the cellucid_apply_plan object cellucid_apply_session() returns",
    "ApplyReport": "- the object's attribute \"cellucid_apply_report\"",
    "history_applied": "cellucid_history_applied",
    "computed_applied": "cellucid_computed_applied",
    "analyses_applied": "cellucid_analyses_applied",
    "pull": "cellucid_pull",
    "write_gmt": "cellucid_write_gmt",
    "read_gmt": "cellucid_read_gmt",
    "PullSummary": "- cellucid_pull(return_summary = TRUE)",
    "Selection": "- the list cellucid_selection() returns",
    "ViewerResult": "- the records cellucid_results() returns",
    "clear_web_cache": "cellucid_clear_web_cache",
    "get_web_cache_dir": "- tools::R_user_dir(\"cellucid\", \"cache\")/web, stated on ?cellucid_clear_web_cache",
    "subsample_cells": "cellucid_subsample_cells",
    "compute_transition_drift": "cellucid_transition_drift",
    "add_transition_drift_to_obsm": "- an R object has no obsm: cellucid_prepare(vector_fields = ) stores the drift",
    "__version__": "- utils::packageVersion(\"cellucid\")",
    # A viewer
    "AnnDataViewer.act": "cellucid_act",
    "AnnDataViewer.apply_session_to_anndata": "cellucid_apply_session",
    "AnnDataViewer.clear_hooks": "cellucid_off",
    "AnnDataViewer.clear_web_cache": "cellucid_clear_web_cache",
    "AnnDataViewer.data_mapping": "- viewer$data_mapping",
    "AnnDataViewer.data_mapping_origin": "- viewer$data_mapping$origin",
    "AnnDataViewer.debug_connection": "cellucid_debug_connection",
    "AnnDataViewer.display": "- cellucid_view(pane = ) shows the viewer",
    "AnnDataViewer.ensure_web_ui_cached": "- cellucid_clear_web_cache(), then the next viewer downloads it",
    "AnnDataViewer.gene_sets": "cellucid_gene_sets",
    "AnnDataViewer.history": "cellucid_last_history_change",
    "AnnDataViewer.load_session": "cellucid_load_session",
    "AnnDataViewer.replay_session": "cellucid_replay_session",
    "AnnDataViewer.obs_names": "- the object's own cell names (colnames)",
    "AnnDataViewer.on_click": "cellucid_on",
    "AnnDataViewer.on_command_error": "cellucid_on",
    "AnnDataViewer.on_data_mapping": "cellucid_on",
    "AnnDataViewer.on_history_change": "cellucid_on",
    "AnnDataViewer.on_hover": "cellucid_on",
    "AnnDataViewer.on_message": "cellucid_on",
    "AnnDataViewer.on_ready": "cellucid_on",
    "AnnDataViewer.on_selection": "cellucid_on",
    "AnnDataViewer.pull": "cellucid_pull",
    "AnnDataViewer.push": "cellucid_push",
    "AnnDataViewer.push_embedding": "cellucid_push_embedding",
    "AnnDataViewer.push_graph": "cellucid_push_graph",
    "AnnDataViewer.register_hook": "cellucid_on",
    "AnnDataViewer.request_session": "cellucid_request_session",
    "AnnDataViewer.results": "cellucid_results",
    "AnnDataViewer.selection": "cellucid_selection",
    "AnnDataViewer.send_message": "- the channel's raw commands are the package's own (every one has its function)",
    "AnnDataViewer.server_url": "- viewer$url",
    "AnnDataViewer.stop": "cellucid_stop",
    "AnnDataViewer.subset": "cellucid_subset",
    "AnnDataViewer.turn": "cellucid_turn",
    "AnnDataViewer.unregister_hook": "cellucid_off",
    "AnnDataViewer.viewer_url": "- viewer$viewer_url",
    "AnnDataViewer.wait_for_event": "cellucid_wait_event",
    "AnnDataViewer.wait_for_ready": "cellucid_wait_ready",
    # Requests
    "ActionRequest.result": "cellucid_action_result",
    "ActionRequest.done": "- printing the request says waiting, answered or failed",
    "ActionRequest.step": "- request$step",
    "ActionRequest.unrecorded": "- request$unrecorded (cellucid_action_result() warns it, class cellucid_action_not_recorded)",
    "ActionRequest.said": "- request$said (cellucid_action_result() says it in a message, class cellucid_action_names)",
    "ActionRequest.cancel": "- R waits only inside cellucid_action_result(): nothing waits to be canceled",
    "SessionRequest.result": "cellucid_session_result",
    "SessionRequest.done": "- printing the request says waiting, answered or failed",
    "SessionRequest.cancel": "- R waits only inside cellucid_session_result(): nothing waits to be canceled",
    "LoadSessionRequest.result": "cellucid_load_session_result",
    "LoadSessionRequest.done": "- printing the request says waiting, answered or failed",
    "LoadSessionRequest.cancel": "- R waits only inside cellucid_load_session_result(): nothing waits to be canceled",
    "LiveHistory.last_change": "cellucid_last_history_change",
    "LiveHistory.id": "cellucid_last_history_change",
    "LiveHistory.head": "cellucid_last_history_change",
    "LiveHistory.branch": "cellucid_last_history_change",
    "LiveHistory.on_change": "cellucid_on",
    "LiveHistory.read": "cellucid_request_session",
    # A session and its history
    "CellucidSession.apply": "cellucid_apply_session",
    "CellucidSession.conversations": "cellucid_conversations",
    "CellucidSession.history": "cellucid_history",
    "CellucidSession.script": "- R opens no page unseen; cellucid_history_script() asks the viewer that is open",
    "CellucidSession.save": "- cellucid_session_result(file = ) keeps the file; one read from a path is that file",
    "CellucidSession.cells": "- session$cells",
    "CellucidSession.chrome": "- session$chrome",
    "CellucidSession.citation": "- session$citation",
    "CellucidSession.computed": "- session$computed",
    "CellucidSession.dataset_fingerprint": "- session$dataset_fingerprint",
    "CellucidSession.field_values": "- session$field_values",
    "CellucidSession.genes": "- session$genes",
    "CellucidSession.library": "- session$library",
    "CellucidSession.manifest": "- session$manifest",
    "CellucidSession.requires": "- session$requires",
    "CellucidSession.sha256": "- session$sha256",
    "CellucidSession.source": "- session$source",
    "History.branch": "cellucid_branch",
    "History.group": "cellucid_group",
    "History.methods": "cellucid_methods",
    "History.notes_table": "cellucid_notes",
    "History.path_to": "- cellucid_steps(history, branch) is a branch's path from the root",
    "History.pseudocode": "cellucid_pseudocode",
    "History.stale": "cellucid_stale",
    "History.step": "cellucid_step",
    "History.steps": "cellucid_steps",
    "History.turn": "- one row of cellucid_turns(history)",
    "ApplyPlan.apply": "cellucid_apply_plan",
    "ApplyPlan.table": "- the cellucid_apply_plan object is the table",
    "ApplyPlan.writes_anything": "- any(plan$status == \"write\")",
}

#: cellucid-r's own exports that are no twin above, and why Python has none.
R_ONLY: dict[str, str] = {
    "cellucid_mcp": "Python's is the command line's `cellucid mcp`",
    "cellucid_histories": "CellucidSession.histories",
    "cellucid_branches": "History.branches",
    "cellucid_groups": "History.groups",
    "cellucid_journal": "History.journal",
    "cellucid_turns": "History.turns",
    "cellucid_step_state": "Step.state",
    "cellucid_step_diff": "Step.diff()",
}


def _public(cls: type, base: type | None = None) -> set[str]:
    names = {name for name in dir(cls) if not name.startswith("_")}
    if base is not None:
        names -= {name for name in dir(base) if not name.startswith("_")}
    return names


def _python_names() -> set[str]:
    names = set(cellucid.__all__)
    for cls, base in (
        (AnnDataViewer, ViewerActions),
        (ActionRequest, None),
        (SessionRequest, None),
        (LoadSessionRequest, None),
        (LiveHistory, None),
        (CellucidSession, None),
        (ApplyPlan, None),
    ):
        names |= {f"{cls.__name__}.{name}" for name in _public(cls, base)}
    # The history's methods (its fields are the records R's tables hold).
    fields = {field for field in getattr(History, "__dataclass_fields__", {})}
    names |= {f"History.{name}" for name in _public(History) - fields}
    return names


def _catalog_functions() -> set[str]:
    """The function of each action of the one action catalog, as both packages name it."""
    catalog = json.loads((Path(cellucid.__file__).parent / "action_catalog.json").read_text(encoding="utf-8"))
    return {f"cellucid_{action['tool']}" for action in catalog["actions"]}


def _r_exports() -> tuple[set[str], set[str]]:
    """What cellucid-r exports, as R has it: the exports that are not an action's function, and the actions'
    functions (each a function, made from the catalog)."""
    every = set(evaluated_by_r("getNamespaceExports('cellucid')"))
    functions = _catalog_functions()
    made = set(evaluated_by_r(
        "Filter(function(name) is.function(get(name, envir = asNamespace('cellucid'))), getNamespaceExports('cellucid'))"
    )) & functions
    return every - functions, made


def test_every_public_name_has_its_r_twin_or_a_stated_reason() -> None:
    hand_written, _generated = _r_exports()
    python_names = _python_names()
    assert set(TWINS) == python_names, (
        f"Python names without a twin decision: {sorted(python_names - set(TWINS))}; "
        f"twins of names Python no longer has: {sorted(set(TWINS) - python_names)}"
    )
    twins = {twin for twin in TWINS.values() if not twin.startswith("- ")}
    assert twins <= hand_written, f"twins cellucid-r does not export: {sorted(twins - hand_written)}"
    assert hand_written == twins | set(R_ONLY), (
        f"cellucid-r exports without a Python twin or a stated reason: {sorted(hand_written - twins - set(R_ONLY))}; "
        f"stated R-only exports it no longer has: {sorted(set(R_ONLY) - hand_written)}"
    )
    assert not twins & set(R_ONLY)


def test_the_actions_functions_are_the_same_in_both_packages() -> None:
    _hand_written, generated = _r_exports()
    methods = {name for name in vars(ViewerActions) if not name.startswith("_")}
    assert {f"cellucid_{name}" for name in methods} == generated
    # Every action of the catalog has its function in each package; the count
    # is said only by the generated action reference (a hand-kept count on a
    # reference page goes stale whenever an action is added or replaced).
    assert _catalog_functions() == generated
    reference = (
        Path(__file__).resolve().parents[1]
        / "docs/user_guide/r_package/g_api_reference_coverage/01_public_functions_and_classes.md"
    ).read_text(encoding="utf-8")
    assert re.search(r"action of the viewer, \d+ of them", reference) is None


def test_prepare_takes_the_same_arguments_in_both_packages() -> None:
    python = list(inspect.signature(prepare).parameters)
    r = evaluated_by_r("names(formals(cellucid_prepare))")
    assert python == r
    # The R reference page's signature block is the function's.
    reference = (
        Path(__file__).resolve().parents[1]
        / "docs/user_guide/r_package/g_api_reference_coverage/01_public_functions_and_classes.md"
    ).read_text(encoding="utf-8")
    block = re.search(r"```r\ncellucid_prepare\(\n(.*?)\n\)\n```", reference, re.S)
    assert block is not None
    assert re.findall(r"^\s+(\w+)", block.group(1), re.M) == r


def test_a_served_file_states_the_same_launch_defaults_from_both_packages() -> None:
    # Both packages name a served file's launch choices as prepare() and
    # cellucid_prepare() do (var_gene_id_column, embedding_defaults), with no
    # second name for any of them.
    serving = {"data", "port", "host", "open_browser", "quiet", "serve_web_ui", "web_source_url", "web_cache_dir",
               "allowed_hosts", "cache_bytes"}
    python = set(inspect.signature(serve_anndata).parameters) - serving
    # show_anndata(), AnnDataServer and the viewer's show take the same names.
    for function in (show_anndata, AnnDataServer.__init__):
        assert set(inspect.signature(function).parameters) - serving - {"self", "height"} == python, function
    # R's viewer takes, beside the served file, the arguments its path names (`.view_path_arguments`).
    assert python == set(evaluated_by_r(".view_path_arguments"))


def test_a_notebook_viewer_is_as_tall_in_both_packages() -> None:
    assert evaluated_by_r("eval(formals(cellucid_view)$height)") == [inspect.signature(show_anndata).parameters["height"].default]


def test_both_packages_say_the_same_words_when_the_web_app_source_is_unreachable() -> None:
    """The copy kept on this computer is served, or why not and how to get the
    app, in one text, filled the same way in both packages."""
    from cellucid import web_cache

    pairs = {
        "WEB_APP_KEPT_NOTICE": ".web_app_kept_notice",
        "WEB_APP_UNKEPT_NOTICE": ".web_app_unkept_notice",
        "WEB_APP_WAITING": ".web_app_waiting",
        "WEB_APP_SILENT": ".web_app_silent",
        "WEB_APP_UNAVAILABLE": ".web_app_unavailable",
        "WEB_APP_NOT_PUBLISHED": ".web_app_not_published",
        "WEB_APP_NOT_KEPT": ".web_app_not_kept",
        "WEB_APP_PART_KEPT": ".web_app_part_kept",
        "WEB_APP_SOME_KEPT": ".web_app_some_kept",
        "WEB_APP_COPY_UNREADABLE": ".web_app_copy_unreadable",
        "WEB_APP_GO_ON": ".web_app_go_on",
        "WEB_APP_TRY_AGAIN": ".web_app_try_again",
        "WEB_APP_CONNECT": ".web_app_connect",
        "WEB_APP_FILE_MISSING": ".web_app_file_missing",
    }
    r = evaluated_by_r(f"list({', '.join(f'{name} = {r_name}' for name, r_name in pairs.items())})")
    assert r == {name: [getattr(web_cache, name)] for name in pairs}


def test_a_note_is_the_same_record_in_both_packages(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """``prepare()`` logs each note as a record of its logger, and
    ``cellucid_prepare()`` says it as a condition of class ``cellucid_note``:
    the same fields (component, reason, elements, text), and for the same
    data the same notes, field for field."""
    from dataclasses import asdict, fields

    import numpy as np
    import pandas as pd
    from _prepare_notes import notes_logged

    from cellucid.prepare_data._data import Note

    # Two cells of one name and three genes, with nothing to draw.
    prepare(
        tmp_path / "n.zarr", format="zarr", gene_expression=np.array([[1.0, 0.0, 2.0], [3.0, 0.0, 1.0]]),
        obs=pd.DataFrame(index=["c", "c"]), var=pd.DataFrame(index=["g1", "g2", "g3"]),
        dataset_id="n", dataset_name="N", priority_seed=None,
    )
    python = [asdict(note) for note in notes_logged(caplog)]
    r = evaluated_by_r(
        "local({"
        "  notes <- list();"
        "  withCallingHandlers("
        "    cellucid_prepare(tempfile(fileext = '.zarr'), 'zarr',"
        "      gene_expression = matrix(c(1, 3, 0, 0, 2, 1), nrow = 2L, dimnames = list(c('c', 'c'), c('g1', 'g2', 'g3'))),"
        "      dataset_id = 'n', dataset_name = 'N', priority_seed = NULL),"
        "    cellucid_note = function(note) { notes[[length(notes) + 1L]] <<- note; invokeRestart('muffleMessage') });"
        "  lapply(notes, function(note) { held <- unclass(note); held[setdiff(names(held), c('message', 'call'))] })"
        "})"
    )
    assert [list(note) for note in r] == [[field.name for field in fields(Note)]] * len(r)
    # R reads every value as a vector: a field of one value is a list of one.
    assert r == [
        {key: list(value) if key == "elements" else [value] for key, value in note.items()} for note in python
    ]
    assert [note["reason"] for note in python] == ["names-made-unique", "no-embedding"]


def test_a_missing_r_is_a_skip_and_a_failure_where_r_is_required(monkeypatch: pytest.MonkeyPatch) -> None:
    import _r_package

    monkeypatch.setattr(_r_package, "_rscript", lambda: None)
    ask = _r_package.evaluated_by_r.__wrapped__
    monkeypatch.delenv("CELLUCID_REQUIRE_R", raising=False)
    with pytest.raises(pytest.skip.Exception):
        ask("1")
    monkeypatch.setenv("CELLUCID_REQUIRE_R", "1")
    # Any outcome is caught, so a skip here fails this test rather than skipping it.
    with pytest.raises(BaseException) as required:
        ask("1")
    assert required.type is pytest.fail.Exception
