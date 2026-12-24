"""Session format 5 in Python: the golden history read exactly, and applied.

The shared golden fixture (``tests/fixtures/history_golden``, written by the
web repository's ``scripts/generate-history-golden.mjs`` with the history
model's own constructors; its home is the web repository's
``tests/fixtures/``, and cellucid-python and cellucid-r each hold a copy the
tests compare with it byte for byte) holds every kind of record the model has: histories (a replay,
one removed), branches (a nested fork, a locked and an archived one), turns
(a notebook's, an agent's with its summary), notes, a bookmark, a paused
history, squashed steps (a paused period; a squash in mid-branch carrying a
note and a bookmark, with a fork after it), a deleted step and its journal
entry, a flagged step, a stale result. ``history_golden.expected.json`` says what reading it must give, and
the apply plans of a sequence of applies on one object: these tests compare
field by field. Synthesized files (``_session_files.py``) test every other
rule: what the share left out, damaged and newer files, and each apply rule
on its own.
"""

from __future__ import annotations

import ast
import base64
import builtins
import copy
import dataclasses
import errno
import hashlib
import json
import math
import re
import shutil
import struct
import warnings
from pathlib import Path
from typing import Any

import _session_files as files
import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from _refusals import refused
from _web_root import assert_shared_file, exported_by_web

import cellucid
from cellucid import (
    ApplyPlan,
    ApplyReport,
    CellucidSession,
    apply_cellucid_session_to_anndata,
    read_session,
)
from cellucid.anndata_session import _apply
from cellucid.anndata_session._analysis_codec import decode_analysis_result
from cellucid.anndata_session._apply import (
    GENE_SET_PREFIX,
    GENE_SETS_UNS_ONLY_NOTE,
    PRESENTATION_NOTE,
    cell_order_digest,
    cell_order_name_digest,
    field_digest,
    gene_set_columns,
    history_applied,
    name_hashes,
)
from cellucid.anndata_session._colors import COLORS_NOTE
from cellucid.anndata_session._groupings import RENAMED_COLUMN_NOTE
from cellucid.anndata_session._labels import ORDER_NOTE
from cellucid.anndata_session._viewer_names import write_viewer_names
from cellucid.history import (
    _BY_ID,
    NOTE_COLUMNS,
    STEP_COLUMNS,
    Diff,
    History,
    _describe_field_overlays,
)
from cellucid.session import (
    SESSION_SIGNATURE,
    SessionFileError,
    _hash_value,
    _js_number,
    _js_string,
    _js_stringify,
    newer_session_message,
    package_version,
)

FIXTURES = Path(__file__).parent / "fixtures" / "history_golden"
GOLDEN = FIXTURES / "history_golden.cellucid-session"
EXPECTED_JSON = FIXTURES / "history_golden.expected.json"
#: The golden's current state only, as the web app's Save… › Current state writes it.
GOLDEN_STATE = FIXTURES / "history_golden_state.cellucid-session"
#: Histories that rename the golden dataset's columns and categories in every way, and what applying one step after
#: another of them leaves on one object.
GOLDEN_NAMES = FIXTURES / "history_golden_names.cellucid-session"
NAMES_EXPECTED = json.loads((FIXTURES / "history_golden_names.expected.json").read_text(encoding="utf-8"))
#: The golden session's SHA-256, which names the file in a session, a plan and an apply record.
GOLDEN_SHA256 = hashlib.sha256(GOLDEN.read_bytes()).hexdigest()
#: The chunk kinds in the order the web app's writer puts them, as the golden holds them.
GOLDEN_KIND_ORDER = files.kind_order(files.unframe(GOLDEN.read_bytes())[0])
EXPECTED = json.loads(EXPECTED_JSON.read_text(encoding="utf-8"))
T1, T2, T3 = (history["id"] for history in EXPECTED["histories"])


@pytest.fixture(scope="module")
def golden() -> CellucidSession:
    return read_session(GOLDEN)


def golden_adata() -> ad.AnnData:
    """The dataset the golden session was saved on, as expected.json describes it: its counts, obs, var and embedding."""
    dataset = EXPECTED["dataset"]
    obs = pd.DataFrame(
        {
            name: pd.Categorical.from_codes(column["codes"], categories=column["categories"])
            for name, column in dataset["obs"].items()
        },
        index=pd.Index(dataset["obs_names"]),
    )
    counts = dataset["X"]
    adata = ad.AnnData(
        X=sp.csr_matrix((np.asarray(counts["data"], dtype=counts["dtype"]), counts["indices"], counts["indptr"]), shape=counts["shape"]),
        obs=obs,
        var=pd.DataFrame(dataset["var"], index=pd.Index(dataset["var_names"])),
    )
    adata.obsm["X_umap"] = np.asarray(dataset["obsm"]["X_umap"], dtype=np.float32)
    return adata


def golden_adata_with_raw() -> ad.AnnData:
    """The golden dataset with its raw matrix (``adata.raw``): every gene ``var`` has and two more, as
    expected.json names them; the values of ``raw.X`` enter no gene set's column, so they are zeros here."""
    adata = golden_adata()
    names = EXPECTED["dataset"]["raw"]["var_names"]
    adata.raw = ad.AnnData(X=sp.csr_matrix((adata.n_obs, len(names)), dtype=np.float32), obs=adata.obs[[]],
                           var=pd.DataFrame(index=pd.Index(names)))
    return adata


def _gene_set_frame(adata: ad.AnnData, var_axis: str | None) -> pd.DataFrame:
    """The frame an apply's gene-set columns are on: ``var``, or ``raw.var`` for the raw matrix's genes."""
    return adata.raw.var if var_axis == "raw" else adata.var


def _rows(plan: ApplyPlan) -> list[dict[str, Any]]:
    return [
        {"kind": row.kind, "domain": row.domain, "name": row.name, "column": row.column, "from": list(row.from_),
         "cells": row.cells, "status": row.status, "note": row.note}
        for row in plan.rows
    ]


# =============================================================================
# The golden fixture, read
# =============================================================================


@pytest.mark.parametrize(
    ("ours", "theirs"),
    [
        ("history_golden.cellucid-session", "history-golden.cellucid-session"),
        ("history_golden.expected.json", "history-golden.expected.json"),
        ("history_golden_state.cellucid-session", "history-golden-state.cellucid-session"),
    ],
)
def test_the_golden_files_are_the_web_apps_byte_for_byte(ours: str, theirs: str) -> None:
    assert_shared_file(f"tests/fixtures/history_golden/{ours}", f"tests/fixtures/{theirs}")


def test_the_expected_reading_names_the_golden_session() -> None:
    assert EXPECTED["sha256"] == GOLDEN_SHA256


def test_the_web_apps_current_state_only_reads_as_one_state(golden: CellucidSession) -> None:
    """Save… › Current state: one history of the opening and one squashed step, nobody named, no time, no note."""
    state = read_session(GOLDEN_STATE)
    assert (state.scope.content, state.scope.times, state.scope.notes, state.scope.chats) == ("state", "none", False, False)
    assert state.created_at == "1970-01-01T00:00:00.000Z"
    (history,) = state.histories
    assert history.created_at is None
    root, shared = history.step_records
    assert (root.kind, root.by.origin, shared.kind, shared.squashed.cause, shared.by.origin) == (
        "root", "startup", "squashed", "share", "user"
    )
    assert history.head_id == shared.id
    # What the golden shows, value for value; a user field's creation time and an analysis result's time of
    # computing are left out, as every time is.
    shown = history.step(shared.id).state()
    was = golden.history().step(golden.history().head_id).state()
    assert set(shown) == set(was)
    for domain in shown:
        if domain == "field-overlays":
            assert [field["createdAt"] for field in shown[domain]["userFields"]] == [None] * len(was[domain]["userFields"])
            continue
        if domain == "analysis":
            results = [_markers_payload(value) for value in (shown[domain], was[domain])]
            assert results[0]["stats"].pop("computedAt") is None and isinstance(results[1]["stats"].pop("computedAt"), int)
            assert _same_decoded(results[0], results[1])
            continue
        assert history._hashes(shared.id)[domain] == golden.history()._hashes(golden.history().head_id)[domain], domain


def _markers_payload(value: dict[str, Any]) -> Any:
    """The docked Marker genes result of an ``analysis`` value, decoded."""
    return decode_analysis_result(value["docked"]["modes"]["genesPanel"]["result"]["payload"])


def _same_decoded(a: Any, b: Any) -> bool:
    """Two decoded values the same: the same keys and items, arrays of one type holding the same values (NaN as NaN)."""
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return isinstance(a, np.ndarray) and isinstance(b, np.ndarray) and a.dtype == b.dtype and np.array_equal(a, b, equal_nan=a.dtype.kind == "f")
    if isinstance(a, dict) or isinstance(b, dict):
        return isinstance(a, dict) and isinstance(b, dict) and list(a) == list(b) and all(_same_decoded(a[key], b[key]) for key in a)
    if isinstance(a, list) or isinstance(b, list):
        return isinstance(a, list) and isinstance(b, list) and len(a) == len(b) and all(_same_decoded(x, y) for x, y in zip(a, b, strict=True))
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    return bool(type(a) is type(b) and a == b)


def test_the_header_reads_as_written(golden: CellucidSession) -> None:
    session = EXPECTED["session"]
    assert golden.created_at == session["created_at"]
    assert (golden.app.version, golden.app.catalog) == (session["app"]["version"], session["app"]["catalog"])
    assert [stamp.type for stamp in golden.actions] == session["actions"]
    assert all(re.fullmatch(r"[0-9a-f]{64}", stamp.params) for stamp in golden.actions)
    scope = session["scope"]
    assert golden.scope.histories == tuple(scope["histories"])
    assert [(entry.history, entry.branches) for entry in golden.scope.branches] == [
        (entry["history"], tuple(entry["branches"])) for entry in scope["branches"]
    ]
    for key in ("content", "results", "intermediates", "notes", "chats", "journal", "times", "source"):
        assert getattr(golden.scope, key) == scope[key]
    assert (list(golden.requires.obs), list(golden.requires.var)) == (session["requires"]["obs"], session["requires"]["var"])
    # Page chrome outside the history (the pressed selection tool), read-only and never applied.
    assert golden.chrome == session["chrome"]
    golden.chrome["pressed"].clear()
    assert golden.chrome == session["chrome"]
    assert golden.active_history == session["active_history"] == T1
    assert golden.sha256 == GOLDEN_SHA256
    assert len(golden._contents.values) == session["values"]
    assert golden.dataset_fingerprint["cellOrder"]["digest"] == EXPECTED["dataset"]["cell_order_digest"]
    assert golden.source == {"kind": "sample", "dataset": EXPECTED["dataset"]["id"]}
    assert golden.cells is None and golden.genes is None


def test_a_person_s_own_gene_set_file_reads_as_written(golden: CellucidSession) -> None:
    # The web app's golden of categoricals carries one; a file that carries none has none, and says nothing of it.
    session = read_session(FIXTURES / "history_golden_categoricals.cellucid-session")
    expected = json.loads((FIXTURES / "history_golden_categoricals.expected.json").read_text(encoding="utf-8"))["session"]["library"]
    assert [
        {"sha256": digest, "kind": file.kind, "name": file.name, "text": file.content.decode("utf-8")} for digest, file in session.library.items()
    ] == expected
    assert (golden.library, golden.scope.library) == ({}, "include")


@pytest.mark.core
@pytest.mark.parametrize("index", [0, 1, 2], ids=["annotation", "replay", "removed"])
def test_every_history_reads_as_expected(golden: CellucidSession, index: int) -> None:
    expected = EXPECTED["histories"][index]
    history = golden.histories[index]
    assert (history.id, history.name, history.removed is not None, history.start.kind) == (
        expected["id"], expected["name"], expected["removed"], expected["start"]
    )
    assert (history.head_id, history.active_branch, history.main_branch) == (
        expected["head"], expected["active_branch"], expected["main_branch"]
    )
    paused = history.paused
    assert (None if paused is None else {"at": paused.at, "origins": [by.origin for by in paused.by], "draft": paused.draft}) == expected["paused"]
    assert [
        {"id": group.id, "name": group.name, "branch": group.branch, "first": group.first, "last": group.last,
         "steps": list(group.step_ids), "n_notes": len(group.notes)}
        for group in history.groups
    ] == expected["groups"]
    assert [
        {"step": step.id, "cause": step.squashed.cause, "count": step.squashed.count,
         "origins": [by.origin for by in step.squashed.by], "touches": list(step.touches),
         "carried": {"notes": list(step.squashed.carried.notes), "bookmarks": list(step.squashed.carried.bookmarks)}}
        for step in history.step_records if step.kind == "squashed"
    ] == expected["squashed"]
    assert [
        {"id": branch.id, "name": branch.name, "base": branch.base, "tip": branch.tip, "main": branch.main,
         "locked": branch.locked, "archived": branch.archived, "n_notes": len(branch.notes),
         "path": branch.steps["id"].tolist(), "own": branch.own_steps["id"].tolist()}
        for branch in history.branches
    ] == expected["branches"]
    table = history.steps
    assert list(table.columns) == list(STEP_COLUMNS) == expected["steps"]["columns"]
    rows = []
    for row in table.itertuples(index=False):
        values = list(row)
        at = values[STEP_COLUMNS.index("at")]
        values[STEP_COLUMNS.index("at")] = None if pd.isna(at) else int(at.value // 1_000_000)
        rows.append([None if value is None or value is pd.NA or (isinstance(value, float) and math.isnan(value)) else value for value in values])
    assert rows == expected["steps"]["rows"]
    assert str(table["at"].dtype) == "datetime64[ns, UTC]"
    assert [
        {"id": turn.id, "label": turn.label, "origin": turn.by.origin, "branch": turn.branch,
         "steps": table.loc[table["turn"] == turn.id, "id"].tolist(), "summary": turn.notes[0].text if turn.notes else None}
        for turn in history.turns
    ] == expected["turns"]
    notes = history.notes_table()
    assert list(notes.columns) == list(NOTE_COLUMNS)
    assert [
        {"id": row.id, "on": {row.on: row.target}, "text": row.text, "origin": row.origin}
        for row in notes.itertuples(index=False)
    ] == expected["notes"]
    assert [{"id": entry.id, "op": entry.op, "label": entry.label, "purged": entry.purged} for entry in history.journal] == expected["journal"]
    assert history.stale() == expected["stale"]
    assert [entry["conversation"] for entry in golden.conversations(history)] == expected["conversations"]
    # The figures' pictures the file carries, as the web app wrote them.
    assert [
        {"conversation": entry["conversation"], "figure": figure, "mime_type": mime_type, "bytes": len(data),
         "bytes_sha256": hashlib.sha256(data).hexdigest()}
        for entry in golden.conversations(history) for figure, (mime_type, data) in entry["figures"].items()
    ] == expected["figures"]


def test_a_step_is_out_of_date_as_the_web_app_read_it_when_it_wrote_the_file(golden: CellucidSession) -> None:
    # The removed history: a column "gate" pushed, its "out" cells hidden, the T cells shown highlighted (s4),
    # a category of cell_type renamed (s5), the gate's values pushed again (s6). Compared by what decides the
    # highlight's cells, the rename changes nothing; the gate's new values do, from s6.
    history = golden.history(T3)
    assert history.head_id == "s6"
    reasons = ['Fields and labels changed at step 6 ("Added column gate").']
    assert history.stale() == [{"step": "s4", "cause": "s6", "inputs": ["field-overlays"], "reasons": reasons}]
    assert history.step("s4").stale == {"cause": "s6", "inputs": ["field-overlays"], "reasons": reasons}
    assert history.step("s5").type == "category.rename" and history.step("s5").stale is None
    assert history.steps.set_index("id")["stale"].to_dict() == {f"s{n}": n == 4 for n in range(7)}
    # The session holds it as the web app wrote it: each input with its own cause.
    assert [(entry.history, entry.step, entry.cause, [(item.input, item.cause, item.during) for item in entry.inputs]) for entry in golden.stale] == [
        (T3, "s4", "s6", [("field-overlays", "s6", False)]),
    ]


def test_the_state_at_a_step_is_the_one_written(golden: CellucidSession) -> None:
    for state in EXPECTED["states"].values():
        history = golden.history(state["history"])
        assert history._hashes(state["step"]) == state["values"]
        values = history.step(state["step"]).state()
        assert set(values) == set(state["values"])
        assert all(_hash_value(golden._value(value_hash)) == value_hash for value_hash in state["values"].values())
    head = golden.history().step("s13").state()
    score = next(field for field in head["field-overlays"]["userFields"] if field["key"] == "score")
    assert score["values"]["cells"].tolist() == EXPECTED["values"]["score"]["cells"]
    assert score["values"]["values"].dtype == np.float32
    assert [None if math.isnan(value) else value for value in score["values"]["values"].tolist()] == pytest.approx(
        EXPECTED["values"]["score"]["values"], nan_ok=True
    )
    merged = next(field for field in head["field-overlays"]["userFields"] if field["key"] == "cell_type (merged)")
    assert merged["categories"] == EXPECTED["values"]["merged"]["categories"]
    assert merged["codes"]["values"].tolist() == EXPECTED["values"]["merged"]["codes"]
    assert head["highlights"]["pages"][0]["groups"][0]["cells"].tolist() == EXPECTED["values"]["doublets"]
    # Numbers JSON cannot hold come back as they were written.
    assert math.copysign(1.0, head["camera"]["views"][0]["orbit"]["theta"]) < 0
    assert math.isnan(head["settings"]["controls"]["gamma"]["value"])


def test_diffs_say_what_differs_domain_by_domain(golden: CellucidSession) -> None:
    for entry in EXPECTED["diffs"]:
        a = golden.history(entry["a"]["history"]).step(entry["a"]["step"])
        b = golden.history(entry["b"]["history"]).step(entry["b"]["step"])
        diff = a.diff(b)
        assert isinstance(diff, Diff)
        assert [{"domain": domain, "name": name, "line": line} for domain, name, line in diff.rows] == entry["rows"]
        assert list(diff.table.columns) == ["domain", "name", "line"]
        if entry["a"]["history"] == entry["b"]["history"]:
            assert diff.common is not None
        else:
            assert diff.common is None
    history = golden.history()
    assert history.step("s5").diff("s13").common == "s5"
    assert history.step("s13").diff("s9").common == "s2"


def test_methods_and_pseudocode_are_the_web_apps_words(golden: CellucidSession) -> None:
    for entry in EXPECTED["methods"]:
        assert golden.history(entry["history"]).methods(entry["branch"]) == entry["text"]
    for entry in EXPECTED["pseudocode"]:
        assert golden.history(entry["history"]).pseudocode(entry["branch"]) == entry["text"]
    # With no branch named, what the history shows: here Main at its tip.
    history = golden.history()
    main = EXPECTED["methods"][0]["text"]
    assert history.methods() == main
    # After an undo, no undone step; a branch named, to its tip; on another branch, that branch.
    undone = EXPECTED["undone"]
    shown = _showing(golden.history(undone["history"]), undone["branch"], undone["head"])
    assert (shown.methods(), shown.pseudocode()) == (undone["methods"], undone["pseudocode"])
    assert shown.methods(undone["branch"]) == main
    scratch = _showing(history, "b3", history.branch("b3").tip)
    assert scratch.pseudocode() == history.pseudocode("b3") and scratch.methods() == history.methods("b3")
    # A step whose result was computed while another was taken is told where it read its inputs.
    told = EXPECTED["meanwhile"]
    meanwhile = copy.copy(golden.history(told["history"]))
    object.__setattr__(meanwhile, "step_records", tuple(
        dataclasses.replace(step, read_at=told["read_at"]) if step.id == told["step"] else step for step in meanwhile.step_records
    ))
    object.__setattr__(meanwhile, _BY_ID, None)
    assert (meanwhile.methods("b0"), meanwhile.pseudocode("b0")) == (told["methods"], told["pseudocode"])
    assert meanwhile.pseudocode("b0") != history.pseudocode("b0")


def _read_before_written(script: str) -> list[str]:
    """The names a module reads before any line above gives them, those a function of it reads that nothing gives, and
    the names of modules it writes over."""
    def written(node: ast.AST) -> set[str]:
        names = {part.id for part in ast.walk(node) if isinstance(part, ast.Name) and isinstance(part.ctx, ast.Store)}
        names |= {(alias.asname or alias.name).split(".")[0] for part in ast.walk(node) if isinstance(part, (ast.Import, ast.ImportFrom)) for alias in part.names}
        names |= {part.arg for part in ast.walk(node) if isinstance(part, ast.arg)}
        return names | {part.name for part in ast.walk(node) if isinstance(part, ast.FunctionDef)}

    def read(node: ast.AST) -> set[str]:
        return {part.id for part in ast.walk(node) if isinstance(part, ast.Name) and isinstance(part.ctx, ast.Load)}

    module = ast.parse(script)
    everything = written(module) | set(dir(builtins))
    known = set(dir(builtins))
    missing = []
    imported: set[str] = set()
    for statement in module.body:
        if isinstance(statement, (ast.Import, ast.ImportFrom)):
            imported |= written(statement)
        elif not isinstance(statement, ast.FunctionDef):
            missing += sorted(written(statement) & imported)
        known |= written(statement)
        missing += sorted(read(statement) - (everything if isinstance(statement, ast.FunctionDef) else known))
    return missing


def test_the_web_apps_script_of_a_branch_is_python_that_reads_nothing_it_has_not_made() -> None:
    assert _read_before_written("import a as b\nx = 1\nprint(x, y)\ny = 2\nb = 3") == ["y", "b"]
    for entry in EXPECTED["scripts"]:
        assert _read_before_written(entry["text"]) == [], entry["branch"]


def _helper_of_the_scripts(name: str) -> Any:
    """A function the web app's scripts carry, as they carry it."""
    text = next(entry["text"] for entry in EXPECTED["scripts"] if f"def {name}(" in entry["text"])
    helper = next(node for node in ast.parse(text).body if getattr(node, "name", None) == name)
    names: dict[str, Any] = {"np": np, "pd": pd, "sp": sp}
    exec(ast.get_source_segment(text, helper), names)  # noqa: S102  (the web app's own text, from the fixture)
    return names[name]


def test_a_script_calls_the_groups_of_a_column_as_the_web_app_does() -> None:
    as_shown = _helper_of_the_scripts("as_shown")
    for held, shown in [
        (pd.Categorical([1, 10, None, 2]), ["1", "10", None, "2"]),
        (pd.Categorical([0.5, 1.0, 1e-7, 1e21]), [_js_number(number) for number in (0.5, 1.0, 1e-7, 1e21)]),
        (np.array([True, False, True, True]), ["true", "false", "true", "true"]),
        (pd.Categorical([True, None, False, True]), ["true", None, "false", "true"]),
        (pd.Categorical(["B", "b", None, "1"]), ["B", "b", None, "1"]),
    ]:
        values = as_shown(pd.Series(held, index=list("wxyz")))
        assert [None if pd.isna(name) else name for name in values] == shown
        assert list(values.index) == list("wxyz")
    # The order of the groups stays, and a column of numbers is no column of groups.
    assert list(as_shown(pd.Series(pd.Categorical([10, 2, 1]))).cat.categories) == ["1", "2", "10"]
    numbers = pd.Series([1.5, 2.5])
    assert as_shown(numbers) is numbers


def test_a_script_keeps_what_the_cells_hidden_since_were_given() -> None:
    give_back = _helper_of_the_scripts("give_back")
    whole = ad.AnnData(np.zeros((5, 2), dtype=np.float32), obs=pd.DataFrame(index=list("abcde")))
    first = whole[:4].copy()
    first.obs["group"] = pd.Categorical(["x", "x", "y", "y"])
    first.obsm["X_map"] = np.arange(8, dtype=np.float32).reshape(4, 2)
    first.obsp["graph"] = sp.csr_matrix(np.ones((4, 4), dtype=np.float32) - np.eye(4, dtype=np.float32))
    give_back(first, whole)
    # Fewer cells are shown, and one more thing is computed on them.
    second = whole[:2].copy()
    second.obsm["X_other"] = np.ones((2, 1), dtype=np.float32)
    give_back(second, whole)
    np.testing.assert_array_equal(whole.obsm["X_map"][:4], first.obsm["X_map"])
    assert np.isnan(whole.obsm["X_map"][4]).all()
    assert whole.obsp["graph"].nnz == 12
    assert whole.obs["group"].astype(object).tolist()[:4] == ["x", "x", "y", "y"]
    assert np.isfinite(whole.obsm["X_other"]).ravel().tolist() == [True, True, False, False, False]
    # What is computed again on them replaces the values of all, as Cellucid's results do.
    third = whole[:2].copy()
    third.obsm["X_map"] = np.zeros((2, 2), dtype=np.float32)
    give_back(third, whole)
    assert np.isfinite(whole.obsm["X_map"][:, 0]).tolist() == [True, True, False, False, False]


def _showing(history: History, branch: str, step: str) -> History:
    """``history`` as a file holds it when the person left it at ``step`` of ``branch``."""
    shown = copy.copy(history)
    object.__setattr__(shown, "active_branch", branch)
    object.__setattr__(shown, "head_id", step)
    return shown


def test_records_are_found_by_name_or_id_and_refused_naming_the_others(golden: CellucidSession) -> None:
    # The removed history shares the active one's name: names are among the histories not removed.
    assert golden.history("Annotation").id == T1
    assert golden.history(" annotation ").id == T1
    assert golden.history(T3).removed is not None
    with pytest.raises(SessionFileError) as refusal:
        golden.history("Nothing")
    assert refusal.value.code == "no-such-history"
    assert str(refusal.value) == 'There is no history "Nothing"; the histories are "Annotation" and "Annotation (replay)".'
    history = golden.history()
    assert history.branch("without SCORE").id == "b1"
    assert history.branch("b2").name == "Clusters"
    assert history.branch().id == history.active_branch
    with pytest.raises(SessionFileError) as refusal:
        history.branch("Gone")
    assert refusal.value.code == "no-such-branch"
    # Every branch named, in the history's order, as the expected reading lists them.
    names = [f'"{branch["name"]}"' for branch in EXPECTED["histories"][0]["branches"]]
    assert str(refusal.value) == f'There is no branch "Gone"; the branches are {", ".join(names[:-1])} and {names[-1]}.'
    assert names[:2] == ['"Main"', '"Without score"']
    with pytest.raises(SessionFileError) as refusal:
        history.step("s11")
    assert refusal.value.code == "no-such-step"
    # The reader names its own call, not the agents' history_get.
    assert str(refusal.value) == 'There is no step "s11" in the history "Annotation"; History.steps lists its steps.'


@pytest.mark.core
def test_steps_carry_every_field_of_the_model(golden: CellucidSession) -> None:
    history = golden.history()
    agent = history.step("s5")
    assert (agent.by.origin, agent.by.agent, agent.by.model, agent.by.turn) == ("agent", "Claude", "claude-sonnet-4-6", "claude-1")
    assert agent.bookmark == "Markers saved" and [note.text for note in agent.notes] == ["Top hits match the paper."]
    assert (agent.kind, agent.v, agent.group, agent.squashed) == ("action", 1, None, None)
    assert not hasattr(agent, "picture") and not hasattr(agent, "picture_png"), "no step holds a picture"
    root = history.step("s0")
    assert (root.kind, root.type, root.v) == ("root", None, None)
    # The notebook's whole turn, grouped.
    qc = history.group("qc")
    assert (qc.id, qc.name, qc.step_ids, qc.branch) == ("g0", "QC", ("s2", "s3"), "b0")
    assert history.group("g0") is qc and [note.text for note in qc.notes] == ["Doublets marked and the score pushed from the notebook."]
    assert history.step("s2").group == "g0" and qc.steps["id"].tolist() == ["s2", "s3"]
    with pytest.raises(SessionFileError) as refusal:
        history.group("Clustering")
    assert refusal.value.code == "no-such-step-group"
    assert str(refusal.value) == 'There is no group "Clustering"; the groups are "QC" and "Run an analysis".'
    # What changed while recording was paused: one squashed step with no action of its own.
    paused = history.step("s14")
    assert (paused.kind, paused.type, paused.params, paused.v, paused.code) == ("squashed", None, None, None, None)
    assert (paused.squashed.cause, paused.squashed.count, [by.origin for by in paused.squashed.by]) == ("paused", None, ["user", "host"])
    assert paused.label == "While paused: Colors, Settings" and paused.touches == ("colors", "settings")
    assert paused.state()["settings"]["controls"]["point-size"]["value"] == 5, "a squashed step restores exactly"
    paused_history = golden.history(T2).paused
    assert paused_history is not None and [by.origin for by in paused_history.by] == ["user"] and paused_history.draft is None
    # A squash in mid-branch keeps the last replaced step's id; what the replaced steps carried is kept.
    tidied = history.step("s16")
    assert (tidied.kind, tidied.squashed.cause, tidied.squashed.count) == ("squashed", "steps", 2)
    assert list(tidied.squashed.carried.bookmarks) == ["Before tidying"] and len(tidied.squashed.carried.notes) == 1
    assert history.step("s17").parent == "s16" and history.branch("Tidy fork").base == "s16"
    with refused("no-such-step", SessionFileError):
        history.step("s15")
    analysis = history.step("s4")
    # Grouped by cell_type, whose merge (s13) made a column of its own: up to date, as the web app reads it.
    assert analysis.stale is None
    assert set(analysis.reads) == {"cells", "mapping", "expression", "field-overlays", "views", "filters", "visibility", "highlights", "computed", "analysis"}
    camera = history.step("s10")
    assert (camera.merged, camera.until - camera.at, camera.ms, camera.coalesce_key) == (3, 2000, None, "camera:View 1")
    flagged = history.step("s12")
    assert flagged.status == "unapplicable" and flagged.before == flagged.after
    assert flagged.reason == 'There is no highlight "Gate" on page "QC"; its highlights are "Doublets".'
    pushed = history.step("s3")
    assert pushed.params["cells"].dtype == np.uint32 and pushed.params["values"].dtype == np.float32
    replayed = golden.history(T2).step("s1")
    assert (replayed.replay_of.history, replayed.replay_of.step) == (T1, "s1")
    start = golden.history(T2).start
    assert start.from_.branch.name == "Main" and [entry.outcome for entry in start.report] == ["applied", "applied", "unmatched"]
    assert start.mapping.genes[0].from_ == "Cd3e"
    assert [entry.op for entry in history.journal] == [
        "note.add", "bookmark.set", "group.create", "branch.lock", "branch.archive", "step.delete", "squash",
    ]
    grouped = history.journal[2].after
    # A group edit records which steps the group held (memberships), never the steps.
    assert [group.name for group in grouped.groups] == ["QC"] and grouped.steps == ()
    assert [(item.group, item.from_, item.to) for item in grouped.memberships] == [("g0", "s2", "s3")]
    deleted = history.journal[5]
    assert deleted.op == "step.delete" and [step.id for step in deleted.before.steps] == ["s6", "s11", "s12"]
    # A step in a journal entry is a record of what was removed, not a step of the tree.
    assert type(deleted.before.steps[1]) is cellucid._history_model.Step


# =============================================================================
# Applying the golden fixture: the shared plans
# =============================================================================


@pytest.mark.core
@pytest.mark.parametrize("chain", NAMES_EXPECTED["chains"], ids=[chain["name"] for chain in NAMES_EXPECTED["chains"]])
def test_an_object_that_holds_an_earlier_applys_names_is_read_as_the_history_means_it(chain: dict[str, Any]) -> None:
    session = read_session(GOLDEN_NAMES)
    adata = golden_adata()
    for index, entry in enumerate(chain["steps"], 1):
        where = f"{chain['name']}, {index}: {entry['step']}"
        plan = session.apply(adata, history=entry["history"], step=entry["step"])
        assert [row for row in _rows(plan) if row["kind"] != "presentation"] == entry["rows"], where
        assert plan.apply().applied is entry["applied"], where
        for name, column in entry["obs"].items():
            called = column["categories"]
            assert adata.obs[name].cat.categories.tolist() == list(dict.fromkeys(called)), f"{where}: {name}"
            assert adata.obs[name].tolist() == [called[code] for code in EXPECTED["dataset"]["obs"][column["was"]]["codes"]], f"{where}: the cells of {name}"
        assert len(adata.obs.columns) == len(EXPECTED["dataset"]["obs"]), f"{where}: no column more"


@pytest.mark.core
def test_the_apply_sequence_gives_the_shared_plans(golden: CellucidSession) -> None:
    adata = golden_adata()
    assert cell_order_digest(adata.obsm["X_umap"]) == EXPECTED["dataset"]["cell_order_digest"]
    first = None
    for entry in EXPECTED["apply"]["sequence"]:
        plan = golden.apply(adata, history=entry["history"], branch=entry["branch"], step=entry["step"], overwrite=entry["overwrite"])
        assert isinstance(plan, ApplyPlan)
        assert (plan.history, plan.branch, plan.step) == (entry["expect"]["history"], entry["expect"]["branch"], entry["expect"]["step"])
        assert plan.session_sha256 == GOLDEN_SHA256
        assert {"obs": list(plan.requires.obs), "var": list(plan.requires.var)} == entry["requires"]
        assert _rows(plan) == entry["rows"], entry["name"]
        assert list(plan.table.columns) == ["kind", "domain", "name", "column", "from", "cells", "status", "note"]
        # Printed, each row and its whole note, in the width of the screen.
        printed = " ".join(str(plan).split())
        assert all(f"{row.kind} {row.name}" in printed and (row.note or "") in printed for row in plan.rows)
        assert all(len(line) <= 80 for line in str(plan).splitlines() if line.startswith("    "))
        frame = _gene_set_frame(adata, entry["var_axis"])
        before = {name: frame[name].tolist() for name in frame.columns}
        report = plan.apply()
        assert isinstance(report, ApplyReport) and report.adata is adata
        # The gene sets' columns the apply wrote, on the gene axis the step's mapping reads: new ones, and replaced
        # ones (their values changed).
        frame = _gene_set_frame(adata, entry["var_axis"])
        written = [
            {"name": name, "values": frame[name].tolist()}
            for name in frame.columns if name.startswith(GENE_SET_PREFIX) and before.get(name) != frame[name].tolist()
        ]
        assert written == entry["var_columns"], entry["name"]
        assert all(frame[column["name"]].dtype == bool for column in written)
        assert report.applied is entry["applied"], entry["name"]
        assert (report.provenance is None) is not entry["applied"]
        if first is None:
            first = report
    assert first is not None and first.provenance is not None
    provenance = cellucid._history_model.as_json("Provenance", first.provenance)
    assert {key: value for key, value in provenance.items() if key not in ("applied_at", "cellucid_version", "package")} == EXPECTED["apply"]["provenance"]
    assert provenance["package"] == "python" and provenance["cellucid_version"] == package_version()
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{3}Z", provenance["applied_at"])
    # What the object holds now.
    assert adata.obs["cell_type"].cat.categories.tolist() == ["B cell", "T cell", "NK"]
    assert "cluster" in adata.obs and "leiden" not in adata.obs
    assert adata.obs["cellucid_highlight__QC__Doublets"].sum() == len(EXPECTED["values"]["doublets"])
    assert adata.obs["cellucid_highlight__Types__cell_type_T_cell"].sum() == len(EXPECTED["values"]["t_cells"])
    assert adata.obs["score"].dtype == np.float32
    assert adata.obs["cell_type (merged)"].cat.categories.tolist() == EXPECTED["values"]["merged"]["categories"]
    gene_set = adata.uns["cellucid"]["gene_sets"]["T cell markers"]
    assert (gene_set["genes"], gene_set["origin"]) == (["CD3E", "NKG7"], "session")
    marked = adata.var["cellucid_gene_set__T_cell_markers"]
    assert marked.dtype == bool
    assert adata.var_names[marked.to_numpy()].tolist() == ["CD3E", "NKG7"]
    records = history_applied(adata)
    applied = [(entry["expect"]["step"], entry["expect"]["branch"]) for entry in EXPECTED["apply"]["sequence"] if entry["applied"]]
    assert [(record["step"], record["branch"]) for record in records] == applied
    assert json.loads(adata.uns["cellucid"]["history_applied"]) == records
    assert cellucid.history_applied(adata) == records


def test_a_cut_and_a_highlight_that_follow_a_gene_are_applied_with_the_cells_they_hold(golden: CellucidSession) -> None:
    """The golden's "Ranges" branch: a gene cut into ranges, two of the cut's categories merged, a range of the gene and a
    category of the cut highlighted, each with the number of cells the viewer had read the gene for."""
    entry = EXPECTED["apply"]["ranges"]
    adata = golden_adata()
    plan = golden.apply(adata, history=entry["history"], branch=entry["branch"], step=entry["step"])
    assert (plan.history, plan.branch, plan.step) == (entry["expect"]["history"], entry["expect"]["branch"], entry["expect"]["step"])
    assert {"obs": list(plan.requires.obs), "var": list(plan.requires.var)} == entry["requires"]
    assert _rows(plan) == entry["rows"]
    assert plan.apply().applied is entry["applied"]
    for name, column in entry["obs"].items():
        assert adata.obs[name].cat.categories.tolist() == column["categories"]
        assert adata.obs[name].cat.codes.tolist() == column["codes"]
    for name, cells in entry["highlights"].items():
        assert np.flatnonzero(adata.obs[name].to_numpy(dtype=bool)).tolist() == cells


def _of_gene(operation: dict[str, Any], kind: str = "gene-expression") -> dict[str, Any]:
    """``field-overlays`` of one column cut from a gene, or from another ``kind`` of source."""
    field = files.user_category("user_cat_1", "cut", ["low", "high"], [0, 1, 0, 1, 0, 1])
    return {"field-overlays": files.overlays(user_fields=[
        {**field, "sourceField": {"kind": kind, "sourceKey": "count", "sourceIndex": 0}, "operation": operation}])}


def _group_of(source: str, group_type: str = "range", **more: Any) -> dict[str, Any]:
    of = {"range": {"min": 1, "max": 2}} if group_type == "range" else {"category": "a"}
    group = files.group("highlight_1", "group", [1, 2], kind=group_type, field={"source": source, "key": {"obs": "count", "var": "G1"}[source]}, **of, **more)
    return {"highlights": files.highlights(files.page("page_1", "Page", group))}


@pytest.mark.parametrize(("state", "code"), [
    (_of_gene({"type": "cut", "edges": [0], "known": 4}), None),
    (_of_gene({"type": "cut", "edges": [0]}), "apply-value-whole-number"),
    (_of_gene({"type": "cut", "edges": [0], "known": -1}), "apply-value-whole-number"),
    (_of_gene({"type": "group-categories", "cut": {"edges": [0], "known": 6, "labels": [0, 1]}}), None),
    (_of_gene({"type": "group-categories", "cut": {"edges": [0], "labels": [0, 1]}}), "apply-value-whole-number"),
    (_of_gene({"type": "cut", "edges": [0]}, "continuous-obs"), None),
    (_of_gene({"type": "cut", "edges": [0], "known": 6}, "continuous-obs"), "apply-value-keys"),
    (_group_of("var", known=6), None),
    (_group_of("var"), "apply-value-keys"),
    (_group_of("var", known=1.5), "apply-value-whole-number"),
    (_group_of("obs"), None),
    (_group_of("obs", known=6), "apply-value-keys"),
    (_group_of("obs", "category"), None),
    (_group_of("obs", "category", known=6), None),
    (_group_of("obs", "category", known=-1), "apply-value-whole-number"),
])
def test_what_follows_a_gene_says_for_how_many_cells_it_was_read(tmp_path: Path, state: dict[str, Any], code: str | None) -> None:
    session = read_session(_write(tmp_path, {"set": state}))
    if code is None:
        assert [row.status for row in session.apply(_small()).rows] == ["write"]
        return
    with refused(code):
        session.apply(_small())


def test_a_step_that_reads_the_raw_matrix_marks_its_gene_sets_on_raw_var(golden: CellucidSession, tmp_path: Path) -> None:
    """The golden's "Raw genes" branch: its mapping reads ``raw.X`` while the session was saved reading ``X``, so the
    gene set's column is on raw's genes (``adata.raw.var``, a gene ``var`` lacks marked too), the shared plan's."""
    entry = EXPECTED["apply"]["raw"]
    adata = golden_adata_with_raw()
    plan = golden.apply(adata, history=entry["history"], branch=entry["branch"], step=entry["step"])
    assert isinstance(plan, ApplyPlan)
    assert (plan.history, plan.branch, plan.step) == (entry["expect"]["history"], entry["expect"]["branch"], entry["expect"]["step"])
    assert {"obs": list(plan.requires.obs), "var": list(plan.requires.var)} == entry["requires"]
    assert _rows(plan) == entry["rows"]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        report = plan.apply()
    assert report.applied is entry["applied"]
    assert entry["var_axis"] == "raw"
    raw = adata.raw.var
    assert [{"name": name, "values": raw[name].tolist()} for name in raw.columns if name.startswith(GENE_SET_PREFIX)] == entry["var_columns"]
    assert raw["cellucid_gene_set__Raw_markers"].dtype == bool
    assert adata.raw.var_names[raw["cellucid_gene_set__Raw_markers"].to_numpy()].tolist() == ["NKG7", "NEAT1"]
    assert not any(name.startswith(GENE_SET_PREFIX) for name in adata.var.columns), "var keeps its columns as stored"
    assert adata.uns["cellucid"]["gene_sets"]["Raw markers"]["genes"] == ["NKG7", "NEAT1"]
    # Kept by anndata's writers, and read back the same step is there already.
    adata.write_h5ad(tmp_path / "raw.h5ad")
    adata.write_zarr(tmp_path / "raw.zarr")
    for read in (ad.read_h5ad(tmp_path / "raw.h5ad"), ad.read_zarr(tmp_path / "raw.zarr")):
        assert read.raw.var["cellucid_gene_set__Raw_markers"].tolist() == entry["var_columns"][0]["values"]
        assert not golden.apply(read, branch=entry["branch"], dry_run=False).applied
    # An object without the raw matrix has no raw.var: the set is kept in uns only, and the apply says why.
    plain = golden_adata()
    message = ("The gene sets are kept in uns['cellucid']['gene_sets'] only: raw.var['cellucid_gene_set__Raw_markers'] is on "
               "the genes of the raw matrix, which this object does not have.")
    with pytest.warns(UserWarning, match=re.escape(message)):
        kept = golden.apply(plain, branch=entry["branch"], dry_run=False)
    assert _rows(kept.plan) == entry["rows"]
    assert plain.uns["cellucid"]["gene_sets"]["Raw markers"]["genes"] == ["NKG7", "NEAT1"]
    assert not any(name.startswith(GENE_SET_PREFIX) for name in plain.var.columns)


def test_an_apply_that_fails_or_is_interrupted_leaves_the_object_as_it_was(
    golden: CellucidSession, monkeypatch: pytest.MonkeyPatch
) -> None:
    def held(adata: ad.AnnData) -> dict[str, Any]:
        """Every value the object holds, in order, by its slot and key."""
        frames = {"obs": adata.obs, "var": adata.var, "raw.var": adata.raw.var}
        mappings = {name: getattr(adata, name) for name in ("obsm", "varm", "obsp", "uns")} | {"raw.varm": adata.raw.varm}
        return {name: [(key, frame[key].tolist(), frame[key].dtype) for key in frame] for name, frame in frames.items()} | {
            name: copy.deepcopy(list(mapping.items())) for name, mapping in mappings.items()}

    # Ctrl-C right after any of the writes: the computed elements, the columns, the records that name them, a gene set's column.
    for writer in ("write_computed", "write_columns", "rename_groupings", "write_column"):
        adata = golden_adata_with_raw()
        before = held(adata)
        plan = golden.apply(adata, branch=EXPECTED["apply"]["raw"]["branch"])
        write = getattr(_apply, writer)

        def interrupted(*args: Any, _write: Any = write, **kwargs: Any) -> None:
            _write(*args, **kwargs)
            raise KeyboardInterrupt

        with monkeypatch.context() as patch, pytest.raises(KeyboardInterrupt):
            patch.setattr(_apply, writer, interrupted)
            plan.apply()
        np.testing.assert_equal(held(adata), before, err_msg=writer)
        # Nothing of it is in the way of the same plan.
        assert plan.apply().applied


def test_an_apply_reads_the_names_a_pull_of_the_same_history_gave(golden: CellucidSession) -> None:
    """The viewer's names pulled onto the object, then its session applied: each is there already."""
    adata, other = golden_adata(), golden_adata()
    plan = golden.apply(adata)
    assert isinstance(plan, ApplyPlan)
    overlays = golden.history(plan.history).step(plan.step).state()["field-overlays"]
    names = {
        "history": plan.history, "branch": plan.branch, "step": plan.step,
        "columns": [{"key": entry["key"], "name": entry["name"]} for entry in overlays["renamedFields"] if entry["source"] == "obs"],
        "categories": [{"column": entry["field"], "category": str(entry["category"]), "name": str(entry["name"])}
                       for entry in overlays["renamedCategories"] if entry["source"] == "obs"],
    }
    assert names["categories"]
    write_viewer_names(adata, names, take_back=True)
    applied, plain = golden.apply(adata, dry_run=False), golden.apply(other, dry_run=False)
    assert isinstance(applied, ApplyReport) and isinstance(plain, ApplyReport)
    labels = {row.status for row in applied.plan.rows if row.kind in ("column-renamed", "categories-renamed", "categories-merged")}
    assert labels == {"unchanged"}
    pd.testing.assert_frame_equal(adata.obs, other.obs)
    # And the other way: a pull after the apply renames nothing more.
    assert write_viewer_names(adata, names, take_back=True).categories == {}


def test_applying_again_is_a_no_op_and_dry_run_false_applies_at_once(golden: CellucidSession) -> None:
    adata = golden_adata()
    report = apply_cellucid_session_to_anndata(adata, GOLDEN, dry_run=False)
    assert isinstance(report, ApplyReport) and report.applied
    again = apply_cellucid_session_to_anndata(adata, golden, dry_run=False)
    assert not again.applied and again.provenance is None
    assert {row.status for row in again.plan.rows} == {"unchanged", "not-applied"}
    assert len(history_applied(adata)) == 1
    # An R object holds every float as a double: the score and the Marker genes statistics
    # read back at that width hold the same values.
    adata.obs["score"] = adata.obs["score"].astype(np.float64)
    record = adata.uns["rank_genes_groups"]
    for name, item in list(record.items()):
        if isinstance(item, np.ndarray) and item.dtype.names:
            record[name] = item.astype([(field, "<f8" if item.dtype[field].kind == "f" else item.dtype[field]) for field in item.dtype.names])
    wide = apply_cellucid_session_to_anndata(adata, golden, dry_run=True)
    assert {row.name: row.status for row in wide.rows if row.name in ("score", "uns/rank_genes_groups")} == {
        "score": "unchanged", "uns/rank_genes_groups": "unchanged"}


@pytest.mark.parametrize(
    ("key", "text"),
    [
        # Of another version, which said "tracker"; a list of anything else; no list; no JSON; no text.
        ("history_applied", '[{"session_sha256": "a", "tracker": "t1"}]'),
        ("history_applied", '["s1"]'),
        ("history_applied", 7),
        ("computed", '{"not": "a list"}'),
        ("analyses", "not JSON"),
    ],
)
def test_a_record_this_version_cannot_read_is_refused_and_can_be_deleted(golden: CellucidSession, key: str, text: Any) -> None:
    adata = golden_adata()
    adata.uns["cellucid"] = {key: text}
    columns = list(adata.obs)
    with refused("object-record", cellucid.RoundTripError) as refusal:
        golden.apply(adata, dry_run=False)
    assert list(adata.obs) == columns, "nothing was written"
    # What the sentence says to do lets the apply through.
    advice = f"del adata.uns['cellucid']['{key}']"
    assert advice in str(refusal.value)
    exec(advice, {"adata": adata})
    assert golden.apply(adata, dry_run=False).applied


def test_keep_session_keeps_the_file_to_rebuild_the_history(golden: CellucidSession, tmp_path: Path) -> None:
    adata = golden_adata()
    report = golden.apply(adata, dry_run=False, keep_session=True)
    assert report.provenance is not None and report.provenance.session is not None
    rebuilt = tmp_path / "rebuilt.cellucid-session"
    rebuilt.write_bytes(base64.b64decode(report.provenance.session))
    assert rebuilt.read_bytes() == GOLDEN.read_bytes()
    assert read_session(rebuilt).history().steps["id"].tolist() == golden.history().steps["id"].tolist()
    # The record is JSON text, which .h5ad and Zarr hold as it is.
    path = tmp_path / "applied.h5ad"
    adata.write_h5ad(path)
    assert history_applied(ad.read_h5ad(path)) == history_applied(adata)


def test_keep_session_reads_the_file_when_the_plan_is_made(tmp_path: Path) -> None:
    """A plan made with keep_session holds the file's bytes: the file may go
    before the plan is applied (a viewer's session file is removed once
    planned), and a file changed since it was read is refused."""
    copy_path = tmp_path / "copy.cellucid-session"
    copy_path.write_bytes(GOLDEN.read_bytes())
    session = read_session(copy_path)
    plan = session.apply(golden_adata(), keep_session=True)
    copy_path.unlink()
    report = plan.apply()
    assert report.provenance is not None and report.provenance.session is not None
    assert base64.b64decode(report.provenance.session) == GOLDEN.read_bytes()
    changed = tmp_path / "changed.cellucid-session"
    changed.write_bytes(GOLDEN.read_bytes())
    later = read_session(changed)
    changed.write_bytes(GOLDEN.read_bytes() + b"\x00")
    with refused("apply-session-changed"):
        later.apply(golden_adata(), keep_session=True)
    # Without keep_session the file is not needed at all.
    assert later.apply(golden_adata()).apply().applied


def test_a_column_the_person_made_is_never_replaced(golden: CellucidSession) -> None:
    adata = golden_adata()
    adata.obs["score"] = np.arange(adata.n_obs, dtype=np.float64)
    plan = golden.apply(adata)
    row = next(row for row in plan.rows if row.name == "score")
    assert (row.status, row.note) == (
        "not-applied", 'The object already has an obs column "score" that Cellucid did not write; it is never replaced.'
    )
    report = plan.apply()
    assert report.applied and adata.obs["score"].tolist() == list(range(adata.n_obs))
    assert report.provenance is not None and "score" not in report.provenance.columns
    assert any(item.kind == "user-field" and item.name == "score" for item in report.provenance.skipped)


def test_an_earlier_applys_column_is_replaced_only_with_overwrite(tmp_path: Path) -> None:
    n = 6
    adata = _small(n)
    root = files.state()
    one = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    two = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [2, 3, 4])))
    path = files.session_file(
        tmp_path / "gate.cellucid-session", fingerprint_record=_fingerprint(n),
        histories=[{"id": "t1", "name": "History 1", "root": root, "steps": [{"set": {"highlights": one}}, {"set": {"highlights": two}}]}],
    )
    session = read_session(path)
    session.apply(adata, step="s1", dry_run=False)
    plan = session.apply(adata, step="s2")
    row = next(row for row in plan.rows if row.kind == "highlight")
    assert (row.status, row.note) == ("not-applied", 'An earlier apply (step s1) wrote "cellucid_highlight__QC__Gate" with other values; overwrite replaces it.')
    assert not plan.writes_anything
    replaced = session.apply(adata, step="s2", overwrite=True, dry_run=False)
    assert [row.status for row in replaced.plan.rows if row.kind == "highlight"] == ["replace"]
    assert adata.obs["cellucid_highlight__QC__Gate"].tolist() == [False, False, True, True, True, False]
    assert [record["step"] for record in history_applied(adata)] == ["s1", "s2"]


def test_a_plan_refuses_an_object_changed_since(golden: CellucidSession) -> None:
    adata = golden_adata()
    plan = golden.apply(adata)
    adata.obs["score"] = 1.0
    with refused("apply-object-changed"):
        plan.apply()
    assert "cellucid" not in adata.uns


def test_the_cells_must_be_the_sessions_in_its_order(golden: CellucidSession) -> None:
    adata = golden_adata()
    order = np.r_[1, 0, np.arange(2, adata.n_obs)]
    shuffled = adata[order].copy()
    with refused("apply-other-cell-order"):
        golden.apply(shuffled)
    # Other coordinates (an embedding computed again) are other cells too: the digest is over the stored values.
    moved = golden_adata()
    moved.obsm["X_umap"] = moved.obsm["X_umap"] + 1
    with refused("apply-other-cell-order"):
        golden.apply(moved)


def test_a_highlight_goes_to_the_cells_it_was_made_on_and_to_no_others(tmp_path: Path) -> None:
    n = 6
    gate = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    histories = [{"id": "t1", "name": "History 1", "root": files.state(), "steps": [{"set": {"highlights": gate}}]}]
    session = read_session(files.session_file(tmp_path / "gate.cellucid-session", fingerprint_record=_fingerprint(n), histories=histories))
    whole = _small(n)
    assert session.apply(whole, dry_run=False).applied
    assert whole.obs["cellucid_highlight__QC__Gate"].tolist() == [True, True, False, False, False, False]
    moved, unmapped = _small(n), _small(n)
    moved.obsm["X_umap"] = moved.obsm["X_umap"] * 2
    del unmapped.obsm["X_umap"]
    for other, code in (
        (_small(n)[2:].copy(), "apply-other-cell-count"),
        (_small(n)[[5, 1, 2, 3, 4, 0]].copy(), "apply-other-cell-order"),
        (moved, "apply-other-cell-order"),
        (unmapped, "apply-mapping-missing"),
    ):
        with refused(code):
            session.apply(other)
        assert "cellucid_highlight__QC__Gate" not in other.obs
    # A session that shows another map tells its cells by the one it names: without that one they cannot be confirmed.
    record = {**_fingerprint(n), "dataMapping": files.mapping(
        embeddings={"enabled": [{"key": "X_tsne", "columns": [0, 1]}], "defaults": {"1d": None, "2d": {"key": "X_tsne", "columns": [0, 1]}, "3d": None}},
    )}
    shown = read_session(files.session_file(tmp_path / "tsne.cellucid-session", fingerprint_record=record, histories=histories))
    whole.obsm["X_tsne"] = unmapped.obsm["X_tsne"] = np.zeros((n, 2), dtype=np.float32)
    assert shown.apply(whole).rows
    narrow = unmapped.copy()
    narrow.obsm["X_umap"] = _small(n).obsm["X_umap"][:, :1]
    for other in (unmapped, narrow):
        with refused("apply-cell-order-missing"):
            shown.apply(other)


def test_an_object_whose_cells_carry_other_labels_is_applied_to_and_said(golden: CellucidSession) -> None:
    adata = golden_adata()
    labels = adata.obs["cell_type"].astype(object)
    labels.iloc[:3] = "NK cell"
    adata.obs["cell_type"] = pd.Categorical(labels)
    with pytest.warns(UserWarning) as said:
        plan = golden.apply(adata)
    assert ['obs column "cell_type"' in str(warning.message) for warning in said] == [True]
    assert plan.rows
    # The same labels in another order of categories, one no cell carries among them, or as text, are the same values.
    same = golden_adata()
    column = same.obs["cell_type"]
    same.obs["cell_type"] = column.cat.set_categories(["Unseen", *reversed(column.cat.categories)])
    text = golden_adata()
    text.obs["cell_type"] = text.obs["cell_type"].astype(object)
    # A column of dates is none the viewer reads as the session's: nothing is said of it.
    dates = golden_adata()
    dates.obs["cell_type"] = pd.date_range("2026-01-01", periods=dates.n_obs)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for other in (same, text, dates):
            golden.apply(other)
        # Nor of categories an earlier apply gave the session's names.
        applied = golden_adata()
        assert golden.apply(applied, dry_run=False).applied
        assert golden.apply(applied).rows


def test_the_digest_of_a_column_is_the_web_apps() -> None:
    labels, numbers = EXPECTED["dataset"]["field_values"]
    positions = np.asarray(labels["positions"])
    for column in (pd.Series(labels["labels"], dtype=object), pd.Series(pd.Categorical(labels["labels"]))):
        assert field_digest(column, "category", positions) == labels["digest"]
    assert field_digest(pd.Series(numbers["numbers"], dtype=float), "continuous", positions) == numbers["digest"]
    # A file whose integers the viewer read as labels, and a column that is not of the kind it was.
    whole = pd.Series([1, 2, 1])
    assert field_digest(whole, "category") == field_digest(whole.astype(str), "category")
    assert field_digest(pd.Series(["a", "b"]), "continuous") is None


def test_the_cell_order_digest_over_the_obs_names_is_the_web_apps() -> None:
    # The shared vectors: each name's hash (an empty name, an ASCII barcode, tails of 1 to 3 bytes, a name
    # that is not ASCII), and the digest of every cell's name and of some cells' at their original positions.
    vectors = EXPECTED["dataset"]["name_hashes"]
    assert name_hashes([entry["name"] for entry in vectors]).tolist() == [entry["hash"] for entry in vectors]
    bases = [entry for entry in EXPECTED["dataset"]["cell_order"] if entry["basis"] == "names"]
    assert len(bases) == 2
    for entry in bases:
        assert cell_order_name_digest(entry["names"], np.asarray(entry["positions"])) == entry["digest"]


def test_a_session_saved_on_no_stored_embedding_checks_the_cells_by_their_obs_names(tmp_path: Path) -> None:
    n = 6
    gate = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    names = [f"cell_{i}" for i in range(n)]
    record = {
        **_fingerprint(n),
        "dataMapping": files.mapping(embeddings={"enabled": [], "defaults": {"1d": None, "2d": None, "3d": None}}),
        "cellOrder": {"embedding": None, "dimension": None, "digest": cell_order_name_digest(names)},
    }
    session = read_session(files.session_file(tmp_path / "names.cellucid-session", fingerprint_record=record,
                                              histories=[{"id": "t1", "name": "History 1", "root": files.state(), "steps": [{"set": {"highlights": gate}}]}]))
    assert session.apply(_small(n), dry_run=False).applied
    # Its cells in another order, or renamed since the file was read (obs_names_make_unique), are other cells.
    reordered = _small(n)[[1, 0, 2, 3, 4, 5]].copy()
    renamed = _small(n)
    renamed.obs_names = [f"{name}-1" for name in names]
    for other in (reordered, renamed):
        with refused("apply-other-cell-order"):
            session.apply(other)


def test_the_dataset_must_be_the_sessions(golden: CellucidSession) -> None:
    with refused("apply-other-cell-count"):
        golden.apply(golden_adata()[:599].copy())
    with refused("apply-other-gene-count"):
        golden.apply(golden_adata()[:, :-1].copy())
    with refused("apply-other-cell-order"):
        golden.apply(golden_adata()[::-1].copy())


def test_only_what_the_chosen_step_uses_is_required(golden: CellucidSession) -> None:
    adata = golden_adata()
    adata.obs = adata.obs.rename(columns={"cell_type": "kind"})
    # The bookmark colors by cell_type; the head colors by a gene.
    with refused("apply-field-missing"):
        golden.apply(adata, step="s5")
    head = golden.apply(adata)
    assert [row.status for row in head.rows if row.kind == "categories-renamed"] == ["not-applied"]
    assert next(row.note for row in head.rows if row.kind == "categories-renamed") == 'The object has no obs column "cell_type".'


def test_a_step_off_the_branch_named_is_refused(golden: CellucidSession) -> None:
    with refused("history-step-off-branch"):
        golden.apply(golden_adata(), branch="Clusters", step="s13")
    plan = golden.apply(golden_adata(), branch="Clusters", step="s2")
    assert (plan.branch, plan.step) == ("b2", "s2")


# =============================================================================
# Apply rules, one by one (synthesized files)
# =============================================================================


def _small(n: int = 6) -> ad.AnnData:
    obs = pd.DataFrame(
        {
            "cell_type": pd.Categorical(["B", "T", "T", "NK", "B", "T"][:n], categories=["B", "T", "NK"]),
            "leiden": pd.Categorical([str(i % 3) for i in range(n)]),
            "label": np.array([f"x{i % 2}" for i in range(n)], dtype=object),
            "count": np.arange(n, dtype=np.int64),
        },
        index=pd.Index([f"cell_{i}" for i in range(n)]),
    )
    adata = ad.AnnData(X=np.ones((n, 2), dtype=np.float32), obs=obs, var=pd.DataFrame(index=pd.Index(["G1", "G2"])))
    adata.obsm["X_umap"] = np.column_stack([np.arange(n), np.arange(n) * 2]).astype(np.float32)
    return adata


def _fingerprint(n: int = 6, kept: np.ndarray | None = None) -> dict[str, Any]:
    """The fingerprint of ``_small(n)`` (its cell-order digest over ``kept``, or every cell)."""
    values = _small(n).obsm["X_umap"]
    digest = cell_order_digest(values if kept is None else values[kept], kept)
    return files.fingerprint(cell_count=n if kept is None else int(kept.size), var_count=2, dataset_id="exact", digest=digest)


def _write(tmp_path: Path, *steps: dict[str, Any], root: dict[str, Any] | None = None, n: int = 6, **options: Any) -> Path:
    return files.session_file(
        tmp_path / "small.cellucid-session",
        fingerprint_record=_fingerprint(n),
        histories=[{"id": "t1", "name": "History 1", "root": root or files.state(), "steps": list(steps)}],
        **options,
    )


def test_labels_rename_columns_and_categories_in_place(tmp_path: Path) -> None:
    overlays = files.overlays(
        renamed_fields=[{"source": "obs", "key": "leiden", "name": "cluster"}, {"source": "obs", "key": "absent", "name": "x"},
                        {"source": "var", "key": "G1", "name": "Gene one"}],
        renamed_categories=[
            {"source": "obs", "field": "cell_type", "category": "B", "name": "B cell"},
            {"source": "obs", "field": "cell_type", "category": "NK", "name": "T"},
            {"source": "obs", "field": "label", "category": "x1", "name": "y"},
            {"source": "obs", "field": "count", "category": 1, "name": "one"},
            {"source": "obs", "field": "leiden", "category": 1, "name": "One"},
        ],
        deleted_fields=[{"source": "obs", "key": "label", "purged": False}],
    )
    overlays["categoryOrders"] = [{"source": "obs", "field": "cell_type", "categories": ["NK", "T", "B"]}, {"source": "obs", "field": "count", "categories": [1, 2]}]
    adata = _small()
    plan = read_session(_write(tmp_path, {"set": {"field-overlays": overlays}})).apply(adata)
    assert [(row.kind, row.name, row.column, list(row.from_), row.status, row.note) for row in plan.rows] == [
        ("column-renamed", "cluster", None, ["leiden"], "write", RENAMED_COLUMN_NOTE),
        ("column-renamed", "x", None, ["absent"], "not-applied", 'The object has no obs column "absent".'),
        ("column-renamed", "Gene one", None, ["G1"], "not-applied", "A gene's display name is recorded, never applied to the object."),
        ("categories-renamed", "B cell", "cell_type", ["B"], "write", None),
        ("categories-merged", "T", "cell_type", ["NK"], "write", None),
        ("categories-renamed", "y", "label", ["x1"], "write", None),
        ("categories-renamed", "one", "count", ["1"], "not-applied", 'The obs column "count" holds numbers, not categories.'),
        # leiden holds "1" (text): the session's number 1 names it, a category being named by its label's text.
        ("categories-renamed", "One", "cluster", ["1"], "write", None),
        ("categories-ordered", "cell_type", None, ["NK", "T", "B"], "not-applied", ORDER_NOTE),
        ("categories-ordered", "count", None, ["1", "2"], "not-applied", ORDER_NOTE),
        ("field-deleted", "label", None, [], "not-applied", "A deletion is recorded, never applied to the object: the column stays."),
    ]
    assert [row.cells for row in plan.rows if row.kind.startswith("categories-") and row.status == "write"] == [2, 1, 3, 2]
    plan.apply()
    assert list(adata.obs.columns) == ["cell_type", "cluster", "label", "count"]
    assert adata.obs["cluster"].tolist() == ["0", "One", "2", "0", "One", "2"]
    assert adata.obs["cell_type"].cat.categories.tolist() == ["B cell", "T"]
    assert adata.obs["cell_type"].tolist() == ["B cell", "T", "T", "T", "B cell", "T"]
    assert adata.obs["label"].tolist() == ["x0", "y", "x0", "y", "x0", "y"]


def test_a_column_is_found_under_the_name_it_has_and_a_new_name_has_no_space_around_it(tmp_path: Path) -> None:
    adata = _small()
    adata.obs = adata.obs.rename(columns={"cell_type": "Cell type "})
    overlays = files.overlays(
        renamed_fields=[{"source": "obs", "key": "Cell type ", "name": "Cell type"}],
        renamed_categories=[{"source": "obs", "field": "Cell type ", "category": "B", "name": "B cell"}],
        deleted_fields=[{"source": "obs", "key": " absent", "purged": False}],
    )
    session = _write(tmp_path, {"set": {"field-overlays": overlays}}, requires={"obs": ["Cell type "], "var": [" G1"]})
    plan = read_session(session).apply(adata)
    assert [(row.kind, row.name, list(row.from_), row.status) for row in plan.rows] == [
        ("column-renamed", "Cell type", ["Cell type "], "write"),
        ("categories-renamed", "B cell", ["B"], "write"),
        ("field-deleted", " absent", [], "not-applied"),
    ]
    plan.apply()
    assert list(adata.obs.columns) == ["Cell type", "leiden", "label", "count"]
    assert adata.obs["Cell type"].cat.categories.tolist() == ["B cell", "T", "NK"]
    given = files.overlays(renamed_fields=[{"source": "obs", "key": "leiden", "name": "cluster "}])
    with refused("apply-field-name-space", cellucid.RoundTripError):
        read_session(_write(tmp_path, {"set": {"field-overlays": given}})).apply(_small())


def test_labels_of_boolean_and_identifier_columns_are_the_viewers(tmp_path: Path) -> None:
    """A boolean column's categories are false and true, and an integer column
    holding identifiers past 2^53 has its exact decimal texts as categories,
    as the viewer reads them: a rename made in the viewer applies."""
    first = 2**60
    overlays = files.overlays(renamed_categories=[
        {"source": "obs", "field": "flag", "category": True, "name": "kept"},
        {"source": "obs", "field": "donor_id", "category": str(first + 1), "name": "donor B"},
        {"source": "obs", "field": "count", "category": 1, "name": "one"},
    ])
    adata = _small()
    adata.obs["flag"] = np.array([True, False, True, False, False, True])
    adata.obs["donor_id"] = np.array([first + i for i in range(6)], dtype=np.int64)
    plan = read_session(_write(tmp_path, {"set": {"field-overlays": overlays}})).apply(adata)
    assert [(row.kind, row.name, row.column, list(row.from_), row.status) for row in plan.rows] == [
        ("categories-renamed", "kept", "flag", ["true"], "write"),
        ("categories-renamed", "donor B", "donor_id", [str(first + 1)], "write"),
        # Integers all within 2^53 stay numbers.
        ("categories-renamed", "one", "count", ["1"], "not-applied"),
    ]
    assert [row.cells for row in plan.rows if row.status == "write"] == [3, 1]
    plan.apply()
    assert adata.obs["flag"].tolist() == ["kept", "false", "kept", "false", "false", "kept"]
    assert adata.obs["donor_id"].tolist() == [str(first), "donor B", *[str(first + i) for i in range(2, 6)]]


def test_swapped_column_names_rename_at_once(tmp_path: Path) -> None:
    overlays = files.overlays(renamed_fields=[
        {"source": "obs", "key": "leiden", "name": "label"}, {"source": "obs", "key": "label", "name": "leiden"},
        {"source": "obs", "key": "count", "name": "cell_type"},
    ])
    adata = _small()
    plan = read_session(_write(tmp_path, {"set": {"field-overlays": overlays}})).apply(adata, dry_run=False).plan
    assert [row.status for row in plan.rows] == ["write", "write", "not-applied"]
    assert adata.obs["label"].tolist() == _small().obs["leiden"].tolist()


def test_user_fields_apply_by_kind(tmp_path: Path) -> None:
    fields = files.overlays(user_fields=[
        files.user_category("user_cat_1", "annotation", ["a", "b"], [0, 1, 255, 0, 1, 0]),
        files.user_values("user_obs_value_1", "pushed", [0.5, math.nan, 2.0], cells_of=[0, 2, 4]),
        # Its sourceIndex is its place in the viewer's list of the cells' fields, the continuous columns first:
        # count, the one, is 0 there and the fourth column of obs; the copy names its source by key.
        files.user_copy("user_obs_value_2", "copy of count", "obs", "count", source_index=0),
        files.user_category("user_cat_2", "deleted one", ["c"], [0] * 6, deleted=True),
    ])
    # The order its categories are listed in: said, and the column's own kept.
    fields["userFields"][0]["order"] = ["b", "a"]
    # Columns a person's table made say what it said of each category; they are written as any other.
    for field, values in zip(fields["userFields"], ([["0", "a"], ["1", "b"]], [["0", 0.5], ["1", 2]]), strict=False):
        field["operation"] = {"type": "table-column", "sources": [{"source": "obs", "key": "leiden"}], "from": "patients.csv, Patient", "values": values}
    adata = _small()
    plan = read_session(_write(tmp_path, {"set": {"field-overlays": fields}})).apply(adata)
    assert [(row.kind, row.name, row.cells, row.status, row.note) for row in plan.rows] == [
        ("categories-ordered", "annotation", None, "not-applied", ORDER_NOTE),
        ("user-field", "annotation", 5, "write", None),
        ("user-field", "pushed", 2, "write", None),
        ("user-field", "copy of count", 6, "write", None),
        ("user-field", "deleted one", None, "not-applied", "Deleted in the session."),
    ]
    plan.apply()
    assert adata.obs["annotation"].astype(object).where(adata.obs["annotation"].notna(), None).tolist() == ["a", "b", None, "a", "b", "a"]
    assert adata.obs["annotation"].cat.categories.tolist() == ["a", "b"]
    unordered = files.overlays(user_fields=[{key: value for key, value in fields["userFields"][0].items() if key != "order"}])
    ordered = {**fields, "userFields": fields["userFields"][:1], "categoryOrders": [{"source": "obs", "field": "leiden", "categories": ["1", "0"]}]}
    assert _describe_field_overlays(unordered, ordered) == ["leiden: order of the categories changed", "annotation: order of the categories changed"]
    assert _describe_field_overlays(ordered, unordered) == ["leiden: categories in their default order", "annotation: categories in their default order"]
    twice = {**ordered, "categoryOrders": [{"source": "obs", "field": "leiden", "categories": ["1", "1"]}]}
    with refused("apply-value-twice"):
        read_session(_write(tmp_path, {"set": {"field-overlays": twice}})).apply(_small())
    assert adata.obs["pushed"].dtype == np.float32
    assert np.isnan(adata.obs["pushed"].to_numpy()[[1, 2, 3, 5]]).all()
    assert adata.obs["copy of count"].tolist() == [0, 1, 2, 3, 4, 5]
    assert "deleted one" not in adata.obs


def test_an_obsm_column_is_a_field_of_the_object_and_a_copy_of_one_reads_it(tmp_path: Path) -> None:
    # The viewer offers each column of an obsm element as a field: X_pca[2] (from 0) and fates[Beta] (by name).
    def with_obsm(adata: ad.AnnData, width: int = 3) -> ad.AnnData:
        adata.obsm["X_pca"] = np.arange(6 * width, dtype=np.float32).reshape(6, width)
        adata.obsm["fates"] = pd.DataFrame({"Alpha": np.linspace(0, 1, 6), "Beta": np.linspace(1, 0, 6)}, index=adata.obs_names)
        return adata

    # A copy names its source by key; its sourceIndex is its place in the viewer's field list, which no object holds.
    copied = files.overlays(user_fields=[files.user_copy("user_obs_value_1", "beta", "obs", "fates[Beta]", source_index=99)])
    step = {"set": {"active-field": {"views": [{"source": "obs", "key": "X_pca[2]"}]}, "field-overlays": copied}}
    session = read_session(_write(tmp_path, step, root=files.state(active_field={"views": [None]})))
    adata = with_obsm(_small())
    plan = session.apply(adata)
    assert list(plan.requires.obs) == ["X_pca[2]"]
    assert [(row.kind, row.name, row.status) for row in plan.rows if row.kind == "user-field"] == [("user-field", "beta", "write")]
    plan.apply()
    # As the viewer holds the column it copies: float64 numbers as float32 (``data/continuous-values.js``).
    assert adata.obs["beta"].dtype == np.float32
    assert adata.obs["beta"].tolist() == np.linspace(1, 0, 6).astype(np.float32).tolist()
    # Nothing is written for the obsm columns themselves: no obs column duplicates one.
    assert "X_pca[2]" not in adata.obs and "fates[Beta]" not in adata.obs
    # An object without the column is refused, naming it.
    with refused("apply-field-missing"):
        session.apply(with_obsm(_small(), width=2))


@pytest.mark.core
def test_a_copy_is_written_in_the_type_the_viewer_holds_the_field_it_copies(tmp_path: Path) -> None:
    """A continuous field holds float32, or float64 for an integer type wider than 16 bits, which float32 cannot hold
    exactly (``data/continuous-values.js``); a person's copy is the field it copies, so it is written in that type
    whatever it copies: a column of obs (a pandas nullable integer by its own type, a missing value NaN), a column of
    an obsm array or data frame, a gene (read as float32 whatever the matrix stores)."""
    adata = _small()
    big = 2**24 + 1
    adata.obs["wide"] = np.array([big, 1, 2, 3, 4, 5], dtype=np.int64)
    adata.obs["narrow"] = np.arange(6, dtype=np.int16)
    adata.obs["floats"] = np.full(6, 0.1, dtype=np.float64)
    adata.obs["nullable"] = pd.array([big, None, 2, 3, 4, 5], dtype="Int32")
    adata.obsm["X_pca"] = np.full((6, 2), 0.1, dtype=np.float64)
    adata.obsm["fates"] = pd.DataFrame({"Beta": np.full(6, 0.1), "Count": np.full(6, big, dtype=np.uint32)}, index=adata.obs_names)
    adata.X = np.full((6, 2), 0.1, dtype=np.float64)
    want = {
        "wide": (np.float64, [big, 1, 2, 3, 4, 5]), "narrow": (np.float32, list(range(6))),
        "floats": (np.float32, [np.float32(0.1)] * 6), "nullable": (np.float64, [big, math.nan, 2, 3, 4, 5]),
        "X_pca[1]": (np.float32, [np.float32(0.1)] * 6), "fates[Beta]": (np.float32, [np.float32(0.1)] * 6),
        "fates[Count]": (np.float64, [big] * 6), "G2": (np.float32, [np.float32(0.1)] * 6),
    }
    copies = [
        files.user_copy(f"user_obs_value_{at}", f"{key} (copy)", "var" if key == "G2" else "obs", key) for at, key in enumerate(want)
    ]
    session = read_session(_write(tmp_path, {"set": {"field-overlays": files.overlays(user_fields=copies)}}))
    session.apply(adata, dry_run=False)
    for key, (dtype, values) in want.items():
        column = adata.obs[f"{key} (copy)"]
        assert column.dtype == dtype, key
        np.testing.assert_array_equal(column.to_numpy(), np.asarray(values, dtype=dtype), err_msg=key)


def test_a_user_category_fields_palette_is_read_and_checked(tmp_path: Path) -> None:
    # The colors a field made from highlight pages opens with (its pages'), one
    # #rrggbb a category, or null.
    made = {**files.user_category("user_cat_1", "annotation", ["a", "b"], [0, 1, 255, 0, 1, 0]),
            "palette": ["#dc2626", "#16a34a"]}
    plan = read_session(_write(tmp_path, {"set": {"field-overlays": files.overlays(user_fields=[made])}})).apply(_small())
    assert [row.status for row in plan.rows] == ["write"]
    for palette in (["#dc2626"], ["#DC2626", "#16a34a"], ["red", "#16a34a"], "#dc2626"):
        bad = {**made, "palette": palette}
        with refused("apply-value-color"):
            read_session(_write(tmp_path, {"set": {"field-overlays": files.overlays(user_fields=[bad])}})).apply(_small())
    # The digests the viewer tells an out-of-date result by: one a category, and one of the cells of none.
    for groups in (["0"], ["0", "1", 2], "012"):
        with refused("apply-value-list"):
            read_session(_write(tmp_path, {"set": {"field-overlays": files.overlays(user_fields=[{**made, "groups": groups}])}})).apply(_small())


def test_a_field_of_the_intersections_of_41_pages_applies(tmp_path: Path) -> None:
    # Each intersection combines any number of pages; the session keys
    # its label by its pages' positions ("0+1+...+40"), a record of labels;
    # the column is its codes.
    pages = [{"pageId": f"page_{p}", "label": f"P{p}"} for p in range(41)]
    every = "+".join(str(p) for p in range(41))
    categories = [f"P{p}" for p in range(41)] + ["First two", "Every page"]
    for labels in ({"0+1": "First two", every: "Every page"},):
        made = {**files.user_category("user_cat_1", "pages", categories, [42, 41, 0, 1, 2, 40]),
                "sourcePages": pages, "overlapStrategy": "intersections", "intersectionLabels": labels}
        adata = _small()
        plan = read_session(_write(tmp_path, {"set": {"field-overlays": files.overlays(user_fields=[made])}})).apply(adata)
        assert [row.status for row in plan.rows] == ["write"]
        plan.apply()
        assert adata.obs["pages"].tolist() == ["Every page", "First two", "P0", "P1", "P2", "P40"]


def test_a_written_columns_colors_are_the_ones_it_is_shown_in(tmp_path: Path) -> None:
    # A field's palette goes with its column as Scanpy keeps colors,
    # uns['<key>_colors'], one a category in the column's order -- every
    # category, a used or not. A field without a palette opens in
    # Cellucid's own category colors, and is written with them; a
    # column of no categories (a highlight) takes no colors: those under its
    # name described another column.
    made = {**files.user_category("user_cat_1", "annotation", ["a", "b", "unused"], [0, 1, 255, 0, 1, 0]),
            "palette": ["#dc2626", "#16a34a", "#2563eb"]}
    plain = files.user_category("user_cat_2", "plain", ["x"], [0] * 6)
    groups = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    path = _write(tmp_path, {"set": {"field-overlays": files.overlays(user_fields=[made, plain]), "highlights": groups}})
    adata = _small()
    adata.uns["plain_colors"] = ["#000000", "#111111", "#222222"]
    adata.uns["cellucid_highlight__QC__Gate_colors"] = np.array(["#000000"], dtype=object)
    adata.uns["cell_type_colors"] = ["#aaaaaa", "#bbbbbb", "#cccccc"]
    plan = read_session(path).apply(adata)
    assert "annotation_colors" not in adata.uns and "plain_colors" in adata.uns  # a dry run writes nothing
    plan.apply()
    assert adata.obs["annotation"].cat.categories.tolist() == ["a", "b", "unused"]
    assert adata.uns["annotation_colors"] == ["#dc2626", "#16a34a", "#2563eb"]
    assert adata.uns["plain_colors"] == ["#ff9900"]
    assert "cellucid_highlight__QC__Gate_colors" not in adata.uns
    assert adata.uns["cell_type_colors"] == ["#aaaaaa", "#bbbbbb", "#cccccc"]  # a column left as it is keeps its colors
    # Applied again: unchanged, colors as they are.
    adata.uns["annotation_colors"] = ["#dc2626", "#16a34a", "#000000"]
    assert not read_session(path).apply(adata, dry_run=False).applied
    assert adata.uns["annotation_colors"] == ["#dc2626", "#16a34a", "#000000"]
    # Replaced (overwrite): the new palette replaces the colors.
    other = {**made, "codes": {"cells": None, "values": files.typed("Uint8Array", [1] * 6)}, "palette": ["#111111", "#222222", "#333333"]}
    again = _write(tmp_path, {"set": {"field-overlays": files.overlays(user_fields=[other, plain]), "highlights": groups}})
    report = read_session(again).apply(adata, dry_run=False, overwrite=True)
    assert [row.status for row in report.plan.rows if row.name == "annotation"] == ["replace"]
    assert adata.uns["annotation_colors"] == ["#111111", "#222222", "#333333"]


def test_colors_follow_a_renamed_column_and_merged_categories(tmp_path: Path) -> None:
    overlays = files.overlays(
        renamed_fields=[{"source": "obs", "key": "leiden", "name": "cluster"}, {"source": "obs", "key": "count", "name": "number"}],
        renamed_categories=[
            # B merges into T, in B's place: the category keeps B's color.
            {"source": "obs", "field": "cell_type", "category": "B", "name": "T"},
            {"source": "obs", "field": "label", "category": "x1", "name": "y"},
        ],
    )
    adata = _small()
    adata.uns["cell_type_colors"] = np.array(["#aa0000", "#00aa00", "#0000aa"], dtype=object)
    adata.uns["leiden_colors"] = ["#111111", "#222222", "#333333"]
    adata.uns["cluster_colors"] = ["#999999"]  # stale: no column of that name
    adata.uns["count_colors"] = np.zeros((2, 4))  # not Scanpy's form: not carried
    adata.uns["label_colors"] = ["#444444", "#555555"]
    read_session(_write(tmp_path, {"set": {"field-overlays": overlays}})).apply(adata, dry_run=False)
    assert adata.obs["cell_type"].cat.categories.tolist() == ["T", "NK"]
    assert adata.uns["cell_type_colors"] == ["#aa0000", "#0000aa"]
    assert adata.uns["cluster_colors"] == ["#111111", "#222222", "#333333"]
    assert "leiden_colors" not in adata.uns
    assert "count_colors" not in adata.uns and "number_colors" not in adata.uns
    # A text column relabeled: Scanpy colors it by its sorted labels, which the rename reorders.
    assert "label_colors" not in adata.uns


def test_merged_categories_drop_colors_that_did_not_cover_them(tmp_path: Path) -> None:
    overlays = files.overlays(renamed_categories=[
        {"source": "obs", "field": "cell_type", "category": "NK", "name": "T"},
        {"source": "obs", "field": "leiden", "category": "0", "name": "zero"},
    ])
    adata = _small()
    adata.uns["cell_type_colors"] = ["#aa0000", "#00aa00"]  # fewer than its 3 categories: Scanpy draws its own
    adata.uns["leiden_colors"] = ["#111111"]  # a rename alone: left as it is
    read_session(_write(tmp_path, {"set": {"field-overlays": overlays}})).apply(adata, dry_run=False)
    assert adata.obs["cell_type"].cat.categories.tolist() == ["B", "T"]
    assert "cell_type_colors" not in adata.uns
    assert adata.uns["leiden_colors"] == ["#111111"]


def _recolor(field_id: str, *pairs: tuple[Any, str]) -> dict[str, Any]:
    """One field's entry of a view's colors: its categories recolored."""
    return {"field": {"source": "obs", "user": field_id}, "colors": [{"category": c, "color": h} for c, h in pairs]}


def _views(focus: int, count: int) -> dict[str, Any]:
    view = {"embedding": {"key": "X_umap", "columns": [0, 1]}, "followsDefault": True, "centroids": {"points": False, "labels": False}}
    return {"layout": "grid", "focus": focus, "liveHidden": False, "camerasLinked": True, "views": [view] * count}


def test_a_fields_colors_are_the_ones_the_view_in_focus_shows(tmp_path: Path) -> None:
    """The colors a person or an agent gave a field's categories reach
    uns['<key>_colors']: in the view in focus at the step, each
    category recolored there, the rest in the colors it opens with -- its
    palette, else Cellucid's own colors by position. Another view's colors
    stay how the data was shown."""
    stage = files.user_category("user_cat_1", "stage", ["early", "mid", "late"], [0, 1, 2, 0, 1, 2])
    fate = {**files.user_category("user_cat_2", "fate", ["a", "b"], [0, 1, 0, 1, 0, 1]), "palette": ["#dc2626", "#16a34a"]}
    live = [_recolor("user_cat_1", ("early", "#111111"))]
    kept = [
        {"field": {"source": "obs", "key": "cell_type"}, "colors": [{"category": "B", "color": "#000000"}]},
        _recolor("user_cat_1", ("late", "#008080"), ("early", "#808080"), ("absent", "#ffffff")),
        _recolor("user_cat_2", ("b", "#ffd700")),
    ]
    made = {"set": {"field-overlays": files.overlays(user_fields=[stage, fate])}}
    root = files.state(colors={"views": [[], []]}, views=_views(0, 2))

    def applied(focus: int) -> tuple[ad.AnnData, ApplyReport]:
        path = _write(tmp_path, made, {"set": {"colors": {"views": [live, kept]}, "views": _views(focus, 2)}}, root=root)
        adata = _small()
        return adata, read_session(path).apply(adata, dry_run=False)

    adata, report = applied(1)
    assert adata.uns["stage_colors"] == ["#808080", "#0077c8", "#008080"]
    assert adata.uns["fate_colors"] == ["#dc2626", "#ffd700"]
    # The dataset column recolored in the view in focus.
    assert adata.uns["cell_type_colors"] == ["#000000", "#0077c8", "#ad50e0"]
    column_row, colors_row = [row for row in report.plan.rows if row.domain == "colors"]
    assert (column_row.kind, column_row.name, column_row.status) == ("column-colors", "cell_type", "write")
    assert (colors_row.status, colors_row.note) == ("not-applied", COLORS_NOTE)
    assert next(row.note for row in report.plan.rows if row.domain == "views") == PRESENTATION_NOTE
    adata, _ = applied(0)
    assert adata.uns["stage_colors"] == ["#111111", "#0077c8", "#ad50e0"]
    assert adata.uns["fate_colors"] == ["#dc2626", "#16a34a"]
    assert "cell_type_colors" not in adata.uns  # recolored in another view only
    # The colors at the step before (none recolored): the colors the fields open with.
    path = _write(tmp_path, made, {"set": {"colors": {"views": [live, kept]}, "views": _views(1, 2)}}, root=root)
    adata = _small()
    read_session(path).apply(adata, step="s1", dry_run=False)
    assert adata.uns["stage_colors"] == ["#ff9900", "#0077c8", "#ad50e0"]
    # At the head: the columns are unchanged (their colors as they are); the
    # dataset column recolored there takes its colors, once.
    report = read_session(path).apply(adata, dry_run=False)
    assert [(row.kind, row.status) for row in report.plan.rows if row.domain == "colors"] == [
        ("column-colors", "write"), ("presentation", "not-applied")]
    assert adata.uns["stage_colors"] == ["#ff9900", "#0077c8", "#ad50e0"]
    report = read_session(path).apply(adata, dry_run=False)
    assert not report.applied
    assert [row.status for row in report.plan.rows if row.domain == "colors"] == ["unchanged", "not-applied"]
    assert next(row.note for row in report.plan.rows if row.domain == "colors" and row.kind == "presentation") == COLORS_NOTE


def _dataset_recolor(key: str, *pairs: tuple[Any, str]) -> dict[str, Any]:
    """A dataset column's entry of a view's colors: its categories recolored."""
    return {"field": {"source": "obs", "key": key}, "colors": [{"category": c, "color": h} for c, h in pairs]}


def test_a_recolored_dataset_column_is_written_with_the_colors_it_is_shown_in(tmp_path: Path) -> None:
    """A column that came with the dataset, recolored in the view in focus,
    takes the colors it is shown in: the categories recolored, the
    rest in the colors it opens with -- Scanpy's colors for it, as drawn
    (#rgb widened, alpha dropped), else Cellucid's own by position. Applied
    again: unchanged. A column it cannot be written to says why (a column
    the object lacks is refused before, as every field the state uses)."""
    recolors = [
        _dataset_recolor("cell_type", ("T", "#123456")),
        _dataset_recolor("leiden", ("1", "#00ff00")),
        _dataset_recolor("label", ("x0", "#ffffff")),
        _dataset_recolor("count", ("absent", "#ffffff")),
    ]
    path = _write(tmp_path, {"set": {"colors": {"views": [recolors]}, "views": _views(0, 1)}},
                  root=files.state(colors={"views": [[]]}, views=_views(0, 1)))
    adata = _small()
    adata.uns["cell_type_colors"] = np.array(["#AA0000", "#0a0", "#0000aaff"], dtype=object)
    adata.uns["leiden_colors"] = ["#111111"]  # fewer than its 3 categories: the viewer opens it in Cellucid's colors
    plan = read_session(path).apply(adata)
    rows = [(row.kind, row.name, row.status, row.note) for row in plan.rows if row.domain == "colors"]
    assert rows == [
        ("column-colors", "cell_type", "write", None),
        ("column-colors", "leiden", "write", None),
        ("column-colors", "label", "not-applied", 'The obs column "label" is not categorical; Scanpy keeps colors for a categorical column only.'),
        ("column-colors", "count", "not-applied", 'The obs column "count" is not categorical; Scanpy keeps colors for a categorical column only.'),
        ("presentation", "Colors", "not-applied", COLORS_NOTE),
    ]
    assert list(adata.uns["cell_type_colors"]) == ["#AA0000", "#0a0", "#0000aaff"]  # a dry run writes nothing
    report = plan.apply()
    assert report.applied and report.provenance is not None
    assert adata.uns["cell_type_colors"] == ["#aa0000", "#123456", "#0000aa"]
    assert adata.uns["leiden_colors"] == ["#ff9900", "#00ff00", "#ad50e0"]
    assert "label_colors" not in adata.uns
    assert [entry.name for entry in report.provenance.skipped if entry.kind == "column-colors"] == ["label", "count"]
    again = read_session(path).apply(adata, dry_run=False)
    assert not again.applied
    assert [row.status for row in again.plan.rows if row.kind == "column-colors"] == [
        "unchanged", "unchanged", "not-applied", "not-applied"]


def test_a_recolored_dataset_column_renamed_in_the_session_takes_its_colors_by_its_new_labels(tmp_path: Path) -> None:
    """The colors value names a dataset column by the key the dataset gives it
    and its categories by the labels shown at the step: the column renamed
    and a category relabeled by the same apply are written under the new
    names, the colors in the column's order; a label the column lacks is
    said, the others written."""
    overlays = files.overlays(
        renamed_fields=[{"source": "obs", "key": "cell_type", "name": "kind"}],
        renamed_categories=[{"source": "obs", "field": "cell_type", "category": "B", "name": "Bcell"}],
    )
    recolors = [_dataset_recolor("cell_type", ("Bcell", "#101010"), ("ghost", "#202020"))]
    path = _write(tmp_path, {"set": {"field-overlays": overlays, "colors": {"views": [recolors]}, "views": _views(0, 1)}},
                  root=files.state(colors={"views": [[]]}, views=_views(0, 1)))
    adata = _small()
    adata.uns["cell_type_colors"] = ["#aa0000", "#00aa00", "#0000aa"]
    report = read_session(path).apply(adata, dry_run=False)
    assert adata.obs["kind"].cat.categories.tolist() == ["Bcell", "T", "NK"]
    assert adata.uns["kind_colors"] == ["#101010", "#00aa00", "#0000aa"]
    assert "cell_type_colors" not in adata.uns
    (row,) = [row for row in report.plan.rows if row.kind == "column-colors"]
    assert (row.name, row.status, row.note) == (
        "kind", "write", 'Not written: the color of "ghost", which the obs column "kind" does not have.')
    # Only labels the column lacks: nothing to write.
    only = [_dataset_recolor("leiden", ("9", "#202020"), ("8", "#303030"))]
    path = _write(tmp_path, {"set": {"colors": {"views": [only]}, "views": _views(0, 1)}},
                  root=files.state(colors={"views": [[]]}, views=_views(0, 1)))
    plan = read_session(path).apply(_small())
    (row,) = [row for row in plan.rows if row.kind == "column-colors"]
    assert (row.status, row.note) == (
        "not-applied", 'Not written: the colors of "9", "8", which the obs column "leiden" does not have.')


def test_colors_the_session_holds_are_checked(tmp_path: Path) -> None:
    stage = files.user_category("user_cat_1", "stage", ["early"], [0] * 6)
    made = {"set": {"field-overlays": files.overlays(user_fields=[stage])}}
    for value, views, code in (
        ({"views": [[_recolor("user_cat_1", ("early", "#FFFFFF"))]]}, None, "copy-colors-value"),
        ({"views": [[{"field": {"source": "obs", "user": ""}}]]}, None, "copy-colors-field-unnamed"),
        ({"views": [[]]}, _views(1, 2), "copy-colors-focus-outside"),
        ({"views": [[]]}, {**_views(0, 1), "focus": -1}, "copy-views-focus"),
    ):
        changes: dict[str, Any] = {"colors": value} if views is None else {"colors": value, "views": views}
        path = _write(tmp_path, made, {"set": changes}, root=files.state(colors={"views": [[]]}, views=_views(0, 1)))
        with refused(code):
            read_session(path).apply(_small())


def test_a_session_applies_to_its_dataset_whatever_id_it_was_saved_under(tmp_path: Path) -> None:
    """A dataset has as many ids as ways to open it (dataset_id=, a file's
    name, its address): the cells and genes say that it is the session's."""
    record = files.fingerprint(cell_count=6, var_count=2, dataset_id="pancreas-notebook",
                               digest=_fingerprint()["cellOrder"]["digest"])
    gate = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    path = files.session_file(
        tmp_path / "shown.cellucid-session", fingerprint_record=record,
        histories=[{"id": "t1", "name": "History 1", "root": files.state(), "steps": [{"set": {"highlights": gate}}]}],
    )
    adata = _small()
    adata.uns["cellucid"] = {"id": "pancreas"}
    report = read_session(path).apply(adata, dry_run=False)
    assert report.applied and adata.obs["cellucid_highlight__QC__Gate"].tolist() == [True, True, False, False, False, False]
    pulled = _small()
    pulled.uns["cellucid"] = {"id": "pancreas"}
    assert list(cellucid.pull(pulled, path).columns) == ["cellucid_highlight__QC__Gate"]


def test_a_pull_of_a_session_file_writes_a_fields_palette_under_its_column(tmp_path: Path) -> None:
    made = {**files.user_category("user_cat_1", "annotation", ["a", "b"], [0, 1, 255, 0, 1, 0]), "palette": ["#dc2626", "#16a34a"]}
    path = _write(tmp_path, {"set": {"field-overlays": files.overlays(user_fields=[made])}})
    adata = _small()
    adata.uns["field__annotation_colors"] = ["#000000"]
    summary = cellucid.pull(adata, path, field_prefix="field__")
    assert list(summary.columns) == ["field__annotation"]
    assert adata.uns["field__annotation_colors"] == ["#dc2626", "#16a34a"]
    # Written beside a column of that name (on_conflict="suffix"): under the name written.
    adata = _small()
    adata.obs["annotation"] = 1.0
    adata.uns["annotation_colors"] = ["#000000"]
    summary = cellucid.pull(adata, path, on_conflict="suffix")
    (written,) = summary.columns
    assert written != "annotation"
    assert adata.uns[f"{written}_colors"] == ["#dc2626", "#16a34a"]
    assert adata.uns["annotation_colors"] == ["#000000"]


def test_highlight_groups_of_every_page_are_named_by_page_and_label(tmp_path: Path) -> None:
    groups = files.highlights(
        files.page("page_1", "QC / pass", files.group("highlight_1", "Gate", [0, 1]), files.group("highlight_2", "Gate!", [2])),
        files.page("page_2", "Types", files.group("highlight_3", "cell_type: T", [1, 2, 5], kind="category",
                                                   field={"source": "obs", "key": "cell_type"}, category="T")),
    )
    adata = _small()
    plan = read_session(_write(tmp_path, {"set": {"highlights": groups}})).apply(adata, dry_run=False).plan
    assert [(row.name, row.cells) for row in plan.rows if row.kind == "highlight"] == [
        ("cellucid_highlight__QC_pass__Gate", 2),
        ("cellucid_highlight__QC_pass__Gate_2", 1),
        ("cellucid_highlight__Types__cell_type_T", 3),
    ]
    assert adata.obs["cellucid_highlight__QC_pass__Gate"].dtype == bool
    assert {"obs": list(plan.requires.obs), "var": list(plan.requires.var)} == {"obs": ["cell_type"], "var": []}


def test_a_subsample_knows_only_its_cells(tmp_path: Path) -> None:
    n = 6
    record, kept = files.subsample_record(n, 4, seed=3)
    groups = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [int(kept[0])])))
    path = files.session_file(
        tmp_path / "subsample.cellucid-session",
        fingerprint_record=_fingerprint(n, kept=np.asarray(kept, dtype=np.int64)),
        histories=[{"id": "t1", "name": "History 1", "root": files.state(), "steps": [{"set": {"highlights": groups}}]}],
        cells_record=record,
    )
    adata = _small(n)
    session = read_session(path)
    assert session.cells is not None and session.cells["kept"].tolist() == kept.tolist()
    session.apply(adata, dry_run=False)
    column = adata.obs["cellucid_highlight__QC__Gate"]
    assert str(column.dtype) == "boolean"
    unknown = sorted(set(range(n)) - set(kept.tolist()))
    assert column.isna().to_numpy()[unknown].all() and not column.isna().to_numpy()[kept].any()
    with refused("apply-other-cell-count"):
        session.apply(_small(5))


def test_gene_sets_are_written_once_and_never_over_the_persons(tmp_path: Path) -> None:
    sets = {"sets": [{"name": "Markers", "description": "d", "genes": ["G1"]}, {"name": "Mine", "description": "", "genes": ["G2"]}]}
    adata = _small()
    adata.uns["cellucid"] = {"gene_sets": {"Mine": {"genes": ["G1", "G2"], "description": "", "origin": "user"}}}
    plan = read_session(_write(tmp_path, {"set": {"gene-sets": sets}})).apply(adata, dry_run=False).plan
    assert [(row.name, row.status, row.note) for row in plan.rows] == [
        ("Markers", "write", None),
        ("Mine", "not-applied", 'The object already has a gene set "Mine" that no session wrote; it is never replaced.'),
    ]
    assert adata.uns["cellucid"]["gene_sets"]["Mine"]["genes"] == ["G1", "G2"]
    assert adata.uns["cellucid"]["gene_sets"]["Markers"]["origin"] == "session"


#: The golden head's gene set's var column.
T_CELL_MARKERS = "cellucid_gene_set__T_cell_markers"


def test_a_gene_sets_var_column_is_replaced_in_place_only_with_overwrite(golden: CellucidSession) -> None:
    # An earlier apply wrote the set with other genes, and its column after another var column.
    adata = golden_adata()
    adata.var["highly_variable"] = True
    golden.apply(adata, dry_run=False)
    assert list(adata.var.columns) == ["gene_ids", "highly_variable", T_CELL_MARKERS]
    adata.uns["cellucid"]["gene_sets"]["T cell markers"]["genes"] = ["LYZ"]
    lyz = (adata.var_names == "LYZ").tolist()
    adata.var[T_CELL_MARKERS] = lyz
    kept = golden.apply(adata, dry_run=False)
    assert [row.status for row in kept.plan.rows if row.kind == "gene-set"] == ["not-applied"]
    assert not kept.applied and adata.var[T_CELL_MARKERS].tolist() == lyz
    replaced = golden.apply(adata, overwrite=True, dry_run=False)
    assert [row.status for row in replaced.plan.rows if row.kind == "gene-set"] == ["replace"]
    assert adata.var_names[adata.var[T_CELL_MARKERS].to_numpy()].tolist() == ["CD3E", "NKG7"]
    assert adata.var[T_CELL_MARKERS].dtype == bool
    assert list(adata.var.columns) == ["gene_ids", "highly_variable", T_CELL_MARKERS], "replaced in its place"
    # The provenance's columns stay obs columns.
    assert replaced.provenance is not None and T_CELL_MARKERS not in replaced.provenance.columns


def test_a_var_column_the_dataset_holds_beside_no_applied_set_is_its_own(golden: CellucidSession) -> None:
    adata = golden_adata()
    adata.var[T_CELL_MARKERS] = np.zeros(adata.n_vars, dtype=bool)
    plan = golden.apply(adata)
    assert [row.status for row in plan.rows if row.kind == "gene-set"] == ["write"]
    message = f'The gene set "T cell markers" has no var column: the var column "{T_CELL_MARKERS}" is the dataset\'s own.'
    with pytest.warns(UserWarning, match=re.escape(message)):
        plan.apply()
    assert adata.var[T_CELL_MARKERS].tolist() == [False] * adata.n_vars
    assert adata.uns["cellucid"]["gene_sets"]["T cell markers"]["genes"] == ["CD3E", "NKG7"]


def _gene_set_session(tmp_path: Path, genes: list[str], *, data_mapping: dict[str, Any] | None = None, var_count: int = 2) -> Path:
    mapping = files.mapping() if data_mapping is None else data_mapping
    record = files.fingerprint(cell_count=6, var_count=var_count, dataset_id="exact", digest=_fingerprint()["cellOrder"]["digest"],
                               data_mapping=mapping)
    sets = {"sets": [{"name": "Markers", "description": "", "genes": genes}]}
    return files.session_file(
        tmp_path / "sets.cellucid-session", fingerprint_record=record,
        histories=[{"id": "t1", "name": "History 1", "root": files.state(mapping=mapping), "steps": [{"set": {"gene-sets": sets}}]}],
    )


def test_a_mapping_that_reads_no_expression_keeps_the_gene_sets_in_uns_only(tmp_path: Path) -> None:
    adata = _small()
    path = _gene_set_session(tmp_path, ["G1"], data_mapping=files.mapping(expression=None), var_count=0)
    with pytest.warns(UserWarning, match=re.escape(GENE_SETS_UNS_ONLY_NOTE)):
        report = read_session(path).apply(adata, dry_run=False)
    assert [row.status for row in report.plan.rows] == ["write"]
    assert adata.uns["cellucid"]["gene_sets"]["Markers"]["genes"] == ["G1"]
    assert list(adata.var.columns) == []


def _with_raw(adata: ad.AnnData) -> ad.AnnData:
    """``adata`` with a raw matrix of three genes: ``var``'s two and ``R1`` between them."""
    adata.raw = ad.AnnData(X=np.ones((adata.n_obs, 3), dtype=np.float32), obs=adata.obs[[]], var=pd.DataFrame(index=["G1", "R1", "G2"]))
    return adata


def test_a_gene_sets_column_is_on_the_gene_axis_of_the_steps_mapping_raw_var_for_raw(tmp_path: Path) -> None:
    sets = {"sets": [{"name": "Markers", "description": "", "genes": ["R1", "G2"]}]}
    # Saved reading raw: the column is on raw.var, written in place; var keeps its columns.
    raw_session = _gene_set_session(tmp_path, ["R1", "G2"], data_mapping=files.mapping(expression="raw"), var_count=3)
    adata = _with_raw(_small())
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        read_session(raw_session).apply(adata, dry_run=False)
    assert adata.raw.var["cellucid_gene_set__Markers"].tolist() == [False, True, True]
    assert list(adata.var.columns) == []
    # Saved reading X, with a step that sets the mapping to raw before the set: the step's mapping decides.
    stepped = _write(tmp_path, {"set": {"mapping": files.mapping(expression="raw")}}, {"set": {"gene-sets": sets}})
    later = _with_raw(_small())
    read_session(stepped).apply(later, dry_run=False)
    assert later.raw.var["cellucid_gene_set__Markers"].tolist() == [False, True, True]
    assert list(later.var.columns) == []
    # The same step on an object without a raw matrix: no frame to mark, the set in uns only, said so.
    plain = _small()
    message = ("The gene sets are kept in uns['cellucid']['gene_sets'] only: raw.var['cellucid_gene_set__Markers'] is on the "
               "genes of the raw matrix, which this object does not have.")
    with pytest.warns(UserWarning, match=re.escape(message)):
        read_session(stepped).apply(plain, dry_run=False)
    assert plain.uns["cellucid"]["gene_sets"]["Markers"]["genes"] == ["R1", "G2"]
    assert list(plain.var.columns) == []
    # A raw.var column of that name beside no set an apply wrote is the dataset's own.
    own = _with_raw(_small())
    own.raw.var["cellucid_gene_set__Markers"] = ["mine"] * 3
    with pytest.warns(UserWarning, match=re.escape('has no raw.var column: the raw.var column "cellucid_gene_set__Markers" is the dataset\'s own.')):
        read_session(stepped).apply(own, dry_run=False)
    assert own.raw.var["cellucid_gene_set__Markers"].tolist() == ["mine"] * 3


def test_a_gene_sets_genes_the_dataset_lacks_are_left_out_of_its_column(tmp_path: Path) -> None:
    adata = _small()
    path = _gene_set_session(tmp_path, ["G2", "NOPE", "X1", "X2", "X3"])
    message = 'The gene set "Markers" names 4 genes the dataset does not have (NOPE, X1, X2, …), left out of its var column.'
    with pytest.warns(UserWarning, match=re.escape(message)):
        read_session(path).apply(adata, dry_run=False)
    assert adata.var["cellucid_gene_set__Markers"].tolist() == [False, True]
    one = _small()
    with pytest.warns(UserWarning, match=re.escape('names 1 gene the dataset does not have (NOPE), left out')):
        read_session(_gene_set_session(tmp_path, ["NOPE"])).apply(one, dry_run=False)
    assert one.var["cellucid_gene_set__Markers"].tolist() == [False, False]


def test_a_gene_sets_column_reads_genes_as_the_data_mapping_names_them(tmp_path: Path) -> None:
    adata = _small()
    adata.var["symbol"] = ["CD3E", "LYZ"]
    path = _gene_set_session(tmp_path, ["LYZ"], data_mapping=files.mapping(geneNames="column:symbol"))
    read_session(path).apply(adata, dry_run=False)
    assert adata.var["cellucid_gene_set__Markers"].tolist() == [False, True]
    # 10x symbols name some genes twice, and the second has no value in the column: the viewer names it by its index
    # name made unique, as a prepared store holds it.
    twice = _small()
    twice.var = pd.DataFrame({"symbol": ["LYZ", ""]}, index=pd.Index(["G1", "G1"]))
    path = _gene_set_session(tmp_path, ["G1-1"], data_mapping=files.mapping(geneNames="column:symbol"))
    read_session(path).apply(twice, dry_run=False)
    assert twice.var["cellucid_gene_set__Markers"].tolist() == [False, True]


def test_gene_set_columns_are_named_over_every_set_of_the_step() -> None:
    assert list(gene_set_columns(["T cells", "T-cells", "***", "T cells!"]).values()) == [
        "cellucid_gene_set__T_cells", "cellucid_gene_set__T_cells_2", "cellucid_gene_set__gene_set", "cellucid_gene_set__T_cells_3",
    ]


def test_a_gene_sets_var_column_reads_back_from_h5ad_and_zarr(golden: CellucidSession, tmp_path: Path) -> None:
    adata = golden_adata()
    golden.apply(adata, dry_run=False)
    expected = adata.var[T_CELL_MARKERS].tolist()
    adata.write_h5ad(tmp_path / "applied.h5ad")
    adata.write_zarr(tmp_path / "applied.zarr")
    for read in (ad.read_h5ad(tmp_path / "applied.h5ad"), ad.read_zarr(tmp_path / "applied.zarr")):
        assert read.var[T_CELL_MARKERS].dtype == bool and read.var[T_CELL_MARKERS].tolist() == expected
        # Read back, the same step is already there: nothing to write.
        assert not golden.apply(read, dry_run=False).applied


@pytest.mark.parametrize(
    "overlays",
    [
        pytest.param(files.overlays(user_fields=[files.user_category("user_cat_1", "cellucid_original_position", ["a"], [0] * 6)]),
                     id="user-field"),
        pytest.param(files.overlays(renamed_fields=[{"source": "obs", "key": "leiden", "name": "cellucid_original_position"}]),
                     id="renamed-onto"),
    ],
)
def test_an_apply_never_writes_or_renames_onto_the_priority_column(tmp_path: Path, overlays: dict[str, Any]) -> None:
    adata = _small()
    session = read_session(_write(tmp_path, {"set": {"field-overlays": overlays}}))
    with refused("apply-original-position"):
        session.apply(adata)
    assert list(adata.obs.columns) == list(_small().obs.columns) and "cellucid" not in adata.uns


def test_an_apply_never_renames_or_relabels_the_priority_column(tmp_path: Path) -> None:
    # The column on an object not in a stored order (no priority record): it names no order, and still is never touched.
    for overlays in (
        files.overlays(renamed_fields=[{"source": "obs", "key": "cellucid_original_position", "name": "position"}]),
        files.overlays(renamed_categories=[{"source": "obs", "field": "cellucid_original_position", "category": "p0", "name": "first"}]),
    ):
        adata = _small()
        adata.obs["cellucid_original_position"] = pd.Categorical([f"p{i}" for i in range(adata.n_obs)])
        session = read_session(_write(tmp_path, {"set": {"field-overlays": overlays}}))
        with refused("apply-original-position"), pytest.warns(UserWarning):
            session.apply(adata)
        assert adata.obs["cellucid_original_position"].tolist() == [f"p{i}" for i in range(adata.n_obs)]


def test_presentation_domains_are_reported_not_applied(tmp_path: Path) -> None:
    camera = {"views": [{"zoom": 2.0, "ratio": 1.0}]}
    plan = read_session(_write(tmp_path, {"set": {"camera": camera}})).apply(_small())
    assert [(row.kind, row.domain, row.name, row.status, row.note) for row in plan.rows] == [
        ("presentation", "camera", "Camera", "not-applied", PRESENTATION_NOTE),
    ]
    report = plan.apply()
    assert not report.applied


def test_the_steps_expression_values_are_recorded_never_applied(tmp_path: Path) -> None:
    """The step's expression values go into its apply's record (what the person
    looked at the genes in); X keeps its values, and the domain is a presentation row."""
    gate = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    as_stored = {"normalize": False, "log1p": False, "target": {"rule": "fixed", "sum": 10000, "cells": None}, "proteins": "raw"}
    root = files.state(expression=as_stored)
    # Normalized to a median: the number used and the cells it was taken over travel as they were taken.
    shown = {"normalize": True, "log1p": True, "target": {"rule": "median", "sum": 2471.5, "cells": 40000}, "proteins": "clr"}
    path = _write(tmp_path, {"set": {"expression": shown}}, {"set": {"highlights": gate}}, root=root)
    adata = _small()
    stored = adata.X.copy()
    report = read_session(path).apply(adata, dry_run=False)
    assert report.applied
    assert [(row.kind, row.domain, row.name, row.status, row.note) for row in report.plan.rows if row.kind == "presentation"] == [
        ("presentation", "expression", "Expression values", "not-applied", PRESENTATION_NOTE),
    ]
    model = cellucid._history_model
    assert report.provenance is not None and report.provenance.expression == model.ExpressionValues(
        normalize=True, log1p=True, target=model.ExpressionTarget(rule="median", sum=2471.5, cells=40000), proteins="clr",
    )
    assert [record["expression"] for record in history_applied(adata)] == [shown]
    assert np.array_equal(adata.X, stored)
    # Read back from a file, as a notebook reads it later.
    written = tmp_path / "applied.h5ad"
    adata.write_h5ad(written)
    assert cellucid.history_applied(ad.read_h5ad(written))[-1]["expression"] == shown
    # The step before (normalized and log1p asked, nothing written) records nothing.
    assert not read_session(path).apply(_small(), step="s1", dry_run=False).applied
    # A step whose expression values are the opening's records them too: values as stored.
    path = _write(tmp_path, {"set": {"highlights": gate}}, root=root)
    adata = _small()
    read_session(path).apply(adata, dry_run=False)
    assert history_applied(adata)[-1]["expression"] == as_stored


_FIXED = {"rule": "fixed", "sum": 10000, "cells": None}


def test_a_session_without_expression_values_records_none(tmp_path: Path) -> None:
    gate = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    adata = _small()
    report = read_session(_write(tmp_path, {"set": {"highlights": gate}})).apply(adata, dry_run=False)
    assert report.provenance is not None and report.provenance.expression is None
    assert history_applied(adata)[-1]["expression"] is None


def test_an_apply_that_writes_drops_the_record_of_saves_into_a_folder(tmp_path: Path) -> None:
    """``uns['cellucid']['in_place']`` records what saves into one Zarr folder wrote, whose elements carry
    its marks: an object an apply writes is another, so it never carries it; an apply that writes
    nothing leaves the object as it is."""
    gate = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    record = '[{"key":"obs/leiden","id":"result-1"}]'
    path = _write(tmp_path, {"set": {"highlights": gate}})
    adata = _small()
    adata.uns["cellucid"] = {"in_place": record}
    assert read_session(path).apply(adata, dry_run=False).applied
    assert "in_place" not in adata.uns["cellucid"]
    # Applied again, nothing is written: the object stays as it is.
    adata.uns["cellucid"]["in_place"] = record
    assert not read_session(path).apply(adata, dry_run=False).applied
    assert adata.uns["cellucid"]["in_place"] == record


@pytest.mark.parametrize(
    ("value", "code"),
    [
        ({"normalize": True}, "apply-value-keys"),
        ({"normalize": True, "log1p": False, "target": _FIXED, "proteins": "arcsinh"}, "apply-expression-proteins"),
        ({"normalize": True, "log1p": 1, "target": _FIXED, "proteins": "raw"}, "apply-value-boolean"),
        ({"normalize": True, "log1p": False, "target": {"rule": "fixed", "sum": 2471.5, "cells": None}, "proteins": "raw"}, "apply-expression-target"),
        ({"normalize": True, "log1p": False, "target": {"rule": "median", "sum": 0, "cells": 3}, "proteins": "raw"}, "apply-expression-target"),
        ({"normalize": True, "log1p": False, "target": {"rule": "median", "sum": 2.5, "cells": 0}, "proteins": "raw"}, "apply-expression-target"),
        ({"normalize": True, "log1p": False, "target": {"rule": "mean", "sum": 2.5, "cells": 1}, "proteins": "raw"}, "apply-expression-target"),
    ],
)
def test_expression_values_of_another_shape_are_refused(tmp_path: Path, value: dict[str, Any], code: str) -> None:
    gate = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    path = _write(tmp_path, {"set": {"expression": value, "highlights": gate}}, root=files.state(expression={"normalize": False, "log1p": False, "target": _FIXED, "proteins": "raw"}))
    with refused(code):
        read_session(path).apply(_small())


def test_expression_values_that_name_no_values_of_proteins_have_them_raw(tmp_path: Path) -> None:
    gate = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    named = {"normalize": True, "log1p": False, "target": _FIXED}
    path = _write(tmp_path, {"set": {"expression": named, "highlights": gate}}, root=files.state(expression={"normalize": False, "log1p": False, "target": _FIXED, "proteins": "raw"}))
    adata = _small()
    read_session(path).apply(adata, dry_run=False)
    assert history_applied(adata)[0]["expression"] == {**named, "proteins": "raw"}


def test_a_steps_only_file_reads_and_is_not_applied(tmp_path: Path) -> None:
    path = _write(tmp_path, {"set": {"camera": {"views": [{"zoom": 2.0, "ratio": 1.0}]}}}, content="steps")
    session = read_session(path)
    assert (session.scope.content, session.scope.results) == ("steps", "recompute")
    assert session.history().steps["id"].tolist() == ["s0", "s1"]
    with refused("session-steps-only-state", SessionFileError):
        session.history().step("s1").state()
    with refused("apply-steps-only"):
        session.apply(_small())


def test_a_state_only_file_reads_and_applies_as_any_file(tmp_path: Path) -> None:
    """Current state: one history, the dataset as
    opened and one squashed step "Shared state" (no count, no author), with
    no note, turn, group or journal. It reads and applies as any file."""
    groups = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    shared = {"set": {"highlights": groups}, "label": "Shared state", "squashed": {"cause": "share", "count": None, "by": []}}
    session = read_session(_write(tmp_path, shared, content="state", times="exact"))
    assert (session.scope.content, session.scope.notes, session.scope.chats, session.scope.journal) == ("state", False, False, False)
    history = session.history()
    assert history.steps[["id", "kind", "type", "label"]].to_dict("records") == [
        {"id": "s0", "kind": "root", "type": None, "label": "Opened"},
        {"id": "s1", "kind": "squashed", "type": None, "label": "Shared state"},
    ]
    assert str(history.steps["v"].dtype) == "Int64" and history.steps["v"].isna().all(), "no action, no parameters version"
    assert (history.head_id, history.step("s1").squashed.cause, history.step("s1").squashed.by) == ("s1", "share", ())
    adata = _small()
    report = session.apply(adata, dry_run=False)
    assert report.applied and [(row.kind, row.name, row.cells) for row in report.plan.rows if row.kind == "highlight"] == [
        ("highlight", "cellucid_highlight__QC__Gate", 2),
    ]
    assert adata.obs["cellucid_highlight__QC__Gate"].tolist() == [True, True, False, False, False, False]


def test_a_state_file_holds_nothing_but_the_state(tmp_path: Path) -> None:
    groups = files.highlights(files.page("page_1", "QC", files.group("highlight_1", "Gate", [0, 1])))
    two_steps = [{"set": {"highlights": groups}}, {"set": {"camera": {"views": [{"zoom": 2.0, "ratio": 1.0}]}}}]
    with refused("history-state-steps", SessionFileError):
        read_session(_write(tmp_path, *two_steps, content="state"))
    # Privacy: a state shared without its history names nobody (no agent, model, notebook, person or turn).
    by_agent = {"set": {"highlights": groups}, "label": "Shared state", "agent": "Claude",
                "squashed": {"cause": "share", "count": None, "by": []}}
    with refused("history-state-by", SessionFileError):
        read_session(_write(tmp_path, by_agent, content="state"))


def test_the_options_are_exact(golden: CellucidSession) -> None:
    for option in ("dry_run", "overwrite", "keep_session"):
        with refused("apply-option-type"):
            apply_cellucid_session_to_anndata(golden_adata(), golden, **{option: 1})
    with refused("apply-option-type"):
        apply_cellucid_session_to_anndata(golden_adata(), golden, step=3)
    with refused("apply-session-type"):
        apply_cellucid_session_to_anndata(golden_adata(), 3)


# =============================================================================
# What the share left out, and files that are damaged or newer
# =============================================================================


def _rewrite(path: Path, edit: Any, out: Path) -> Path:
    manifest, chunks = files.unframe(path.read_bytes())
    edit(manifest, chunks)
    out.write_bytes(files.frame(manifest, chunks))
    return out


def _chunk_index(manifest: dict[str, Any], chunk_id: str) -> int:
    return next(index for index, entry in enumerate(manifest["chunks"]) if entry["id"] == chunk_id)


def _edit_json_chunk(manifest: dict[str, Any], chunks: list[bytes], chunk_id: str, edit: Any) -> None:
    index = _chunk_index(manifest, chunk_id)
    entry = manifest["chunks"][index]
    payload = json.loads(files.payload(entry, chunks[index]))
    edit(payload)
    manifest["chunks"][index], chunks[index] = files.store(entry, json.dumps(payload, separators=(",", ":")).encode("utf-8"), entry["codec"])


def _flip_checksum_byte(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    # Of the member's CRC-32, before its four size bytes: a byte of the compressed data breaks a rule that depends on
    # which byte it is.
    index = _chunk_index(manifest, "values/eager/0")
    body = bytearray(chunks[index])
    body[-8] ^= 0xFF
    chunks[index] = bytes(body)


def _rename_page(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    def edit(values: dict[str, Any]) -> None:
        for value in values.values():
            if isinstance(value, dict) and value.get("pages"):
                value["pages"][0]["name"] = "Page 9"

    _edit_json_chunk(manifest, chunks, "values/eager/0", edit)


def _extra_value(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    value = {"unused": True}
    _edit_json_chunk(manifest, chunks, "values/lazy/0", lambda values: values.__setitem__(_hash_value(value), value))


def _drop_value(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    _edit_json_chunk(manifest, chunks, "values/lazy/0", lambda values: values.pop(next(iter(values))))


def _extra_array(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    array = files.typed("Uint8Array", [1, 2, 3])
    manifest["chunks"].insert(_chunk_index(manifest, "values/lazy/0"), {
        "id": f"array/{array.digest}", "kind": "array", "digest": array.digest, "encoding": "raw",
        "priority": "lazy", "codec": "gzip", "storedBytes": 0, "uncompressedBytes": 0,
    })
    chunks.insert(_chunk_index(manifest, f"array/{array.digest}"), files.stored(array.data.tobytes()))
    files.restore_sizes(manifest, chunks)


def _step_edit(edit: Any) -> Any:
    return lambda manifest, chunks: _edit_json_chunk(manifest, chunks, "steps/0/0", edit)


def _cut_gzip_stream(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    index = _chunk_index(manifest, "values/eager/0")
    chunks[index] = chunks[index][: len(chunks[index]) // 2]
    manifest["chunks"][index]["storedBytes"] = len(chunks[index])


def _second_steps(steps: list[dict[str, Any]]) -> dict[str, Any]:
    return next(step for step in steps if step["id"] == "s1")


def _figure_entry(manifest: dict[str, Any]) -> dict[str, Any]:
    return next(entry for entry in manifest["chunks"] if entry["kind"] == "figure")


def _second_figure_picture(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    index = manifest["chunks"].index(_figure_entry(manifest))
    manifest["chunks"].append({**manifest["chunks"][index], "id": "figure/0/0/again"})
    chunks.append(chunks[index])


def _figure_not_an_image(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    index = manifest["chunks"].index(_figure_entry(manifest))
    manifest["chunks"][index], chunks[index] = files.store(manifest["chunks"][index], b"\x89PNG\r\n\x1a\n", "none")


def _figure_of_another_figure(manifest: dict[str, Any], chunks: list[bytes]) -> None:
    _figure_entry(manifest)["figure"] = "f2"


DAMAGES = [
    pytest.param(_cut_gzip_stream, "gzip-isize", id="cut-gzip"),
    pytest.param(_flip_checksum_byte, "gzip-member", id="checksum"),
    pytest.param(_rename_page, "session-value-hash", id="wrong-hash"),
    pytest.param(_extra_value, "session-value-unused", id="unreferenced-value"),
    pytest.param(_drop_value, "session-value-missing", id="missing-value"),
    pytest.param(_extra_array, "session-array-unused", id="unreferenced-array"),
    pytest.param(lambda manifest, chunks: manifest["chunks"].append({**manifest["chunks"][-1], "kind": "picture", "hash": "a" * 64}),
                 "session-chunk-kind", id="picture-chunk"),
    pytest.param(lambda manifest, chunks: _figure_entry(manifest).__setitem__("conversation", "conv-9"),
                 "session-figure-no-conversation", id="figure-without-its-chat"),
    pytest.param(lambda manifest, chunks: _figure_entry(manifest).__setitem__("history", manifest["histories"][1]["id"]),
                 "session-figure-no-conversation", id="figure-of-another-history"),
    pytest.param(_figure_of_another_figure, "session-figure-not-kept",
                 id="figure-not-in-transcript"),
    pytest.param(_second_figure_picture, "session-figure-twice", id="figure-twice"),
    pytest.param(lambda manifest, chunks: _figure_entry(manifest).__setitem__("figure", "figure-1"),
                 "session-figure-id", id="figure-id"),
    pytest.param(lambda manifest, chunks: _figure_entry(manifest).__setitem__("mimeType", "image/png"),
                 "session-figure-type", id="figure-type"),
    pytest.param(lambda manifest, chunks: _figure_entry(manifest).__setitem__("priority", "eager"),
                 "session-chunk-lazy", id="figure-eager"),
    pytest.param(_figure_not_an_image, "session-figure-image", id="figure-not-an-image"),
    pytest.param(_step_edit(lambda steps: _second_steps(steps).__setitem__("picture", None)), "history-unknown-field", id="picture-field"),
    pytest.param(_step_edit(lambda steps: _second_steps(steps).__setitem__("v", None)),
                 "history-step-action-version", id="no-version"),
    pytest.param(_step_edit(lambda steps: next(step for step in steps if step["id"] == "s3").__setitem__("group", None)),
                 "history-group-turn", id="split-turn"),
    pytest.param(_step_edit(lambda steps: next(step for step in steps if step["id"] == "s14").__setitem__("type", "color.by")),
                 "history-step-squashed-action", id="squashed-action"),
    pytest.param(lambda manifest, chunks: manifest["histories"][1]["paused"].__setitem__("by", []),
                 "history-pause-by", id="paused-by-nobody"),
    pytest.param(lambda manifest, chunks: manifest["actions"].insert(0, manifest["actions"].pop(1)),
                 "history-session-actions-order", id="stamps-out-of-order"),
    pytest.param(lambda manifest, chunks: manifest["actions"][0].__setitem__("version", manifest["actions"][0]["version"] + 1),
                 "history-session-actions", id="stamp-unused"),
    pytest.param(lambda manifest, chunks: manifest["histories"][1]["paused"].__setitem__("draft", {"camera": "a" * 64}),
                 "history-session-paused-draft", id="paused-draft"),
    pytest.param(lambda manifest, chunks: manifest["scope"].__setitem__("content", "state"),
                 "history-state-shape", id="state-of-a-history"),
    pytest.param(lambda manifest, chunks: manifest["histories"][0].__setitem__("headId", "s8"),
                 "history-head-path", id="head-off-branch"),
    pytest.param(lambda manifest, chunks: manifest["histories"][0]["branches"][1].__setitem__("name", "MAIN"),
                 "history-name-shared", id="duplicate-branch-names"),
    pytest.param(lambda manifest, chunks: manifest["histories"][0]["branches"][1].__setitem__("name", "B7"),
                 "history-name-form", id="id-like-name"),
    pytest.param(_step_edit(lambda steps: _second_steps(steps)["children"].append("s5")), "history-step-child-link", id="tree"),
    pytest.param(_step_edit(lambda steps: _second_steps(steps)["touches"].append("camera")),
                 "history-step-touches-values", id="touches"),
    pytest.param(_step_edit(lambda steps: _second_steps(steps)["by"].__setitem__("origin", "robot")),
                 "history-value", id="origin"),
    pytest.param(_step_edit(lambda steps: _second_steps(steps).__setitem__("note", None)), "history-unknown-field", id="old-step-key"),
    pytest.param(_step_edit(lambda steps: _second_steps(steps).__setitem__("branch", "b3")),
                 "history-branch-line", id="branch-membership"),
    pytest.param(lambda manifest, chunks: manifest.__setitem__("activeHistory", "t-0"), "session-active-history", id="active"),
    pytest.param(lambda manifest, chunks: manifest.__setitem__("extra", 1), "record-keys", id="manifest-key"),
    pytest.param(lambda manifest, chunks: manifest["scope"].__setitem__("notes", False),
                 "history-scope-notes", id="notes-left-out"),
    pytest.param(lambda manifest, chunks: manifest["scope"].__setitem__("times", "dates"),
                 "session-time-of-day", id="dates-only"),
    pytest.param(lambda manifest, chunks: manifest["scope"].__setitem__("source", "name"),
                 "session-source-left-out", id="source-name"),
    pytest.param(lambda manifest, chunks: (manifest["scope"].__setitem__("source", "name"), manifest.__setitem__("source", None)),
                 "session-source-left-out", id="citation-with-name-only"),
    pytest.param(lambda manifest, chunks: manifest.__setitem__("citation", ""), "session-text-empty", id="citation-empty"),
    pytest.param(lambda manifest, chunks: manifest["scope"]["histories"].reverse(),
                 "history-scope-histories", id="scope-histories"),
    pytest.param(lambda manifest, chunks: manifest["chunks"][0].__setitem__("storedBytes", manifest["chunks"][0]["storedBytes"] + 1),
                 "bundle-chunk-length", id="stored-bytes"),
    pytest.param(lambda manifest, chunks: manifest["chunks"].insert(0, manifest["chunks"].pop()),
                 "session-chunk-order", id="order"),
    pytest.param(lambda manifest, chunks: manifest["requires"].__setitem__("obs", ["z", "a"]), "session-field-keys-order", id="requires"),
    pytest.param(lambda manifest, chunks: manifest["fieldValues"][0].__setitem__("digest", "abc"), "session-digest", id="field-values-digest"),
    pytest.param(lambda manifest, chunks: manifest["fieldValues"][0].__setitem__("kind", "text"), "session-field-values", id="field-values-kind"),
    pytest.param(lambda manifest, chunks: manifest["fieldValues"].append(manifest["fieldValues"][0]), "session-field-keys-order", id="field-values-order"),
    pytest.param(lambda manifest, chunks: manifest.pop("chrome"), "record-keys", id="chrome-missing"),
    pytest.param(lambda manifest, chunks: manifest.__setitem__("chrome", []), "session-chrome-keys", id="chrome-not-record"),
    pytest.param(lambda manifest, chunks: manifest["chrome"].__setitem__("extra", 1), "session-chrome-keys", id="chrome-key"),
    pytest.param(lambda manifest, chunks: manifest["chrome"].__setitem__("pressed", []),
                 "session-chrome-pressed", id="chrome-pressed"),
    pytest.param(lambda manifest, chunks: manifest["chrome"]["pressed"].__setitem__("", "lasso"),
                 "session-chrome-button-id", id="chrome-empty-group"),
    pytest.param(lambda manifest, chunks: manifest["chrome"]["pressed"].__setitem__("highlight-mode", ""),
                 "session-chrome-button-id", id="chrome-empty-button"),
    pytest.param(lambda manifest, chunks: manifest["chrome"]["pressed"].__setitem__("highlight-mode", 3),
                 "session-chrome-button-id", id="chrome-not-text"),
]


@pytest.mark.core
@pytest.mark.parametrize(("damage", "code"), DAMAGES)
def test_a_damaged_file_is_refused_whole(tmp_path: Path, damage: Any, code: str) -> None:
    path = _rewrite(GOLDEN, damage, tmp_path / "damaged.cellucid-session")
    with pytest.raises(SessionFileError) as refusal:
        read_session(path)
    assert refusal.value.code == code


@pytest.mark.core
def test_the_damaged_sessions_every_reader_refuses_are_refused_by_the_code_of_the_rule_each_breaks(tmp_path: Path) -> None:
    """The web app's corpus (``session-refusal-conformance.json``): each case
    the golden session changed in one way, refused by the same code by the
    web app, this package and cellucid-r."""
    assert_shared_file("tests/fixtures/session_refusal_conformance.json", "tests/fixtures/session-refusal-conformance.json")
    text = (Path(__file__).parent / "fixtures" / "session_refusal_conformance.json").read_text(encoding="utf-8")
    data = GOLDEN.read_bytes()
    manifest, chunks = files.unframe(data)
    # The corpus names a chunk by its kind and its place among those of it, and a computed result by an element it
    # writes: here, its position in the golden session.
    placed: dict[str, dict[str, int]] = {"end": {"0": len(chunks)}, "result": {}}
    for index, chunk in enumerate(manifest["chunks"]):
        of_kind = placed.setdefault(chunk["kind"], {})
        of_kind[str(len(of_kind))] = index
    for index, result in enumerate(manifest["computed"]["results"]):
        placed["result"].update({f"{element['slot']}/{element['key']}": index for element in result["elements"]})
    corpus = json.loads(re.sub(r"\{([a-z]+)(?::([^{}]+))?\}", lambda named: str(placed[named[1]][named[2] or "0"]), text))
    # The web app's name of the golden session, which this package's fixtures hold as history_golden.
    assert corpus["session"] == "history-golden.cellucid-session"
    signature = data[: len(SESSION_SIGNATURE)]
    path = tmp_path / "damaged.cellucid-session"
    names = set()
    for case in corpus["cases"]:
        assert case["name"] not in names
        names.add(case["name"])
        if "signature" in case:
            damaged = case["signature"].encode("ascii") + data[len(signature) :]
        elif "append" in case:
            damaged = data + bytes(case["append"])
        elif "truncate" in case:
            damaged = data[: len(data) - case["truncate"]]
        else:
            text = case["manifestText"] if "manifestText" in case else json.dumps(
                files.json_patch(manifest, case.get("manifest", [])), ensure_ascii=False, separators=(",", ":")
            )
            order = files.json_patch(list(range(len(chunks))), case.get("chunks", []))
            damaged = files.framed(signature, text.encode("utf-8"), [chunks[index] for index in order])
        path.write_bytes(damaged)
        with pytest.raises(SessionFileError) as refusal:
            read_session(path)
        assert refusal.value.code == case["code"], case["name"]


def test_a_file_from_a_newer_cellucid_is_newer_never_damaged(tmp_path: Path) -> None:
    def newer(manifest: dict[str, Any], chunks: list[bytes]) -> None:
        manifest["app"]["version"] = "99.0.0"
        # A field this package's model does not know (a newer web app's).
        manifest["histories"][0]["colour"] = "teal"

    path = _rewrite(GOLDEN, newer, tmp_path / "newer.cellucid-session")
    with pytest.raises(SessionFileError) as refusal:
        read_session(path)
    assert refusal.value.code == "session-newer"
    assert str(refusal.value) == newer_session_message("99.0.0", package_version())
    assert str(refusal.value) == (
        f"This session was written by a newer Cellucid (99.0.0) than this package reads ({package_version()}); "
        "update the cellucid package to read it."
    )
    # A newer file this package reads is read.
    _rewrite(GOLDEN, lambda manifest, chunks: manifest["app"].__setitem__("version", "99.0.0"), tmp_path / "fine.cellucid-session")
    assert read_session(tmp_path / "fine.cellucid-session").app.version == "99.0.0"
    # The same unknown field from this version or an older one is damage.
    def older(manifest: dict[str, Any], chunks: list[bytes]) -> None:
        manifest["app"]["version"] = "0.9.0"
        manifest["histories"][0]["colour"] = "teal"

    with pytest.raises(SessionFileError) as refusal:
        read_session(_rewrite(GOLDEN, older, tmp_path / "older.cellucid-session"))
    assert refusal.value.code == "record-keys"


def test_trailing_and_missing_bytes_are_refused(tmp_path: Path) -> None:
    data = GOLDEN.read_bytes()
    path = tmp_path / "framing.cellucid-session"
    length = struct.unpack("<I", data[len(SESSION_SIGNATURE) : len(SESSION_SIGNATURE) + 4])[0]
    for damaged, code in [
        (data + b"\x00", "bundle-trailing-bytes"),
        (data[:-10], "bundle-chunk-truncated"),
        (data[: len(SESSION_SIGNATURE) + 4 + length - 1], "bundle-manifest-truncated"),
        (data[: len(SESSION_SIGNATURE) + 2], "bundle-file-ended"),
    ]:
        path.write_bytes(damaged)
        with pytest.raises(SessionFileError) as refusal:
            read_session(path)
        assert refusal.value.code == code


#: The web app's own sentences (``bundle/format.js``), word for word.
WEB_OTHER_FORMAT = (
    "This is a Cellucid session file of format {}, and this version of Cellucid reads session format 5. "
    "It was not opened. Open it in the version of Cellucid that saved it."
)
WEB_NOT_A_SESSION = "This file is not a Cellucid session file of format 5 (it does not start with CELLUCID_SESSION/5)."


@pytest.mark.parametrize(
    ("prefix", "message", "code"),
    [
        pytest.param(b"CELLUCID_SESSION/4\n", WEB_OTHER_FORMAT.format(4), "bundle-other-format", id="format-4"),
        pytest.param(b"CELLUCID_SESSION/6\n", WEB_OTHER_FORMAT.format(6), "bundle-other-format", id="format-6"),
        pytest.param(b"CELLUCID_SESSION/0\n", WEB_NOT_A_SESSION, "bundle-signature", id="format-0"),
        pytest.param(b"PK\x03\x04 not a session at all", WEB_NOT_A_SESSION, "bundle-signature", id="other"),
    ],
)
def test_another_format_is_refused_with_the_web_apps_sentence(tmp_path: Path, prefix: bytes, message: str, code: str) -> None:
    path = tmp_path / "other.cellucid-session"
    path.write_bytes(prefix + b"\x10\x00\x00\x00{}" + b"\x00" * 64)
    with pytest.raises(SessionFileError) as refusal:
        read_session(path)
    assert (str(refusal.value), refusal.value.code) == (message, code)
    with pytest.raises(SessionFileError) as refusal:
        apply_cellucid_session_to_anndata(golden_adata(), path)
    assert (str(refusal.value), refusal.value.code) == (message, code)


def test_a_missing_file_is_not_found(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        read_session(tmp_path / "absent.cellucid-session")


def test_save_copies_the_file_whole(golden: CellucidSession, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    out = golden.save(tmp_path / "copy.cellucid-session")
    assert out.read_bytes() == GOLDEN.read_bytes()
    assert golden.save(GOLDEN) == GOLDEN.resolve()
    # A save that fails (a full disk) leaves the file that was there, and nothing beside it.
    with monkeypatch.context() as patch:
        def full(source: Path, target: Path) -> None:
            Path(target).write_bytes(b"half")
            raise OSError(errno.ENOSPC, "No space left on device")

        patch.setattr(shutil, "copyfile", full)
        with pytest.raises(OSError) as failed:
            golden.save(out)
    assert failed.value.errno == errno.ENOSPC
    assert out.read_bytes() == GOLDEN.read_bytes()
    assert list(tmp_path.iterdir()) == [out]


# =============================================================================
# Values hash exactly as the web app hashes them
# =============================================================================


@pytest.mark.parametrize(
    ("number", "text"),
    [
        (1e21, "1e+21"), (1e-7, "1e-7"), (123456789012345680000.0, "123456789012345680000"),
        (0.1 + 0.2, "0.30000000000000004"), (-1.5e-10, "-1.5e-10"), (5e-324, "5e-324"),
        (2**53 + 2, "9007199254740994"), (1 / 3, "0.3333333333333333"), (5.0, "5"), (100.0, "100"),
        (-0.001, "-0.001"), (1e-6, "0.000001"), (1.5e300, "1.5e+300"), (12345678901234567890, "12345678901234567000"),
    ],
)
def test_numbers_are_written_as_javascript_writes_them(number: float, text: str) -> None:
    assert _js_number(number) == text


def test_strings_and_keys_are_written_as_javascript_writes_them() -> None:
    assert _js_string(" \u007f\ud800\u0001\"\\") == '" \u007f\\ud800\\u0001\\"\\\\"'
    assert _js_stringify({"b": 1, "10": 2, "2": 3, "a": 4, "-1": 5, "01": 6}) == '{"2":3,"10":2,"b":1,"a":4,"-1":5,"01":6}'
    assert _hash_value({"\U0001f600": 1, "￿": 2}) == hashlib.sha256('{"\U0001f600":1,"￿":2}'.encode()).hexdigest()


def test_a_value_hashes_to_its_canonical_text() -> None:
    array = files.cells([1, 2])
    value = {"z": [1, 2.5, None, True, "t"], "a": array, "n": math.nan, "m": -0.0, "i": math.inf}
    text = (
        '{"a":{"$array":"' + array.digest + '"},"i":{"$number":"Infinity"},"m":{"$number":"-0"},'
        '"n":{"$number":"NaN"},"z":[1,2.5,null,true,"t"]}'
    )
    assert _hash_value(value) == hashlib.sha256(text.encode("utf-8")).hexdigest()
    assert _hash_value(copy.deepcopy({"b": 1, "a": 2})) == _hash_value({"a": 2, "b": 1})


# =============================================================================
# pull() of a session file
# =============================================================================


def test_pull_of_a_session_file_writes_the_state_it_shows(golden: CellucidSession) -> None:
    adata = golden_adata()
    summary = cellucid.pull(adata, GOLDEN)
    assert sorted(summary.columns) == sorted(["cellucid_highlight__QC__Doublets", "score", "cell_type (merged)"])
    # A pull writes results; renaming the object's own columns is apply's.
    assert adata.obs["cell_type"].cat.categories.tolist() == ["B cell", "T cell", "NK cell"]
    assert summary.gene_sets == {"T cell markers": ["CD3E", "NKG7"]}
    record = adata.uns["cellucid"]["pulled"]["cellucid_highlight__QC__Doublets"]
    assert (record["kind"], record["id"], record["pulled_from"]) == ("highlight", "highlight_1", GOLDEN.name)
    again = cellucid.pull(adata, GOLDEN)
    assert sorted(again.columns) == sorted(summary.columns)
    with refused("apply-other-cell-order"):
        cellucid.pull(golden_adata()[::-1].copy(), GOLDEN)


# =============================================================================
# The format's closed sets are the web app's
# =============================================================================

def test_the_readers_constants_are_the_web_apps() -> None:
    """The chunk kinds and the keys of each are the golden's, which the web
    app wrote with a chunk of every kind; the typed arrays and the format's
    version are what the value codec and the bundle format export. Every
    record's keys are the history model's, which ``test_history_model.py``
    compares with the web app's."""
    from cellucid import session as reader

    manifest, _ = files.unframe(GOLDEN.read_bytes())
    assert set(GOLDEN_KIND_ORDER or ()) == set(reader._CHUNK_KEYS_BY_KIND)
    assert [entry["id"] for entry in manifest["chunks"] if set(entry) != reader._CHUNK_KEYS_BY_KIND[entry["kind"]]] == []
    assert set.intersection(*(set(entry) for entry in manifest["chunks"])) == reader._CHUNK_BASE_KEYS
    assert set(exported_by_web("app/history/value-parts.js", "ARRAY_TYPES")["ARRAY_TYPES"]) == set(reader._ARRAY_TYPES)
    assert exported_by_web("app/session/bundle/format.js", "SESSION_FORMAT_VERSION")["SESSION_FORMAT_VERSION"] == reader.SESSION_FORMAT_VERSION
