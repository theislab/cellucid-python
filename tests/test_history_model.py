"""The history model Python reads sessions with, generated from the web app's.

``src/cellucid/history_model.schema.json`` is the web app's
``historyModelDocument`` (``app/history/model.js``) byte for byte: its home is
the web repository's ``tests/fixtures/history-model.schema.json``, and the
test compares the two files. ``src/cellucid/_history_model.py``
is written from it by ``scripts/generate_history_model.py`` and must be
current; the reading model (``cellucid.history``, ``cellucid.CellucidSession``,
the apply plan) exposes every field of every record the schema names; the
names rule and the constants are the schema's.
"""

from __future__ import annotations

import copy
import dataclasses
import importlib.util
import json
import re
import unicodedata
from importlib import resources
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _web_root import SYNC_SHARED_FILES, assert_shared_file, rendered_by_web

from cellucid import _history_model as model
from cellucid import _history_rules as rules
from cellucid.history import STEP_COLUMNS, Branch, Group, History, Step

ROOT = Path(__file__).resolve().parents[1]
#: What to run once the schema is the web app's again: the model's module is written from it.
GENERATE_MODEL = ", then `python scripts/generate_history_model.py` here"


def _schema_text() -> str:
    return resources.files("cellucid").joinpath("history_model.schema.json").read_text(encoding="utf-8")


def _generator():
    spec = importlib.util.spec_from_file_location("generate_history_model", ROOT / "scripts" / "generate_history_model.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_schema_is_the_web_apps_byte_for_byte() -> None:
    assert_shared_file(
        "src/cellucid/history_model.schema.json", "tests/fixtures/history-model.schema.json", then=GENERATE_MODEL
    )


def test_the_schema_is_the_model_the_web_apps_source_makes_now() -> None:
    """Against ``app/history/model.js`` itself, not only the web app's
    committed file: a model changed (a domain added) without writing the
    copies again fails here, as it fails the web suite."""
    assert rendered_by_web("scripts/generate-history-model.mjs", "renderHistoryModel") == _schema_text(), (
        f"src/cellucid/history_model.schema.json is not what the web app's model makes: run `{SYNC_SHARED_FILES}` "
        f"in the web repository (cellucid){GENERATE_MODEL}."
    )


def test_the_generated_model_is_current() -> None:
    assert _generator().render(_schema_text()) == (ROOT / "src" / "cellucid" / "_history_model.py").read_text(encoding="utf-8"), (
        "src/cellucid/_history_model.py is stale: run python scripts/generate_history_model.py"
    )


def test_every_record_of_the_schema_has_its_fields() -> None:
    schema = json.loads(_schema_text())
    for name, definition in schema["$defs"].items():
        keys = [key for key, _, _, _ in model.FIELDS[name]]
        assert sorted(keys) == sorted(definition["properties"]), name
        assert [key for key, _, _, optional in model.FIELDS[name] if not optional] == definition["required"], name
        if name in model.MAP_RECORDS:
            continue
        cls = model.RECORD_CLASSES[name]
        assert [field.name for field in dataclasses.fields(cls)] == [attr for _, attr, _, _ in model.FIELDS[name]], name


def _snake(key: str) -> str:
    name = re.sub(r"(?<=[a-z0-9])([A-Z])", lambda match: "_" + match.group(1).lower(), key)
    return f"{name}_" if name in ("from",) else name


def test_the_reading_model_exposes_every_field_of_the_schema() -> None:
    """A field the schema has that a reader does not expose fails here."""
    from cellucid import read_session

    session = read_session(Path(__file__).parent / "fixtures" / "history_golden" / "history_golden.cellucid-session")
    history = session.history()
    objects = {
        "Session": session,
        "History": history,
        "Branch": history.branches[1],
        "Step": history.step("s5"),
        "Group": history.groups[0],
        "Squash": history.step("s14").squashed,
        "Turn": history.turns[1],
        "Note": history.notes[0],
        "JournalEntry": history.journal[0],
        "Start": session.history("Annotation (replay)").start,
        "Scope": session.scope,
        "AppStamp": session.app,
        "ActionStamp": session.actions[0],
        "Requires": session.requires,
        "FieldValues": session.field_values[0],
        "By": history.by,
        "Pause": session.history("Annotation (replay)").paused,
        "Carried": history.step("s16").squashed.carried,
        "Membership": history.journal[2].after.memberships[0],
    }
    for name, obj in objects.items():
        for key, _, _, _ in model.FIELDS[name]:
            assert hasattr(obj, _snake(key)), f"{name}.{key} is not exposed as {_snake(key)}"
    assert isinstance(history, History) and isinstance(history.branches[0], Branch) and isinstance(history.step("s1"), Step)
    assert isinstance(history.groups[0], Group)
    assert list(history.steps.columns) == list(STEP_COLUMNS)
    # What the history adds to a step's parameters is read with them, and stands in its line of code.
    markers = history.step("s4")
    assert markers.params == {"analysis": "markers", "opened": {"markers": {"groupBy": "cell_type"}}}
    assert markers.code == 'run_analysis("markers", opened={"groupBy":"cell_type"})'


def test_names_are_compared_as_the_web_app_compares_them() -> None:
    assert rules.normalize_name("  Without  alpha \t") == "Without alpha"
    assert rules.normalize_name("Café") == unicodedata.normalize("NFC", "Café")
    assert rules.name_key("ÉQUIPE  One") == "équipe one"
    assert rules.name_problem("branch", "   ") == "A branch needs a name."
    assert rules.name_problem("branch", "a\u0007b") == "A branch name cannot hold control characters."
    assert rules.name_problem("branch", "B7") == 'A branch cannot be called "B7": that is the form of a branch id. Choose another name.'
    assert rules.name_problem("branch", "B2 cells") is None
    assert rules.name_problem("history", "T-cells") is None
    assert rules.name_problem("bookmark", "b7") is None
    assert rules.name_problem("group", "G3") == 'A group cannot be called "G3": that is the form of a group id. Choose another name.'
    assert rules.name_problem("group", "QC") is None
    # The white space set is the schema's, code point for code point.
    schema = json.loads(_schema_text())
    assert [f"U+{code:04X}" for code in model.NAME_WHITE_SPACE] == schema["x-names"]["whiteSpace"]


def test_a_category_is_named_by_its_labels_text_as_the_schema_writes_it() -> None:
    # The schema's examples are the web app's labels and their text: each reads the same here.
    examples = json.loads(_schema_text())["x-categoryLabels"]["examples"]
    assert examples
    for value, text in examples:
        assert rules.category_label_text(value) == text
    # A column's own types name a category the same way: a numpy flag, a 64-bit integer, a float32.
    assert rules.category_label_text(np.bool_(True)) == "true"
    assert rules.category_label_text(np.int64(2)) == rules.category_label_text(2.0) == "2"
    assert rules.category_label_text(np.int64(2**53 + 1)) == "9007199254740993"
    assert rules.category_label_text(np.float32(0.1)) == "0.10000000149011612"


def test_a_highlight_groups_column_is_named_as_the_schemas_examples_say() -> None:
    # One name for a group's column in every writer: an apply's and a pull's here, the web app's copy and exports.
    from cellucid.anndata_session._highlights import highlight_column

    examples = json.loads(_schema_text())["x-highlightColumns"]["examples"]
    assert examples
    for (page, page_id, label, group_id), column in examples:
        assert highlight_column(page, page_id, label, group_id) == column


def test_a_paths_steps_stand_in_the_order_the_schemas_examples_say() -> None:
    from types import SimpleNamespace

    examples = json.loads(_schema_text())["x-stepOrder"]["examples"]
    assert examples
    for path, order in examples:
        steps = [SimpleNamespace(id=step, read_at=read_at, kind=kind, touches=touches) for step, read_at, kind, touches in path]
        assert [step.id for step in rules.as_computed(steps)] == order


def test_two_lists_of_numbers_are_the_same_as_the_schemas_examples_say() -> None:
    # The schema's examples: one rule for floats and integers at any width, the web app's; a column and a record's
    # field compare by it alike.
    import pandas as pd

    from cellucid.anndata_session._analyses import _same_values
    from cellucid.anndata_session._apply import _same_column

    def array(side: dict[str, Any]) -> np.ndarray:
        return np.array([np.nan if value == "NaN" else value for value in side["values"]], dtype=side["dtype"])

    examples = json.loads(_schema_text())["x-sameNumbers"]["examples"]
    assert examples
    for first, second, same in examples:
        for a, b in ((array(first), array(second)), (array(second), array(first))):
            said = f"{a.dtype} {a.tolist()} and {b.dtype} {b.tolist()}"
            assert rules.same_numbers(a, b) is same, said
            assert _same_values(a, b) is same, said
            assert _same_column(pd.Series(a), pd.Series(b)) is same, said


def test_the_constants_are_the_schemas() -> None:
    schema = json.loads(_schema_text())
    constants = schema["x-constants"]
    assert (
        constants["rootStep"], constants["firstBranch"], constants["firstBranchName"]
    ) == (model.ROOT_STEP_ID, model.FIRST_BRANCH_ID, model.FIRST_BRANCH_NAME)
    assert constants["laneCount"] == model.HISTORY_LANE_COUNT
    assert constants["outsideChangeType"] == model.OUTSIDE_CHANGE_TYPE
    assert constants["freshStartBranchName"] == model.FRESH_START_BRANCH_NAME
    assert model.STEP_KINDS == ("root", "action", "outside", "squashed")
    assert model.SHARE_CONTENTS == ("history", "state", "steps") and model.SHARE_RESULTS == ("include", "recompute")
    assert dict(model.ROOT_LABELS) == constants["rootLabels"]
    assert list(model.DOMAINS) == schema["x-domains"]
    assert list(model.METHOD_DOMAINS) == schema["x-methodDomains"]
    assert list(model.JOURNAL_OPS) == schema["x-journalOps"]
    assert dict(model.ID_PATTERNS) == schema["x-ids"]


def test_a_record_that_breaks_the_model_is_refused_naming_the_path_and_the_rule() -> None:
    by = {"origin": "agent", "agent": None, "model": None, "host": None, "person": None, "turn": None}
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.check_record("By", by, "by")
        rules.check_by(by, "by")
    assert refused.value.code == "history-by-agent"
    # The sentence names the path and the rule.
    assert str(refused.value) == 'by names an agent exactly when its origin is "agent"'
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.check_record("By", {**by, "colour": 1}, "by")
    assert refused.value.code == "history-unknown-field"
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.check_record("Branch", {
            "id": "b1", "name": "X", "base": "s1", "tip": "s2", "createdAt": 0, "by": {**by, "origin": "user", "agent": None},
            "lane": 9, "locked": False, "archived": False, "notes": [],
        }, "branch")
    assert refused.value.code == "history-value"
    assert str(refused.value) == "branch.lane must be a whole number from 0 to 7"


# =============================================================================
# The rules of a paused recording, a squash and a group edit (the web app's
# tests/history-model-contract.test.mjs, on the golden history's own records)
# =============================================================================


def _golden_records() -> tuple[Any, list[dict[str, Any]]]:
    from cellucid import read_session

    session = read_session(Path(__file__).parent / "fixtures" / "history_golden" / "history_golden.cellucid-session")
    return session, copy.deepcopy(session._contents.histories)


def _step(history: dict[str, Any], step_id: str) -> dict[str, Any]:
    return next(step for step in history["steps"] if step["id"] == step_id)


def _refused(history: dict[str, Any], code: str) -> None:
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.check_history_rules(history, "history")
    assert refused.value.code == code


HISTORY_RULES = [
    pytest.param(1, lambda t: t["paused"].__setitem__("by", []), "history-pause-by", id="paused-by-nobody"),
    pytest.param(1, lambda t: t["paused"].__setitem__("by", [t["paused"]["by"][0], t["paused"]["by"][0]]),
                 "history-by-twice", id="paused-by-twice"),
    pytest.param(0, lambda t: _step(t, "s14")["squashed"]["carried"].__setitem__("bookmarks", ["Kept"]),
                 "history-squash-carried", id="carried-not-steps"),
    pytest.param(0, lambda t: _step(t, "s16")["squashed"]["carried"].__setitem__("notes", ["n6", "n6"]),
                 "history-squash-carried-twice", id="carried-note-twice"),
    pytest.param(0, lambda t: _step(t, "s16")["squashed"]["carried"].__setitem__("bookmarks", ["Before tidying", "BEFORE  tidying"]),
                 "history-squash-carried-twice", id="carried-bookmark-twice"),
    pytest.param(0, lambda t: _step(t, "s16").__setitem__("notes", []),
                 "history-squash-note-held", id="carried-note-not-held"),
    pytest.param(0, lambda t: _step(t, "s16")["squashed"]["carried"].__setitem__("bookmarks", ["Markers saved"]),
                 "history-name-shared", id="carried-bookmark-shared"),
    pytest.param(0, lambda t: t["journal"][6]["after"]["steps"][1]["squashed"].__setitem__("count", 3),
                 "history-squash-count-sum", id="squash-count"),
    pytest.param(0, lambda t: t["journal"][6]["after"]["steps"][1]["squashed"]["carried"].__setitem__("bookmarks", []),
                 "history-squash-bookmarks", id="squash-bookmarks"),
    pytest.param(0, lambda t: t["journal"][6]["after"]["steps"][1]["squashed"]["carried"].__setitem__("notes", []),
                 "history-squash-notes", id="squash-notes"),
    pytest.param(0, lambda t: t["journal"][6]["before"]["steps"][1].__setitem__("branch", "b1"),
                 "history-squash-run", id="squash-branch"),
    pytest.param(0, lambda t: t["journal"][6]["after"]["steps"][1].__setitem__("group", "g0"),
                 "history-squash-groups", id="squash-group"),
    pytest.param(0, lambda t: t["journal"][6]["after"]["steps"][1].__setitem__(
        "squashed", {**t["journal"][6]["after"]["steps"][1]["squashed"], "cause": "clear", "carried": {"notes": [], "bookmarks": []}}),
                 "history-squash-made", id="squash-made"),
    pytest.param(0, lambda t: t["journal"][2]["after"]["memberships"][0].__setitem__("from", "s4"),
                 "history-membership-order", id="membership-order"),
    pytest.param(0, lambda t: t["journal"][2]["after"]["memberships"].append(dict(t["journal"][2]["after"]["memberships"][0])),
                 "history-membership-twice", id="membership-twice"),
    pytest.param(0, lambda t: t["journal"][2]["after"]["steps"].append(copy.deepcopy(_step(t, "s2"))),
                 "history-journal-group-steps", id="group-steps"),
]


@pytest.mark.parametrize(("index", "edit", "code"), HISTORY_RULES)
def test_a_pause_a_squash_and_a_group_edit_keep_their_rules(index: int, edit: Any, code: str) -> None:
    _, histories = _golden_records()
    history = histories[index]
    rules.check_history_rules(history, "history")
    edit(history)
    _refused(history, code)


def _session_record(session: Any, histories: list[dict[str, Any]]) -> dict[str, Any]:
    manifest = session.manifest
    return {
        "createdAt": manifest["createdAt"], "app": manifest["app"], "actions": manifest["actions"], "scope": manifest["scope"],
        "datasetFingerprint": manifest["datasetFingerprint"], "source": manifest["source"], "requires": manifest["requires"],
        "cells": manifest.get("cells"), "genes": manifest.get("genes"), "fieldValues": manifest["fieldValues"],
        "citation": manifest["citation"],
        "computed": manifest["computed"], "library": manifest["library"],
        "activeHistory": manifest["activeHistory"], "histories": histories, "stale": manifest["stale"],
    }


def test_a_session_stamps_each_action_and_version_and_keeps_no_draft() -> None:
    session, histories = _golden_records()
    record = _session_record(session, histories)
    rules.validate_session(record)
    swapped = copy.deepcopy(record)
    swapped["actions"][0], swapped["actions"][1] = swapped["actions"][1], swapped["actions"][0]
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.validate_session(swapped)
    assert refused.value.code == "history-session-actions-order"
    extra = copy.deepcopy(record)
    extra["actions"].append({"type": "zzz.never", "version": 1, "params": None})
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.validate_session(extra)
    assert refused.value.code == "history-session-actions"
    other_version = copy.deepcopy(record)
    other_version["actions"][0]["version"] += 1
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.validate_session(other_version)
    assert refused.value.code == "history-session-actions"
    drafted = copy.deepcopy(record)
    drafted["histories"][1]["paused"]["draft"] = {"colors": "d" * 64}
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.validate_session(drafted)
    assert refused.value.code == "history-session-paused-draft"


def _stale_edit(record: dict[str, Any], change: Any) -> dict[str, Any]:
    edited = copy.deepcopy(record)
    change(edited["stale"][0], edited)
    return edited


STALE_RULES = [
    pytest.param(lambda entry, _: entry.__setitem__("history", "t-00000000-0000-4000-8000-000000000000"),
                 "history-stale-owner", id="history"),
    pytest.param(lambda entry, _: entry.__setitem__("step", "s9"),
                 "history-stale-step-path", id="off-path"),
    pytest.param(lambda entry, record: record["stale"].append(copy.deepcopy(entry)),
                 "history-stale-order", id="twice"),
    pytest.param(lambda entry, _: entry.__setitem__("inputs", []), "history-stale-inputs", id="no-input"),
    pytest.param(lambda entry, _: entry["inputs"].append({**entry["inputs"][0], "input": "cells"}),
                 "history-stale-inputs-order", id="order"),
    pytest.param(lambda entry, _: entry["inputs"].__setitem__(0, {**entry["inputs"][0], "input": "camera"}),
                 "history-stale-input-read", id="not-read"),
    pytest.param(lambda entry, _: entry["inputs"][0].__setitem__("during", True),
                 "history-stale-cause-order", id="during"),
    pytest.param(lambda entry, _: entry["inputs"][0].__setitem__("cause", "s4"),
                 "history-stale-cause-path", id="own-cause"),
    pytest.param(lambda entry, _: entry.__setitem__("cause", "s5"),
                 "history-stale-cause", id="cause"),
]


@pytest.mark.parametrize(("change", "code"), STALE_RULES)
def test_a_session_names_stale_steps_that_hold_on_its_histories(change: Any, code: str) -> None:
    session, histories = _golden_records()
    record = _session_record(session, histories)
    rules.validate_session(record)
    assert [entry["step"] for entry in record["stale"]] == ["s4"]
    with pytest.raises(rules.HistoryModelError) as refused:
        rules.validate_session(_stale_edit(record, change))
    assert refused.value.code == code
