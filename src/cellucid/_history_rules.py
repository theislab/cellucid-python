"""
The history's rules, as the web app keeps them (``app/history/model.js``).

Every record a session file holds is checked here before anything reads it:
its shape against the model's field table (``_history_model.FIELDS``,
generated from ``history_model.schema.json``), then the rules the types cannot
say (who acted, a step's own rules by its kind, a squashed step's, a group's,
a turn's, a journal entry's, and a history's whole tree: one root, branches
that are lines from their fork step to their tip, groups that are runs of
consecutive steps holding whole turns, unique names, the head on the active
branch's path, every note and turn accounted for; and what a session's scope
says it holds). The messages are the web app's, word for word: a reader says
them after "This session file is damaged: ". One names its reader's own call
instead of the agents' tool (:func:`no_step`: ``History.steps``, where the web
app says ``history_get``).

Names (branches, groups, histories, bookmarks) follow the model's rule: a
name's stored form is NFC with the model's white space trimmed and each inner
run one space (:func:`normalize_name`), its key that form lower-cased then NFC
again (:func:`name_key`); a branch, group or history cannot be named like an
id of its kind.
"""

from __future__ import annotations

import json
import math
import numbers
import re
import unicodedata
from collections.abc import Callable, Iterable, Mapping, Sequence
from typing import Any, TypeVar

import numpy as np

from . import _history_model as model
from ._refusal import CodedError
from .session_codecs import MAX_SAFE_INTEGER


class HistoryModelError(CodedError, TypeError):
    """A record that breaks the history model; the message names the path and the rule.

    ``code`` names the rule, as the web app's history model names the same one
    (``"history-id-form"``, ``app/history/model.js``), so a session file the
    two refuse is refused by the same code.
    """


class SessionFileError(CodedError, ValueError):
    """A session file :func:`cellucid.read_session` refuses, or a history,
    branch, step, group or turn asked of one that it does not hold, and why.

    ``code`` names the rule, as the web app names it
    (``"session-chunk-twice"``, ``"history-unknown-field"``,
    ``"bundle-signature"``, ``"no-such-step"``), so the web app,
    cellucid-python and cellucid-r refuse one file by the same code; a rule
    only the packages check has a code of theirs (``"session-too-deep"``).
    The message is the sentence the person reads. It stands beside the
    history's rules because the reader (:mod:`cellucid.session`) and the
    history it reads (:mod:`cellucid.history`) both raise it.
    """


def _fail(code: str, message: str) -> HistoryModelError:
    return HistoryModelError(code, message)


_ID_PATTERNS = {kind: re.compile(pattern) for kind, pattern in model.ID_PATTERNS.items()}
_HASH = re.compile(model.VALUE_HASH_PATTERN)
_WHITE = "".join(chr(code) for code in model.NAME_WHITE_SPACE)
_WHITE_RUN = re.compile(f"[{re.escape(_WHITE)}]+")
_WHITE_EDGES = re.compile(f"^[{re.escape(_WHITE)}]+|[{re.escape(_WHITE)}]+$")
_CONTROL = re.compile("[\u0000-\u001f\u007f-\u009f]")
_ID_EXAMPLES = {
    "history": "t-0b7c6f0e-3c1a-4a52-9d1e-5f2b8c4a7e10", "step": "s12", "branch": "b3", "group": "g1", "note": "n4",
    "journal": "j2",
}


def id_number(identifier: str) -> int:
    """The number of an id (``s12`` -> 12)."""
    return int(identifier[1:])


def is_id(kind: str, value: Any) -> bool:
    """Whether ``value`` is an id of ``kind`` (step, branch, group, note, journal, history)."""
    return isinstance(value, str) and _ID_PATTERNS[kind].fullmatch(value) is not None


# ---------------------------------------------------------------------------
# Names


def normalize_name(text: str) -> str:
    """A name in its stored form: NFC, white space trimmed, each inner run one space."""
    if not isinstance(text, str):
        raise _fail("history-name-text", "A name is text")
    return _WHITE_RUN.sub(" ", _WHITE_EDGES.sub("", unicodedata.normalize("NFC", text)))


def name_key(text: str) -> str:
    """A name's key, what uniqueness compares: its stored form lower-cased, then NFC."""
    return unicodedata.normalize("NFC", normalize_name(text).lower())


_ID_LIKE: dict[str, re.Pattern[str] | None] = {
    "branch": _ID_PATTERNS["branch"], "group": _ID_PATTERNS["group"], "history": _ID_PATTERNS["history"], "bookmark": None,
}


def name_problem(kind: str, text: str) -> str | None:
    """Why ``text`` cannot name a ``kind`` (branch, group, history, bookmark), or None."""
    if kind not in _ID_LIKE:
        raise _fail("history-name-kind", f'There is no kind of name "{kind}"')
    name = normalize_name(text)
    if not name:
        return f"A {kind} needs a name."
    if _CONTROL.search(name):
        return f"A {kind} name cannot hold control characters."
    pattern = _ID_LIKE[kind]
    if pattern is not None and pattern.fullmatch(name_key(name)):
        return f'A {kind} cannot be called "{name}": that is the form of a {kind} id. Choose another name.'
    return None


# ---------------------------------------------------------------------------
# Category labels


def category_label_text(value: Any) -> str:
    """A category label's text: how an apply names a category of a column
    (the model's ``x-categoryLabels``, the web app's ``categoryLabelText``).

    A rename, a merge or a recolor names the category whose label reads the
    same, whether the column holds it as text, a number or a flag. Text is
    itself; a flag is ``true`` or ``false``; an integer of an integer type is
    its decimal digits; any other number is JavaScript's ``Number::toString``
    of the double (``0.1``, ``1e-7``, ``1e+21``, ``2`` for ``2.0``), as the
    viewer shows it. A label of no such type (a pandas category of another
    kind, which the viewer does not read) is its ``str()``.
    """
    if isinstance(value, str):
        return value
    if isinstance(value, bool | np.bool_):
        return "true" if value else "false"
    if isinstance(value, numbers.Integral):
        return str(int(value))
    if isinstance(value, numbers.Real):
        number = float(value)
        if math.isnan(number):
            return "NaN"
        if math.isinf(number):
            return "Infinity" if number > 0 else "-Infinity"
        # The session reader imports these rules: its JSON number writer is read here, when a label is named.
        from .session import _js_number

        return _js_number(number)
    return str(value)


# ---------------------------------------------------------------------------
# The order the work was computed in


_StepT = TypeVar("_StepT", bound=model.Step)


def as_computed(path: Sequence[_StepT]) -> tuple[_StepT, ...]:
    """The steps of a path, as recorded, in the order the work was computed
    (the model's ``x-stepOrder``, the web app's ``asComputed``): a step whose
    result was prepared before it landed stands right after the last step
    numbered no higher than its ``read_at``, several there as they were
    recorded, and no earlier than after the last squashed step or outside
    change before it that changed a domain it changes."""
    places = []
    for index, step in enumerate(path):
        after = index - 1
        if step.read_at is not None:
            read = id_number(step.read_at)
            while after >= 0 and id_number(path[after].id) > read:
                if path[after].kind != "action" and set(path[after].touches) & set(step.touches):
                    break
                after -= 1
        places.append((after, after == index - 1, index))
    return tuple(path[index] for _, _, index in sorted(places))


# ---------------------------------------------------------------------------
# The same numbers


def same_numbers(a: np.ndarray, b: np.ndarray) -> bool:
    """Whether two arrays of numbers hold the same numbers (the model's
    ``x-sameNumbers``, the web app's ``sameNumbers``): of one kind, at any
    width, value for value. Floats (NaN as NaN) are one kind, integers of any
    width and sign another; a float and an integer are never the same."""
    kinds = {np.dtype(a.dtype).kind, np.dtype(b.dtype).kind}
    if a.shape != b.shape or not (kinds <= {"f"} or kinds <= {"i", "u"}):
        return False
    return bool(np.array_equal(a, b, equal_nan="f" in kinds))


def quoted_list(items: Sequence[str]) -> str:
    """``"a", "b" and "c"`` (``quotedList`` in ``model.js``)."""
    quoted = [f'"{item}"' for item in items]
    return "".join(quoted) if len(quoted) <= 1 else f"{', '.join(quoted[:-1])} and {quoted[-1]}"


def no_branch(ref: str, names: Sequence[str]) -> str:
    return f'There is no branch "{ref}"; the branches are {quoted_list(names)}.'


def no_history(ref: str, names: Sequence[str]) -> str:
    return f'There is no history "{ref}"; the histories are {quoted_list(names)}.'


def no_step(step: str, history: str) -> str:
    """The web app's ``noStep`` with this package's call in place of the
    agents' ``history_get``: a session read here lists its steps with
    :attr:`cellucid.history.History.steps` (cellucid-r: ``cellucid_steps()``)."""
    return f'There is no step "{step}" in the history "{history}"; History.steps lists its steps.'


def no_group(ref: str, names: Sequence[str]) -> str:
    if not names:
        return f'There is no group "{ref}"; the history has no group.'
    return f'There is no group "{ref}"; the groups are {quoted_list(names)}.'


# ---------------------------------------------------------------------------
# Shapes, from the field table


def _expected(spec: Mapping[str, Any]) -> str:
    kind = spec["type"]
    if kind == "text":
        base = "a non-empty text"
    elif kind == "string":
        base = f"text of the form {spec['pattern']}" if spec.get("pattern") else "text"
    elif kind == "name":
        base = "a name in its stored form (NFC, trimmed, single-spaced)"
    elif kind == "time":
        base = "a time in milliseconds since 1970 or null"
    elif kind == "boolean":
        base = "true or false"
    elif kind == "hash":
        base = "a value hash (64 lower-case hex digits)"
    elif kind == "id":
        base = f'a {spec["kind"]} id like "{_ID_EXAMPLES[spec["kind"]]}"'
    elif kind == "integer":
        base = (
            f"a whole number from {spec['minimum']}" if spec.get("maximum") is None
            else f"a whole number from {spec['minimum']} to {spec['maximum']}"
        )
    elif kind == "number":
        base = f"a number from {spec['minimum']}"
    elif kind == "enum":
        base = f"one of {', '.join(json.dumps(value) for value in spec['values'])}"
    elif kind == "array":
        base = "a list"
    elif kind == "pair":
        base = "a pair"
    elif kind == "record":
        base = f"a {spec['name']} record"
    elif kind == "object":
        base = "a record"
    else:
        base = "a value"
    return f"{base} or null" if spec.get("nullable") and kind != "time" else base


def _is_number(value: Any) -> bool:
    return isinstance(value, int | float) and not isinstance(value, bool)


def _is_safe_integer(value: Any) -> bool:
    if isinstance(value, bool):
        return False
    if isinstance(value, int):
        return abs(value) <= MAX_SAFE_INTEGER
    return isinstance(value, float) and math.isfinite(value) and value.is_integer() and abs(value) <= MAX_SAFE_INTEGER


def _item_path(path: str, item: Any, index: int) -> str:
    if isinstance(item, dict) and isinstance(item.get("id"), str):
        return f"{path}[{json.dumps(item['id'], ensure_ascii=False)}]"
    return f"{path}[{index}]"


def check_value(spec: Mapping[str, Any], value: Any, path: str) -> None:
    """One field's value against its spec (``checkValue``)."""
    kind = spec["type"]
    if value is None and (spec.get("nullable") or kind in ("time", "json")):
        return

    def wrong() -> HistoryModelError:
        return _fail("history-value", f"{path} must be {_expected(spec)}")

    if kind == "text":
        if not isinstance(value, str) or not value:
            raise wrong()
    elif kind == "string":
        pattern = spec.get("pattern")
        if not isinstance(value, str) or (pattern and re.search(pattern, value) is None):
            raise wrong()
    elif kind == "name":
        if not isinstance(value, str) or not value or normalize_name(value) != value:
            raise wrong()
    elif kind == "time":
        if not _is_number(value) or not math.isfinite(value):
            raise wrong()
    elif kind == "boolean":
        if not isinstance(value, bool):
            raise wrong()
    elif kind == "hash":
        if not isinstance(value, str) or _HASH.fullmatch(value) is None:
            raise wrong()
    elif kind == "id":
        if not is_id(spec["kind"], value):
            raise wrong()
    elif kind == "integer":
        maximum = spec.get("maximum")
        if not _is_safe_integer(value) or value < spec["minimum"] or (maximum is not None and value > maximum):
            raise wrong()
    elif kind == "number":
        if not _is_number(value) or not math.isfinite(value) or value < spec["minimum"]:
            raise wrong()
    elif kind == "enum":
        if isinstance(value, bool) or value not in spec["values"]:
            raise wrong()
    elif kind == "array":
        if not isinstance(value, list):
            raise wrong()
        for index, item in enumerate(value):
            check_value(spec["item"], item, _item_path(path, item, index))
    elif kind == "pair":
        if not isinstance(value, list) or len(value) != 2:
            raise wrong()
        for index, (item_spec, item) in enumerate(zip(spec["items"], value, strict=True)):
            check_value(item_spec, item, f"{path}[{index}]")
    elif kind == "record":
        check_record(spec["name"], value, path)
    elif kind == "object":
        if not isinstance(value, dict):
            raise wrong()
    elif kind == "json":
        return
    else:
        raise _fail("history-spec", f"{path} has an unknown spec")


def check_record(name: str, value: Any, path: str) -> None:
    """A record's shape: exactly its fields, each its type (``checkRecord``)."""
    fields = model.FIELDS[name]
    if not isinstance(value, dict):
        raise _fail("history-record", f"{path} must be a {name} record")
    known = {key for key, _, _, _ in fields}
    for key in value:
        if key not in known:
            raise _fail("history-unknown-field", f'{path} has an unknown field "{key}"')
    for key, _, spec, optional in fields:
        if key not in value:
            if optional:
                continue
            raise _fail("history-missing-field", f'{path} lacks "{key}"')
        check_value(spec, value[key], f"{path}.{key}")


# ---------------------------------------------------------------------------
# Record rules


def check_by(by: Mapping[str, Any], path: str) -> None:
    origin = by["origin"]
    if (origin == "agent") != (by["agent"] is not None):
        raise _fail("history-by-agent", f'{path} names an agent exactly when its origin is "agent"')
    if by["model"] is not None and origin != "agent":
        raise _fail("history-by-model", f"{path} names a model only for an agent")
    if (origin == "host") != (by["host"] is not None):
        raise _fail("history-by-host", f'{path} names a host exactly when its origin is "host"')
    if by["turn"] is not None and origin not in ("agent", "host"):
        raise _fail("history-by-turn", f"{path} belongs to a turn only for an agent or a host")


def same_by(a: Mapping[str, Any], b: Mapping[str, Any]) -> bool:
    return all(a[key] == b[key] for key, _, _, _ in model.FIELDS["By"])


def _check_note(note: Mapping[str, Any], path: str) -> None:
    check_by(note["by"], f"{path}.by")
    if note["fromReply"] and note["by"]["origin"] != "agent":
        raise _fail("history-note-from-reply", f"{path} is from an agent's reply only when an agent is its author")


def _check_notes(notes: Sequence[Mapping[str, Any]], path: str) -> None:
    for note in notes:
        _check_note(note, f"{path}[{json.dumps(note['id'])}]")


def _same_keys(record: Mapping[str, Any], keys: Iterable[str]) -> bool:
    return sorted(record) == sorted(keys)


def check_step_rules(step: Mapping[str, Any], path: str) -> None:
    """One step's own rules, whatever tree it is in (``checkStepRules``)."""
    check_by(step["by"], f"{path}.by")
    _check_notes(step["notes"], f"{path}.notes")
    number = id_number(step["id"])
    if len(set(step["children"])) != len(step["children"]):
        raise _fail("history-step-children-twice", f"{path} lists a child twice")
    if any(id_number(child) <= number for child in step["children"]):
        raise _fail("history-step-child-order", f"{path} has a child numbered before it")
    if step["at"] is not None and step["until"] is not None and step["until"] < step["at"]:
        raise _fail("history-step-time-order", f"{path} ends (until) before it starts (at)")
    if step["status"] == "unapplicable" and step["reason"] is None:
        raise _fail("history-step-reason", f"{path} no longer applies and must say why (reason)")
    kind = step["kind"]
    if (step["parent"] is None) != (kind == "root"):
        raise _fail("history-step-root-kind", f'{path} is the root (kind "root") exactly when it has no parent')
    if (kind == "squashed") != (step["squashed"] is not None):
        raise _fail("history-step-squashed", f"{path} says what it stands for (squashed) exactly when it is squashed")
    if kind != "action" and step["v"] is not None:
        raise _fail("history-step-version-kind", f"{path} records a parameters version (v) only for an action")
    if step["parent"] is None:
        if step["id"] != model.ROOT_STEP_ID:
            raise _fail("history-step-root-id", f"{path} has no parent, and only the root ({model.ROOT_STEP_ID}) has none")
        if (
            step["type"] is not None or step["params"] is not None or step["code"] is not None or step["touches"]
            or step["before"] or step["reads"] or step["readAt"] is not None or step["outcome"] is not None or step["coalesceKey"] is not None
            or step["replayOf"] is not None or step["merged"] != 1 or step["ms"] is not None
            or step["status"] != "applied" or step["reason"] is not None or step["group"] is not None
            or "sentence" in step or "views" in step
        ):
            raise _fail("history-step-root-action", f"{path} is the root and records no action")
        return
    if id_number(step["parent"]) >= number:
        raise _fail("history-step-parent-order", f"{path} is numbered before its parent")
    if step["readAt"] is not None and (kind != "action" or id_number(step["readAt"]) >= number):
        raise _fail(
            "history-step-read-at", f"{path} read its inputs (readAt) at a step numbered before it, and only an action says so"
        )
    if (kind == "outside") != (step["type"] == model.OUTSIDE_CHANGE_TYPE):
        raise _fail(
            "history-step-outside-kind", f'{path} is of kind "outside" exactly when it is a change made outside an action ({model.OUTSIDE_CHANGE_TYPE})'
        )
    if (step["type"] == model.OUTSIDE_CHANGE_TYPE) != (step["by"]["origin"] == "outside"):
        raise _fail(
            "history-step-outside-by", f'{path} is by "outside" exactly when it is a change made outside an action ({model.OUTSIDE_CHANGE_TYPE})'
        )
    if kind == "squashed":
        if (
            step["type"] is not None or step["params"] is not None or step["code"] is not None
            or step["coalesceKey"] is not None or step["replayOf"] is not None
        ):
            raise _fail(
                "history-step-squashed-action", f"{path} is squashed and records no action of its own (type, params, code, coalesceKey and replayOf null)"
            )
        check_squash_rules(step["squashed"], f"{path}.squashed")
    else:
        if step["type"] is None:
            raise _fail("history-step-action-type", f"{path} names no action")
        if step["params"] is None:
            raise _fail("history-step-action-params", f"{path} records an action and its parameters (params)")
    if kind == "action" and step["v"] is None:
        raise _fail("history-step-action-version", f"{path} records the version of its action's parameters (v)")
    for key in ("sentence", "views"):
        if (kind == "action") != (key in step):
            raise _fail("history-step-action-fields", f"{path} holds {key} exactly when it records an action")
    if len(set(step["touches"])) != len(step["touches"]):
        raise _fail("history-step-touches-twice", f"{path} lists a touched domain twice")
    ordered = [domain for domain in model.DOMAINS if domain in step["touches"]]
    if ordered != list(step["touches"]):
        raise _fail("history-step-touches-order", f"{path} lists its touched domains out of domain order")
    if not _same_keys(step["before"], step["touches"]) or not _same_keys(step["after"], step["touches"]):
        raise _fail("history-step-touches-values", f"{path} must hold a value before and after for exactly the domains it touches")


def check_squash_rules(squash: Mapping[str, Any], path: str) -> None:
    """What a squashed step stands for (``checkSquashRules``)."""
    counted = squash["cause"] in ("steps", "clear")
    if counted != (squash["count"] is not None):
        raise _fail("history-squash-count", f"{path} counts the steps it replaced (count) exactly when they were recorded and shown (steps, clear)")
    if (squash["cause"] == "share") != (len(squash["by"]) == 0):
        raise _fail("history-squash-by", f"{path} names who acted (by) exactly unless it is a shared state")
    _check_distinct_bys(squash["by"], f"{path}.by")
    notes, bookmarks = squash["carried"]["notes"], squash["carried"]["bookmarks"]
    if squash["cause"] != "steps" and (notes or bookmarks):
        raise _fail("history-squash-carried", f"{path} carries notes or bookmarks only for squashed steps (cause steps)")
    if len(set(notes)) != len(notes):
        raise _fail("history-squash-carried-twice", f"{path}.carried names a note twice")
    if len({name_key(name) for name in bookmarks}) != len(bookmarks):
        raise _fail("history-squash-carried-twice", f"{path}.carried names a bookmark twice")


def _check_distinct_bys(bys: Sequence[Mapping[str, Any]], path: str) -> None:
    for index, by in enumerate(bys):
        check_by(by, f"{path}[{index}]")
    for index in range(1, len(bys)):
        if any(same_by(other, bys[index]) for other in bys[:index]):
            raise _fail("history-by-twice", f"{path} names one author twice")


def _check_pause_rules(pause: Mapping[str, Any], path: str) -> None:
    """A history's paused recording (``checkPauseRules``)."""
    if not pause["by"]:
        raise _fail("history-pause-by", f"{path} names who paused it (by)")
    _check_distinct_bys(pause["by"], f"{path}.by")


def _step_count(step: Mapping[str, Any]) -> int:
    """How many recorded steps a step stands for: a squashed step its count (one when none was recorded), any other one."""
    if step["kind"] == "squashed" and step["squashed"]["count"] is not None:
        return int(step["squashed"]["count"])
    return 1


def _check_squash_entry(entry: Mapping[str, Any], path: str) -> None:
    """A squash's journal entry held to the squash rules (``checkSquashEntry``): the
    squashed step takes the id of the range's last step; the range is one line
    of one branch; its count adds up what it replaced; the replaced steps'
    notes and bookmarks are carried; it stays inside one group or leaves none."""
    was = {step["id"]: step for step in entry["before"]["steps"]}
    made = [
        step for step in entry["after"]["steps"]
        if step["kind"] == "squashed" and step["squashed"]["cause"] == "steps" and (
            step["id"] not in was or was[step["id"]]["kind"] != "squashed" or was[step["id"]]["squashed"] != step["squashed"]
        )
    ]
    if len(made) != 1:
        raise _fail("history-squash-made", f"{path} makes exactly one squashed step (cause steps)")
    squashed = made[0]
    kept = {step["id"] for step in entry["after"]["steps"]}
    replaced = [step for step in entry["before"]["steps"] if step["id"] not in kept or step["id"] == squashed["id"]]
    last = next((step for step in replaced if step["id"] == squashed["id"]), None)
    if last is None or any(id_number(step["id"]) > id_number(squashed["id"]) for step in replaced):
        raise _fail("history-squash-id", f"{path}: the squashed step takes the id of the last step it replaced")
    ordered = sorted(replaced, key=lambda step: id_number(step["id"]))
    if any(step["branch"] != squashed["branch"] or (index > 0 and step["parent"] != ordered[index - 1]["id"])
           for index, step in enumerate(ordered)):
        raise _fail("history-squash-run", f"{path} replaces consecutive steps of one branch")
    if squashed["parent"] != ordered[0]["parent"] or list(squashed["children"]) != list(last["children"]):
        raise _fail("history-squash-links", f"{path}: the squashed step keeps the first replaced step's parent and the last one's children")
    if squashed["squashed"]["count"] != sum(_step_count(step) for step in replaced):
        raise _fail("history-squash-count-sum", f"{path}: its count adds up the steps it replaced (a squashed one counts its own)")
    notes = [
        note for step in replaced
        for note in [*(item["id"] for item in step["notes"]), *(step["squashed"]["carried"]["notes"] if step["kind"] == "squashed" else [])]
    ]
    bookmarks = [
        name for step in replaced
        for name in [*([] if step["bookmark"] is None else [step["bookmark"]]),
                     *(step["squashed"]["carried"]["bookmarks"] if step["kind"] == "squashed" else [])]
    ]
    own = {note["id"] for note in squashed["notes"]}
    if any(note not in own for note in notes) or sorted(set(notes)) != sorted(squashed["squashed"]["carried"]["notes"]):
        raise _fail("history-squash-notes", f"{path}: the notes of the steps it replaced are carried by the squashed step")
    if sorted(bookmarks) != sorted(squashed["squashed"]["carried"]["bookmarks"]):
        raise _fail("history-squash-bookmarks", f"{path}: the bookmarks of the steps it replaced are carried by the squashed step")
    groups = {step["group"] for step in replaced}
    if squashed["group"] is not None and groups != {squashed["group"]}:
        raise _fail("history-squash-groups", f"{path}: a squash inside a group keeps it, and one that covers whole groups leaves none")


def check_group_rules(group: Mapping[str, Any], path: str) -> None:
    """A group's own rules (``checkGroupRules``)."""
    check_by(group["by"], f"{path}.by")
    _check_notes(group["notes"], f"{path}.notes")


def _check_turn_rules(turn: Mapping[str, Any], path: str) -> None:
    check_by(turn["by"], f"{path}.by")
    if turn["by"]["origin"] not in ("agent", "host"):
        raise _fail("history-turn-origin", f"{path} is an agent's or a notebook's")
    if turn["by"]["turn"] != turn["id"]:
        raise _fail("history-turn-id", f"{path}.by.turn must be the turn's own id")
    if turn["startedAt"] is not None and turn["endedAt"] is not None and turn["endedAt"] < turn["startedAt"]:
        raise _fail("history-turn-time-order", f"{path} ends before it starts")
    _check_notes(turn["notes"], f"{path}.notes")


def _check_start_rules(start: Mapping[str, Any], path: str) -> None:
    replay = start["kind"] == "replay"
    linked = replay or start["kind"] == "import"
    if linked != (start["from"] is not None):
        raise _fail("history-start-from", f"{path} names where it comes from (from) exactly for a replay or an import")
    if replay != (start["report"] is not None):
        raise _fail("history-start-report", f"{path} keeps a report exactly for a replay")
    if not replay and start["mapping"] is not None:
        raise _fail("history-start-mapping", f"{path} keeps a name mapping only for a replay")
    if start["kind"] == "import" and start["from"]["file"] is None:
        raise _fail("history-start-import-file", f"{path} of an import names its file")


def _check_patch_rules(patch: Mapping[str, Any], path: str) -> None:
    for step in patch["steps"]:
        check_step_rules(step, f"{path}.steps[{json.dumps(step['id'])}]")
    for branch in patch["branches"]:
        check_by(branch["by"], f"{path}.branches[{json.dumps(branch['id'])}].by")
        _check_notes(branch["notes"], f"{path}.branches[{json.dumps(branch['id'])}].notes")
    for group in patch["groups"]:
        check_group_rules(group, f"{path}.groups[{json.dumps(group['id'])}]")
    for index, membership in enumerate(patch["memberships"]):
        if id_number(membership["from"]) > id_number(membership["to"]):
            raise _fail("history-membership-order", f"{path}.memberships[{index}] runs from a later step to an earlier one")
    if len({membership["group"] for membership in patch["memberships"]}) != len(patch["memberships"]):
        raise _fail("history-membership-twice", f"{path}.memberships names one group twice")
    for turn in patch["turns"]:
        _check_turn_rules(turn, f"{path}.turns[{json.dumps(turn['id'])}]")
    for kind in ("steps", "branches", "groups", "turns"):
        ids = [item["id"] for item in patch[kind]]
        if len(set(ids)) != len(ids):
            raise _fail("history-patch-record-twice", f"{path}.{kind} holds one record twice")


def _check_journal_rules(entry: Mapping[str, Any], path: str) -> None:
    check_by(entry["by"], f"{path}.by")
    if entry["purged"] != (entry["before"] is None) or entry["purged"] != (entry["after"] is None):
        raise _fail("history-journal-purge", f"{path} keeps what it replaced and made (before, after) exactly until it is purged")
    if entry["purged"]:
        return
    _check_patch_rules(entry["before"], f"{path}.before")
    _check_patch_rules(entry["after"], f"{path}.after")
    if not _same_keys(entry["before"]["history"], entry["after"]["history"]):
        raise _fail("history-journal-history-fields", f"{path} must replace the same history fields it puts back")
    if entry["op"].startswith("group.") and (entry["before"]["steps"] or entry["after"]["steps"]):
        raise _fail("history-journal-group-steps", f"{path} records which steps a group held (memberships), never the steps")
    if entry["op"] == "squash":
        _check_squash_entry(entry, path)


def _in_id_order(items: Sequence[Mapping[str, Any]]) -> bool:
    return all(id_number(items[index - 1]["id"]) < id_number(items[index]["id"]) for index in range(1, len(items)))


def _check_unique_names(
    items: Iterable[Mapping[str, Any]],
    kind: str,
    label: Callable[[Mapping[str, Any]], str],
    name_of: Callable[[Mapping[str, Any]], str | None],
    path: str,
) -> None:
    seen: dict[str, Mapping[str, Any]] = {}
    for item in items:
        name = name_of(item)
        if name is None:
            continue
        problem = name_problem(kind, name)
        if problem is not None:
            raise _fail("history-name-form", f"{path}: {problem}")
        key = name_key(name)
        if key in seen:
            raise _fail("history-name-shared", f'{path}: {label(seen[key])} and {label(item)} share the name "{name}"')
        seen[key] = item


def check_history_rules(history: Mapping[str, Any], path: str) -> Mapping[str, Any]:
    """A history's rules beyond its records' shapes (``checkHistoryRules``)."""
    where = f'{path} "{history["id"]}"'
    check_by(history["by"], f"{path}.by")
    _check_start_rules(history["start"], f"{path}.start")
    if history["removed"] is not None:
        check_by(history["removed"]["by"], f"{path}.removed.by")
    _check_notes(history["notes"], f"{path}.notes")

    steps: dict[str, Mapping[str, Any]] = {}
    for step in history["steps"]:
        if step["id"] in steps:
            raise _fail("history-id-twice", f'{where} holds the step "{step["id"]}" twice')
        steps[step["id"]] = step
        check_step_rules(step, f"{path}.steps[{json.dumps(step['id'])}]")
        if id_number(step["id"]) >= history["nextStep"]:
            raise _fail("history-id-past-next", f'{where}: step "{step["id"]}" is numbered past nextStep')
    if not _in_id_order(history["steps"]):
        raise _fail("history-id-order", f"{where} lists its steps out of id order")
    if history["rootId"] != model.ROOT_STEP_ID:
        raise _fail("history-root-id", f"{where}'s root must be {model.ROOT_STEP_ID}")
    root = steps.get(model.ROOT_STEP_ID)
    if root is None:
        raise _fail("history-root-missing", f"{where} has no root step {model.ROOT_STEP_ID}")
    if not same_by(root["by"], history["by"]):
        raise _fail("history-root-by", f"{where}'s root is by whoever started it (its by)")
    for step in history["steps"]:
        if step["parent"] is not None:
            parent = steps.get(step["parent"])
            if parent is None or step["id"] not in parent["children"]:
                raise _fail("history-step-parent-link", f'{where}: step "{step["id"]}" and its parent disagree')
        for child in step["children"]:
            found = steps.get(child)
            if found is None or found["parent"] != step["id"]:
                raise _fail("history-step-child-link", f'{where}: step "{step["id"]}" lists a child that is not its own')

    branches: dict[str, Mapping[str, Any]] = {}
    for branch in history["branches"]:
        if branch["id"] in branches:
            raise _fail("history-id-twice", f'{where} holds the branch "{branch["id"]}" twice')
        branches[branch["id"]] = branch
        check_by(branch["by"], f"{path}.branches[{json.dumps(branch['id'])}].by")
        _check_notes(branch["notes"], f"{path}.branches[{json.dumps(branch['id'])}].notes")
        if id_number(branch["id"]) >= history["nextBranch"]:
            raise _fail("history-id-past-next", f'{where}: branch "{branch["id"]}" is numbered past nextBranch')
    if not _in_id_order(history["branches"]):
        raise _fail("history-id-order", f"{where} lists its branches out of id order")
    _check_unique_names(history["branches"], "branch", lambda item: f'branch "{item["id"]}"', lambda item: item["name"], where)
    own_steps: dict[str, list[Mapping[str, Any]]] = {branch_id: [] for branch_id in branches}
    for step in history["steps"]:
        own = own_steps.get(step["branch"])
        if own is None:
            raise _fail("history-step-branch", f'{where}: step "{step["id"]}" is on the branch "{step["branch"]}", which it does not hold')
        own.append(step)
    root_branches = [branch for branch in history["branches"] if branch["base"] is None]
    if len(root_branches) != 1:
        raise _fail("history-branch-root", f"{where} must have exactly one branch without a fork step (the one holding the root)")
    if root["branch"] != root_branches[0]["id"]:
        raise _fail("history-branch-root-step", f"{where}: the root must be on the branch without a fork step")
    for branch in history["branches"]:
        label = f'{where}: branch "{branch["id"]}"'
        own = own_steps[branch["id"]]
        if not own:
            raise _fail("history-branch-empty", f"{label} has no step of its own")
        if branch["base"] is not None:
            base = steps.get(branch["base"])
            if base is None:
                raise _fail("history-branch-fork-missing", f"{label} forks from a step the history does not hold")
            if base["branch"] == branch["id"]:
                raise _fail("history-branch-fork-own", f"{label} forks from one of its own steps")
        firsts = [
            step for step in own if step["parent"] is None or steps[step["parent"]]["branch"] != branch["id"]
        ]
        if len(firsts) != 1 or firsts[0]["parent"] != branch["base"]:
            raise _fail("history-branch-line", f"{label}'s steps must form one line starting right after its fork step")
        count = 1
        current = firsts[0]
        while True:
            following = [child for child in current["children"] if steps[child]["branch"] == branch["id"]]
            if len(following) > 1:
                raise _fail("history-branch-line", f'{label} splits at step "{current["id"]}"; a branch is one line')
            if not following:
                break
            current = steps[following[0]]
            count += 1
        if count != len(own):
            raise _fail("history-branch-line", f"{label}'s steps must form one line starting right after its fork step")
        if current["id"] != branch["tip"]:
            raise _fail("history-branch-tip", f'{label}\'s tip must be its last step ("{current["id"]}")')

    head = steps.get(history["headId"])
    if head is None:
        raise _fail("history-head-step", f"{where}'s head is not one of its steps")
    active = branches.get(history["activeBranch"])
    if active is None:
        raise _fail("history-active-branch", f"{where}'s active branch is not one of its branches")
    on_path = False
    walker: Mapping[str, Any] | None = steps[active["tip"]]
    while walker is not None:
        if walker["id"] == head["id"]:
            on_path = True
            break
        walker = None if walker["parent"] is None else steps.get(walker["parent"])
    if not on_path:
        raise _fail("history-head-path", f"{where}'s head must be on its active branch's path")
    if active["archived"] and head["branch"] != active["id"]:
        raise _fail("history-active-archived", f"{where}'s active branch is archived, so the head must be on it")
    main = branches.get(history["mainBranch"])
    if main is None:
        raise _fail("history-main-branch", f"{where}'s main branch is not one of its branches")
    if main["archived"]:
        raise _fail("history-main-archived", f"{where}'s main branch cannot be archived")
    if history["paused"] is not None:
        _check_pause_rules(history["paused"], f"{path}.paused")

    groups: dict[str, list[Mapping[str, Any]]] = {}
    for group in history["groups"]:
        if group["id"] in groups:
            raise _fail("history-id-twice", f'{where} holds the group "{group["id"]}" twice')
        groups[group["id"]] = []
        check_group_rules(group, f"{path}.groups[{json.dumps(group['id'])}]")
        if id_number(group["id"]) >= history["nextGroup"]:
            raise _fail("history-id-past-next", f'{where}: group "{group["id"]}" is numbered past nextGroup')
    if not _in_id_order(history["groups"]):
        raise _fail("history-id-order", f"{where} lists its groups out of id order")
    _check_unique_names(history["groups"], "group", lambda item: f'group "{item["id"]}"', lambda item: item["name"], where)
    for step in history["steps"]:
        if step["group"] is None:
            continue
        members = groups.get(step["group"])
        if members is None:
            raise _fail("history-step-group", f'{where}: step "{step["id"]}" is in the group "{step["group"]}", which it does not hold')
        members.append(step)
    for group_id, members in groups.items():
        if not members:
            raise _fail("history-group-empty", f'{where}: group "{group_id}" has no step')
        # Steps are in id order, and along one branch a child's id is above its parent's.
        for index in range(1, len(members)):
            if members[index]["branch"] != members[0]["branch"] or members[index]["parent"] != members[index - 1]["id"]:
                raise _fail("history-group-run", f"{where}: group \"{group_id}\"'s steps must be consecutive steps of one branch")
    # A group never cuts a run of one turn's consecutive steps on its branch: a turn that
    # acts again after someone else's step starts a new run, which the group need not hold.
    for step in history["steps"]:
        turn_id = step["by"]["turn"]
        if turn_id is None:
            continue
        parent = None if step["parent"] is None else steps.get(step["parent"])
        if parent is not None and parent["branch"] == step["branch"] and parent["by"]["turn"] == turn_id and parent["group"] != step["group"]:
            raise _fail(
                "history-group-turn", f'{where}: a group cuts the run of turn "{turn_id}" between steps "{parent["id"]}" and "{step["id"]}"; '
                "a group holds whole runs of a turn"
            )

    bookmarked = [
        {"id": step["id"], "name": name} for step in history["steps"]
        for name in [*([] if step["bookmark"] is None else [step["bookmark"]]),
                     *(step["squashed"]["carried"]["bookmarks"] if step["kind"] == "squashed" else [])]
    ]
    _check_unique_names(bookmarked, "bookmark", lambda item: f'step "{item["id"]}"', lambda item: item["name"], where)
    for step in history["steps"]:
        if step["kind"] != "squashed":
            continue
        held_notes = {note["id"] for note in step["notes"]}
        if any(note not in held_notes for note in step["squashed"]["carried"]["notes"]):
            raise _fail("history-squash-note-held", f'{where}: step "{step["id"]}" carries a note it does not hold')
    note_ids: set[str] = set()
    every_note = [
        *history["notes"],
        *(note for branch in history["branches"] for note in branch["notes"]),
        *(note for group in history["groups"] for note in group["notes"]),
        *(note for step in history["steps"] for note in step["notes"]),
        *(note for turn in history["turns"] for note in turn["notes"]),
    ]
    for note in every_note:
        if note["id"] in note_ids:
            raise _fail("history-id-twice", f'{where} holds the note "{note["id"]}" twice')
        note_ids.add(note["id"])
        if id_number(note["id"]) >= history["nextNote"]:
            raise _fail("history-id-past-next", f'{where}: note "{note["id"]}" is numbered past nextNote')
    turns: dict[str, Mapping[str, Any]] = {}
    for turn in history["turns"]:
        if turn["id"] in turns:
            raise _fail("history-id-twice", f'{where} holds the turn "{turn["id"]}" twice')
        turns[turn["id"]] = turn
        _check_turn_rules(turn, f"{path}.turns[{json.dumps(turn['id'])}]")
        if turn["branch"] not in branches:
            raise _fail("history-turn-branch", f'{where}: turn "{turn["id"]}" acts on a branch the history does not hold')
    turn_steps: set[str] = set()
    for step in history["steps"]:
        turn_id = step["by"]["turn"]
        if turn_id is None:
            continue
        if turn_id not in turns:
            raise _fail("history-step-turn", f'{where}: step "{step["id"]}" belongs to the turn "{turn_id}", which it does not hold')
        turn_steps.add(turn_id)
    for turn in history["turns"]:
        # A turn that only acted outside the state (a vote published) keeps that on record.
        if turn["id"] not in turn_steps and len(turn["outside"]) == 0:
            raise _fail("history-turn-empty", f'{where}: turn "{turn["id"]}" has no step and did nothing outside the state')

    journal_ids: set[str] = set()
    for entry in history["journal"]:
        if entry["id"] in journal_ids:
            raise _fail("history-id-twice", f'{where} holds the journal entry "{entry["id"]}" twice')
        journal_ids.add(entry["id"])
        if id_number(entry["id"]) >= history["nextJournal"]:
            raise _fail("history-id-past-next", f'{where}: journal entry "{entry["id"]}" is numbered past nextJournal')
        _check_journal_rules(entry, f"{path}.journal[{json.dumps(entry['id'])}]")
    if not _in_id_order(history["journal"]):
        raise _fail("history-id-order", f"{where} lists its journal out of id order")
    if history["removed"] is not None and not any(
        entry["op"] == "remove" and not entry["purged"] for entry in history["journal"]
    ):
        raise _fail("history-removed-journal", f"{where} is removed, so its journal must keep the removal (to restore it)")
    return history


def _check_histories(histories: Sequence[Mapping[str, Any]], active_history: str, path: str) -> None:
    ids: set[str] = set()
    for history in histories:
        check_history_rules(history, "history")
        if history["id"] in ids:
            raise _fail("history-id-twice", f'{path} holds the history "{history["id"]}" twice')
        ids.add(history["id"])
    _check_unique_names(
        [history for history in histories if history["removed"] is None], "history",
        lambda item: f'history "{item["id"]}"', lambda item: item["name"], path,
    )
    active = next((history for history in histories if history["id"] == active_history), None)
    if active is None:
        raise _fail("history-active-unknown", f"{path}'s active history is not one of its histories")
    if active["removed"] is not None:
        raise _fail("history-active-removed", f"{path}'s active history cannot be removed")


def validate_session(session: Mapping[str, Any]) -> Mapping[str, Any]:
    """Check a session file as read: its header records, every history, that
    its scope names exactly the histories it holds, and that the stale steps it
    names hold on those histories (``validateSession``)."""
    check_record("Session", session, "session")
    _check_histories(session["histories"], session["activeHistory"], "session")
    held = [history["id"] for history in session["histories"]]
    if list(session["scope"]["histories"]) != held:
        raise _fail("history-scope-histories", "session.scope must name exactly the histories it holds, in order")
    for entry in session["scope"]["branches"]:
        history = next((candidate for candidate in session["histories"] if candidate["id"] == entry["history"]), None)
        if history is None:
            raise _fail("history-scope-history", f'session.scope names branches of a history it does not hold ("{entry["history"]}")')
        known = {branch["id"] for branch in history["branches"]}
        if any(branch not in known for branch in entry["branches"]):
            raise _fail("history-scope-branch", f'session.scope names a branch the history "{entry["history"]}" does not hold')
    stamps = [(stamp["type"], stamp["version"]) for stamp in session["actions"]]
    if any(index > 0 and stamps[index - 1] >= stamps[index] for index in range(len(stamps))):
        raise _fail("history-session-actions-order", "session.actions must be sorted by type then version, each pair once")
    used: set[str] = set()
    for history in session["histories"]:
        every_step = [
            *history["steps"],
            *(step for entry in history["journal"] if not entry["purged"] for step in [*entry["before"]["steps"], *entry["after"]["steps"]]),
        ]
        used.update(f'{step["type"]}@{step["v"]}' for step in every_step if step["kind"] == "action")
        if history["paused"] is not None and history["paused"]["draft"] is not None:
            raise _fail("history-session-paused-draft", f'session: history "{history["id"]}" keeps a paused draft; a file squashes it into a step first')
    stamped = [f"{kind}@{version}" for kind, version in stamps]
    if len(stamped) != len(used) or any(stamp not in used for stamp in stamped):
        raise _fail("history-session-actions", "session.actions must stamp exactly each action and version its steps use")
    _check_scope_holds(session["scope"], session["histories"])
    validate_carried(session["computed"], session["scope"])
    validate_library_files(session["library"], session["scope"])
    _check_stale(session["stale"], session["histories"])
    return session


def _check_stale(stale: Sequence[Mapping[str, Any]], histories: Sequence[Mapping[str, Any]]) -> None:
    """The stale steps a file names against its histories (``checkStale``):
    grouped by history in the file's order, each step once and in path order,
    applied and on the path to its history's head; each input one the step
    read, once, in the order of ``READ_INPUTS``, its cause on that path
    (before the step exactly when it changed while the step's result was
    computed); the step's cause the earliest of them."""
    order = [history["id"] for history in histories]
    by_id = {history["id"]: history for history in histories}
    last = (-1, -1)
    for index, entry in enumerate(stale):
        where = f"session.stale[{index}]"
        if entry["history"] not in by_id:
            raise _fail("history-stale-owner", f'{where} names a history the file does not hold ("{entry["history"]}")')
        at = order.index(entry["history"])
        if at < last[0]:
            raise _fail("history-stale-order", "session.stale lists its histories in another order than the file holds them")
        history = by_id[entry["history"]]
        steps = {step["id"]: step for step in history["steps"]}
        path: list[Mapping[str, Any]] = []
        current = steps.get(history["headId"])
        while current is not None:
            path.insert(0, current)
            current = None if current["parent"] is None else steps.get(current["parent"])
        depth = {step["id"]: position for position, step in enumerate(path)}
        own = depth.get(entry["step"])
        if own is None:
            raise _fail("history-stale-step-path", f'{where} names step {entry["step"]}, which is not on the path to the head of "{history["id"]}"')
        if at == last[0] and own <= last[1]:
            raise _fail("history-stale-order", f'session.stale lists the steps of "{history["id"]}" more than once or out of path order')
        last = (at, own)
        step = path[own]
        if step["status"] != "applied":
            raise _fail("history-stale-step-applied", f'{where} names step {step["id"]}, which no longer applies')
        if not entry["inputs"]:
            raise _fail("history-stale-inputs", f"{where} names no input that changed")
        ranks = [model.READ_INPUTS.index(item["input"]) for item in entry["inputs"]]
        if any(position > 0 and rank <= ranks[position - 1] for position, rank in enumerate(ranks)):
            raise _fail("history-stale-inputs-order", f"{where} lists its inputs more than once or out of order")
        first: str | None = None
        for item in entry["inputs"]:
            if item["input"] not in step["reads"]:
                raise _fail("history-stale-input-read", f'{where} names {item["input"]}, which step {step["id"]} did not read')
            if item["cause"] is None:
                if item["during"]:
                    raise _fail("history-stale-input-during", f'{where}: {item["input"]} changed while the step was computed, so its cause is a step')
                continue
            position = depth.get(item["cause"])
            if item["input"] == "history" or position is None or position == own:
                raise _fail("history-stale-cause-path", f'{where}: the cause of {item["input"]} is not another step on the path to the head')
            if (position < own) != item["during"]:
                raise _fail("history-stale-cause-order", f'{where}: {item["input"]}\'s cause comes {"after" if item["during"] else "before"} the step')
            if first is None or position < depth[first]:
                first = item["cause"]
        if entry["cause"] != first:
            raise _fail("history-stale-cause", f"{where}'s cause must be the earliest of its inputs' causes")


#: The slots whose rows are genes, and whether they are the raw matrix's (the web app's ``element-slots.js``).
_GENE_SLOTS = {"var": False, "varm": False, "raw.var": True, "raw.varm": True}


def gene_axis(slot: str, modality: str | None) -> str | None:
    """The gene axis an element of ``slot`` lies on, as a session names it
    (``data/anndata/var-axes.js`` ``geneAxisOfElement``): ``X`` or ``raw``,
    ``mod/<modality>`` or ``mod/<modality>/raw`` for a modality's; None for an
    element that is not on the genes."""
    if slot not in _GENE_SLOTS:
        return None
    if modality is None:
        return "raw" if _GENE_SLOTS[slot] else "X"
    return f"mod/{modality}/raw" if _GENE_SLOTS[slot] else f"mod/{modality}"


def validate_carried(carried: Mapping[str, Any], scope: Mapping[str, Any]) -> None:
    """Check the computed results a file names (``ComputedCarried``) against
    what it shares (``validateCarried``): each result once by each code, in
    the order of their ids and codes, with each element once; its values are carried for every
    element or for none, and with them the file holds the cells of the scope
    their rows are and the digest of every gene axis they lie on; a file of
    steps only names none."""
    check_record("ComputedCarried", carried, "session.computed")
    if scope["content"] == "steps" and (carried["results"] or carried["scopes"]):
        raise _fail("history-computed-scope", "session.computed of steps only names no computed result")
    for index, result in enumerate(carried["results"]):
        where = f"session.computed.results[{index}]"
        before = carried["results"][index - 1] if index > 0 else None
        if before is not None and not (before["id"], before["code"]) < (result["id"], result["code"]):
            raise _fail("history-computed-order", "session.computed.results must be sorted by id and code, each once")
        if not result["elements"]:
            raise _fail("history-computed-elements", f"{where} names no element")
        with_values = result["elements"][0]["arrays"] is not None
        if with_values and result["scope"] is not None and result["scope"] not in carried["scopes"]:
            raise _fail("history-computed-scope-held", f"{where} carries values on a scope the file does not hold the cells of")
        seen: set[tuple[Any, str, str]] = set()
        for element in result["elements"]:
            at = (element["modality"], element["slot"], element["key"])
            if at in seen:
                raise _fail("history-computed-element-twice", f'{where} holds {element["slot"]}/{element["key"]} twice')
            seen.add(at)
            if (element["arrays"] is not None) != with_values or (element["literals"] is not None) != with_values:
                raise _fail("history-computed-values", f"{where} carries the values of every element of it, or of none")
            for digest in (element["arrays"] or {}).values():
                if not isinstance(digest, str):
                    raise _fail("history-computed-digest", f'{where} names an array of {element["slot"]}/{element["key"]} without its digest')
    for digest in carried["scopes"].values():
        if not isinstance(digest, str):
            raise _fail("history-computed-scope-digest", "session.computed.scopes must name each scope's cells by the digest of an array")
    axes = {
        gene_axis(element["slot"], element["modality"])
        for result in carried["results"] for element in result["elements"] if element["arrays"] is not None
    } - {None}
    genes = carried["genes"]
    if set(genes) != axes or not all(isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{16}", digest) for digest in genes.values()):
        raise _fail("history-computed-genes", "session.computed.genes must name the digest of every gene axis its values lie on, and no other")


_LIBRARY_ARRAY_RE = re.compile(r"Uint8Array:[1-9][0-9]*:[0-9a-f]{64}")


def validate_library_files(files: Any, scope: Mapping[str, Any]) -> None:
    """Check the person's own files a session carries (``OwnLibraryFile``)
    against what it shares (``validateLibraryFiles``): each once, in the order
    of their digests, the content of each a ``Uint8Array`` with that digest,
    and none where the share left them out."""
    if not isinstance(files, list):
        raise _fail("history-library-list", "session.library must be a list")
    if scope["library"] == "leave-out" and files:
        raise _fail("history-library-scope", "session.library holds files its scope leaves out (library)")
    for index, file in enumerate(files):
        where = f"session.library[{index}]"
        check_record("OwnLibraryFile", file, where)
        if index > 0 and not files[index - 1]["sha256"] < file["sha256"]:
            raise _fail("history-library-order", "session.library must be sorted by digest, each file once")
        if _LIBRARY_ARRAY_RE.fullmatch(file["array"]) is None or not file["array"].endswith(f':{file["sha256"]}'):
            raise _fail("history-library-digest", f"{where} names a content that is not the file's own")


def _check_scope_holds(scope: Mapping[str, Any], histories: Sequence[Mapping[str, Any]]) -> None:
    """What the share chose is what the file holds (``checkScopeHolds``)."""
    if scope["content"] == "steps" and (scope["results"] != "recompute" or scope["intermediates"] != "recompute"):
        raise _fail("history-scope-steps-results", "session.scope of steps only holds no results (results and intermediates are recompute)")
    for history in histories:
        where = f'session: history "{history["id"]}"'
        if not scope["chats"] and history["chats"]:
            raise _fail("history-scope-chats", f"{where} holds conversations its scope leaves out (chats)")
        if not scope["journal"] and history["journal"]:
            raise _fail("history-scope-journal", f"{where} holds Recently deleted, which its scope leaves out (journal)")
        if not scope["notes"]:
            noted = any(
                item["notes"]
                for item in [history, *history["branches"], *history["groups"], *history["steps"], *history["turns"]]
            )
            if noted or any(step["bookmark"] is not None for step in history["steps"]):
                raise _fail("history-scope-notes", f"{where} holds notes or bookmarks its scope leaves out (notes)")
    if scope["content"] != "state":
        return
    if len(histories) != 1 or len(histories[0]["branches"]) != 1:
        raise _fail("history-state-shape", "session.scope of a state holds one history of one branch")
    history = histories[0]
    steps = history["steps"]
    if (
        len(steps) != 2 or steps[1]["kind"] != "squashed" or steps[1]["squashed"]["cause"] != "share"
        or history["headId"] != steps[1]["id"]
    ):
        raise _fail("history-state-steps", "session.scope of a state holds the root and one squashed step (cause share), shown")
    if (
        history["turns"] or history["groups"] or history["notes"] or steps[0]["notes"] or steps[1]["notes"]
        or history["journal"] or history["chats"]
    ):
        raise _fail("history-state-records", "session.scope of a state holds no turn, group, note, journal or conversation")
    # Privacy: a state shared without its history names nobody (no agent, model, notebook, person or turn).
    bys = [history["by"], steps[0]["by"], steps[1]["by"], *([] if history["paused"] is None else history["paused"]["by"])]
    if not all(
        by["origin"] in ("user", "startup") and all(by[key] is None for key in ("agent", "model", "host", "person", "turn"))
        for by in bys
    ):
        raise _fail(
            "history-state-by", "session.scope of a state names nobody: every by is the person or the opening, "
            "with no agent, model, notebook, name or turn"
        )
