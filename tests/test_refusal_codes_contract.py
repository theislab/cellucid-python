"""A test tells a refusal apart by its code, never by the words of its message.

A check that matches a refusal's message (``pytest.raises(..., match="words")``,
``assertRaisesRegex``, ``"words" in str(error)``) breaks whenever the wording
improves, and passes when another refusal happens to share the phrase: the
check cannot say which rule refused. A refusal of the package's own rules
carries a ``code`` that names the rule (:class:`cellucid.SessionFileError`,
:class:`cellucid.ArgumentError`, :class:`cellucid.ViewerError`,
:class:`cellucid.WriteError`,
:class:`cellucid.WebCacheError`, :class:`cellucid.RoundTripError`,
:class:`cellucid.SubsampleError`, :class:`cellucid.jupyter.ProtocolError`,
:class:`cellucid.jupyter.ActionError`,
:class:`cellucid.jupyter.ActionArgumentError`, ``HistoryModelError``,
``DataMappingError``), and its test asserts the code; the words a person
reads are checked once, where they are written.

:func:`phrase_checks` finds every such check in this package's tests: no file
holds one, and there is no list of exceptions. cellucid-r's
``test-refusal-codes.R`` and the web app's
``tests/refusal-codes-contract.test.mjs`` hold the same rule.

A rule the web app holds too has the web app's code, read here from its
protocol document and from the modules that hold the rules
(:data:`WEB_SOURCES`); a rule only the packages check has a code of
``fixtures/refusal_codes.json``, which cellucid-r holds a copy of. So no code
the package names can drift from the web app's or from cellucid-r's.
"""

from __future__ import annotations

import ast
import copy
import importlib
import json
import pickle
import pkgutil
import re
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest
from _web_root import assert_shared_file, sibling_dir

import cellucid
from cellucid import jupyter
from cellucid._refusal import CodedError, CodedOSError
from cellucid.anndata_server import ServerBindError

TESTS = Path(__file__).parent

#: Words of a message: two letters in a row, once escapes are undone.
_WORD = re.compile(r"[A-Za-z]{2,}")


def _is_phrase(text: str) -> bool:
    return _WORD.search(re.sub(r"\\.", " ", text)) is not None


def _text_of(node: ast.expr) -> str | None:
    """A string a check is written with: a literal, or an f-string's literal parts."""
    if isinstance(node, ast.Constant) and type(node.value) is str:
        return node.value
    if isinstance(node, ast.JoinedStr):
        return "".join(part.value for part in node.values if isinstance(part, ast.Constant) and type(part.value) is str)
    return None


def _is_error_text(node: ast.expr) -> bool:
    """``str(error)``, ``str(excinfo.value)``: the message of a refusal a test caught."""
    if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "str" and len(node.args) == 1):
        return False
    caught = node.args[0]
    return (isinstance(caught, ast.Attribute) and caught.attr == "value") or (
        isinstance(caught, ast.Name) and re.search(r"err|exc|error", caught.id) is not None
    )


def phrase_checks(source: str) -> list[tuple[int, str]]:
    """Each check of ``source`` that tells a refusal apart by its words: its line and the words."""
    found: list[tuple[int, str]] = []
    for node in ast.walk(ast.parse(source)):
        words: str | None = None
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            func = node.func
            if func.attr in {"raises", "warns"} and isinstance(func.value, ast.Name) and func.value.id == "pytest":
                words = next((_text_of(keyword.value) for keyword in node.keywords if keyword.arg == "match"), None)
            elif func.attr == "assertRaisesRegex" and len(node.args) >= 2:
                words = _text_of(node.args[1])
        elif isinstance(node, ast.Compare) and len(node.ops) == 1 and isinstance(node.ops[0], ast.In):
            if _is_error_text(node.comparators[0]):
                words = _text_of(node.left)
        if words is not None and _is_phrase(words):
            found.append((node.lineno, words))
    return sorted(found)


def _scanned() -> dict[str, list[tuple[int, str]]]:
    """Each test file that holds a check by a phrase, with its checks (this file, whose cases quote the forms, aside)."""
    by_file: dict[str, list[tuple[int, str]]] = {}
    for path in sorted(TESTS.rglob("*.py")):
        if "fixtures" in path.relative_to(TESTS).parts or path == Path(__file__):
            continue
        found = phrase_checks(path.read_text(encoding="utf-8"))
        if found:
            by_file[path.relative_to(TESTS.parent).as_posix()] = found
    return by_file


def test_no_test_tells_a_refusal_apart_by_the_words_of_its_message() -> None:
    found = [f"{file}:{line} {words[:60]!r}" for file, checks in _scanned().items() for line, words in checks]
    assert found == [], (
        "Give the refusal a code (ProtocolError's, ActionError's, or the module's own error with a code) and assert "
        "it; the words a person reads are checked once, where they are written."
    )


def test_the_scan_finds_every_form_of_a_check_by_a_phrase_and_passes_a_check_by_code_or_class() -> None:
    def lines(source: str) -> list[int]:
        return [line for line, _words in phrase_checks(source)]

    assert lines('with pytest.raises(ValueError, match="must be a boolean"):\n    run()') == [1]
    assert lines('with pytest.warns(UserWarning, match=r"no (longer) read"):\n    run()') == [1]
    assert lines('with pytest.raises(ValueError, match=f"names {key!r} twice"):\n    run()') == [1]
    assert lines('self.assertRaisesRegex(TypeError, "exact text", run)') == [1]
    assert lines('assert "is not open" in str(excinfo.value)') == [1]
    assert lines('assert "damaged" in str(error)') == [1]
    # A hyphenated word is a phrase too.
    assert lines('with pytest.raises(ValueError, match="read-only"):\n    run()') == [1]
    # By code, by class, a comment, and words in another string: none.
    assert lines('with pytest.raises(ProtocolError) as refusal:\n    run()\nassert refusal.value.code == "protocol-json"') == []
    assert lines("with pytest.raises(TypeError):\n    run()") == []
    assert lines('with pytest.raises(ValueError, match="TOO_LARGE"):\n    run()') == [1]
    assert lines('# with pytest.raises(ValueError, match="must be a boolean"):') == []
    assert lines('assert "three cells" in str(summary)') == []


#: A code of the packages' rules, as a string of the package names one, by the
#: family it starts with.
CODE = re.compile(
    r"(?:action|agent|apply|argument|browser|bundle|cell-order|cell-set|cells|copy|file|folder|gmt|gzip|highlights|history|host|mapping|no-such|object"
    r"|protocol|pull|push|session|stored-cell-set|subsample|subset|value|varint|viewer|web|write|zarr)-[a-z0-9]+(?:-[a-z0-9]+)*"
    r"|record-(?:keys|type)"
)
#: The web app's modules that hold the rules it shares with the packages
#: (``assets/js/``); the viewer protocol's codes are in its document.
WEB_SOURCES = (
    "app/session", "app/history", "app/actions/refusal-codes.js", "app/compute/pushes.js", "app/state/domains/highlights.js",
    "data/subsample.js", "data/cell-identity.js", "data/cell-set.js", "data/data-mapping.js", "data/data-source.js",
    "data/viewer-host-source.js", "data/anndata/dataframe.js", "data/anndata/subsample-plan.js",
    "formats/zarr/codecs/vlen.js", "utils/exact-record.js",
)


def _web_codes() -> set[str]:
    protocol = json.loads((TESTS / "fixtures" / "viewer_protocol.json").read_text(encoding="utf-8"))
    root = sibling_dir("cellucid", "assets/js")
    quoted = {
        code
        for source in WEB_SOURCES
        for path in ([root / source] if source.endswith(".js") else sorted((root / source).rglob("*.js")))
        for code in re.findall(r"'([a-z0-9]+(?:-[a-z0-9]+)+)'", path.read_text(encoding="utf-8"))
    }
    return set(protocol["refusalCodes"]) | {code for code in quoted if CODE.fullmatch(code)}


def _method_names() -> set[str]:
    """The methods of Compute by the names of their actions, one of which starts as a code does (``copy-number``)."""
    actions = json.loads((Path(cellucid.__file__).parent / "action_catalog.json").read_text(encoding="utf-8"))["actions"]
    return {action["type"].removeprefix("compute.") for action in actions if action["type"].startswith("compute.")}


def test_every_code_the_package_names_is_the_web_apps_or_one_of_the_packages_own() -> None:
    entries = json.loads((TESTS / "fixtures" / "refusal_codes.json").read_text(encoding="utf-8"))["codes"]
    assert [entry["code"] for entry in entries] == sorted({entry["code"] for entry in entries}), "each code once, sorted"
    assert all(set(entry) == {"code", "checkedBy", "means"} and set(entry["checkedBy"]) <= {"python", "r"} for entry in entries)
    own = {entry["code"] for entry in entries}
    assert [code for code in sorted(own) if not CODE.fullmatch(code)] == [], "a code starts with one of the families CODE names"
    web = _web_codes()
    assert sorted(web & own) == [], "a rule the web app holds has the web app's code"
    named = {
        node.value
        for path in sorted(Path(cellucid.__file__).parent.rglob("*.py"))
        # The functions generated of the web app's actions name its methods, whose ids may start as a code does.
        if path.name != "_actions_generated.py"
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
        if isinstance(node, ast.Constant) and type(node.value) is str and CODE.fullmatch(node.value)
    }
    assert sorted(named - web - own - _method_names()) == []
    assert sorted(named & own) == sorted(entry["code"] for entry in entries if "python" in entry["checkedBy"])
    assert_shared_file("tests/fixtures/refusal_codes.json", "tests/testthat/fixtures/refusal_codes.json", repository="cellucid-r")


#: An error of each class that is made of more than a code and a message.
MADE: dict[type[BaseException], Callable[[], BaseException]] = {
    ServerBindError: lambda: ServerBindError("viewer-port-taken", 98, "Port 8765 is already in use."),
    CodedOSError: lambda: CodedOSError("some-code", 28, "What is wrong."),
    cellucid.WriteError: lambda: cellucid.WriteError("write-cut", 28, "Could not write a.h5ad whole."),
    cellucid.ViewerError: lambda: cellucid.ViewerError("no-such-field", "The viewer refused.", kind="no-target"),
    # Its sentence follows the code: this one was applied.
    jupyter.ActionError: lambda: jupyter.ActionError(
        "color.by", "request-1", "A fault of the viewer.", code="viewer-answer-not-sent"
    ),
    jupyter.ActionNamesWarning: lambda: jupyter.ActionNamesWarning("color.by", "request-1", ('"PD-1" is "PDCD1" in this dataset.',)),
    jupyter.ActionNotRecordedWarning: lambda: jupyter.ActionNotRecordedWarning("color.by", "request-1", "paused"),
}


def _error_classes() -> list[type[BaseException]]:
    """Every class of the package's with a ``code``, and every error or warning class it exports."""
    for module in pkgutil.walk_packages(cellucid.__path__, "cellucid."):
        importlib.import_module(module.name)
    found: set[type[BaseException]] = {
        value
        for package in (cellucid, jupyter)
        for value in (getattr(package, name) for name in package.__all__)
        if isinstance(value, type) and issubclass(value, BaseException)
    }
    waiting: list[type[BaseException]] = [CodedError]
    while waiting:
        children = waiting.pop().__subclasses__()
        found.update(children)
        waiting.extend(children)
    return sorted(found, key=lambda each: f"{each.__module__}.{each.__qualname__}")


@pytest.mark.parametrize("remade", [lambda error: pickle.loads(pickle.dumps(error)), copy.copy, copy.deepcopy], ids=["pickle", "copy", "deepcopy"])
def test_every_error_leaves_a_worker_process_as_it_was_raised(remade: Callable[[Any], Any]) -> None:
    """A process pool pickles what a job raises: an error that cannot be made
    again breaks the pool, and its reason is lost."""
    classes = _error_classes()
    assert {cellucid.ArgumentError, cellucid.SubsampleError, *MADE} <= set(classes)
    for each in classes:
        error = MADE[each]() if each in MADE else each("some-code", "What is wrong.")  # type: ignore[call-arg]
        error.add_note("While preparing pbmc3k.")
        again = remade(error)
        assert type(again) is each
        assert (str(again), again.args, vars(again)) == (str(error), error.args, vars(error)), each
        assert getattr(again, "errno", None) == getattr(error, "errno", None)
