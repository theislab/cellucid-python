"""The action catalog and the viewer methods generated from it.

``src/cellucid/action_catalog.json`` is the web app's action catalog
document byte for byte (its home is the web repository's
``tests/fixtures/action-catalog.json``, written by
``node scripts/generate-action-catalog.mjs``; cellucid-r holds the same
copy): the test compares the two files.
``src/cellucid/jupyter/_actions_generated.py`` is one viewer method per
action, written from it by ``python scripts/generate_actions.py``; every
method sends the action through ``AnnDataViewer.act``, which checks and
converts parameters by the catalog, the same way for every action.
"""

from __future__ import annotations

import base64
import difflib
import errno
import importlib.util
import inspect
import json
import keyword
import struct
import threading
import warnings
from collections.abc import Callable, Iterator
from importlib import resources
from pathlib import Path
from types import ModuleType
from typing import Any

import numpy as np
import pandas as pd
import pytest
from _serverless_viewer import serverless_viewer
from _shut_folder import CAN_BE_SHUT, shut_folder
from _web_root import SYNC_SHARED_FILES, assert_shared_file, rendered_by_web

import cellucid
import cellucid.jupyter as jupyter
import cellucid.jupyter._actions_generated as generated
import cellucid.jupyter._wire as wire
from cellucid.anndata_session._results import Selection
from cellucid.jupyter import (
    OMIT,
    ActionArgumentError,
    ActionError,
    ActionNamesWarning,
    ActionNotRecordedWarning,
    ActionRequest,
    AnnDataViewer,
    action_catalog,
)
from cellucid.jupyter._actions import writes_file

pytestmark = pytest.mark.core

ROOT = Path(__file__).resolve().parents[1]

#: What to run once the catalog is the web app's again: the viewer's methods are written from it.
GENERATE_METHODS = ", then `python scripts/generate_actions.py` here"


def _refused(call: Callable[[], object], code: str) -> ActionArgumentError:
    """The call is refused before anything is sent, by the code of the rule it breaks."""
    with pytest.raises(ActionArgumentError) as refusal:
        call()
    assert refusal.value.code == code
    return refusal.value


def _generator() -> ModuleType:
    spec = importlib.util.spec_from_file_location("generate_actions", ROOT / "scripts" / "generate_actions.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _catalog_text() -> str:
    return resources.files("cellucid").joinpath("action_catalog.json").read_text(encoding="utf-8")


def test_the_catalog_is_the_web_apps_byte_for_byte() -> None:
    assert_shared_file("src/cellucid/action_catalog.json", "tests/fixtures/action-catalog.json", then=GENERATE_METHODS)


def test_the_packaged_catalogue_is_the_shared_document() -> None:
    document = json.loads(_catalog_text())
    assert document["schema"] == 1
    assert set(action_catalog()) == {entry["type"] for entry in document["actions"]}


def test_the_generated_methods_are_what_the_catalogue_makes_now() -> None:
    expected = _generator().render(_catalog_text())
    current = (ROOT / "src" / "cellucid" / "jupyter" / "_actions_generated.py").read_text(encoding="utf-8")
    assert current == expected, "src/cellucid/jupyter/_actions_generated.py is stale: run python scripts/generate_actions.py"
    assert _generator().main(["--check"]) == 0


def _keyword(name: str) -> str:
    return f"{name}_" if keyword.iskeyword(name) else name


def test_every_action_is_one_method_with_the_actions_parameters() -> None:
    methods = {name for name, value in vars(generated.ViewerActions).items() if inspect.isfunction(value)}
    tools = {entry["tool"]: entry for entry in action_catalog().values()}
    assert methods == set(tools)
    for tool, entry in tools.items():
        signature = inspect.signature(getattr(AnnDataViewer, tool))
        parameters = list(signature.parameters.values())[1:]
        schema = entry["params"]
        required = set(schema.get("required", []))
        # What the action is about may be given by position (the first parameter it requires); a flag says nothing so.
        first = next(iter(schema.get("required", [])), None)
        about = first is not None and schema["properties"][first].get("type") != "boolean"
        assert [parameter.kind for parameter in parameters] == [
            inspect.Parameter.POSITIONAL_OR_KEYWORD if about and at == 0 else inspect.Parameter.KEYWORD_ONLY for at in range(len(parameters))
        ], tool
        assert [parameter.name for parameter in parameters] == [
            *(_keyword(name) for name in [*schema.get("required", []), *(n for n in schema.get("properties", {}) if n not in required)]),
            *(["save_to"] if writes_file(entry) else []),
        ], tool
        for parameter in parameters:
            if parameter.name == "save_to":
                assert parameter.default is None
                continue
            name = parameter.name.removesuffix("_") if parameter.name.endswith("_") else parameter.name
            if name in required:
                assert parameter.default is inspect.Parameter.empty, f"{tool}({parameter.name})"
            else:
                default = schema["properties"][name].get("default", OMIT)
                # A file's format left out is the one its path's ending says.
                if not isinstance(default, bool | int | float | str | type(None)) or (name == "format" and writes_file(entry)):
                    default = OMIT
                assert parameter.default == default or parameter.default is default, f"{tool}({parameter.name})"
        doc = getattr(AnnDataViewer, tool).__doc__
        assert doc is not None and f"``{entry['type']}``" in doc


def _object_forms(schema: dict[str, Any]) -> list[dict[str, Any]]:
    return [form for form in [schema, *schema.get("oneOf", [])] if form.get("properties")]


def test_a_methods_help_says_every_key_of_its_parameters_and_every_value_that_tells_two_forms_apart() -> None:
    generator = _generator()
    for tool, entry in ((entry["tool"], entry) for entry in action_catalog().values()):
        doc = " ".join((getattr(AnnDataViewer, tool).__doc__ or "").split())
        for name, schema in entry["params"].get("properties", {}).items():
            # A key several forms hold is said once, as the first of them has it.
            forms = _object_forms(schema)
            # A file by its content is said as the call that makes one, never by its keys.
            sent = [form for form in forms if generator._sends_file(form)]
            assert not sent or "cellucid.library_file()" in doc, f"{tool}({name})"
            keys = {key: held for form in reversed(forms) if form not in sent for key, held in form["properties"].items()}
            for key, held in keys.items():
                assert f"``{key}``" in doc, f"{tool}({name}: {key})"
                assert " ".join(generator.rst(held.get("description", "")).split()) in doc, f"{tool}({name}: {key})"
                # {"mode": "all"} or {"mode": "subset", "ids": [...]}: neither value alone is the parameter.
                values = [sub["const"] for nested in _object_forms(held) for sub in nested["properties"].values() if "const" in sub]
                assert all(json.dumps(value) in doc for value in values), f"{tool}({name}: {key})"


def test_no_generated_method_hides_or_is_hidden_by_another_attribute() -> None:
    import anywidget

    from cellucid.jupyter._widget import Widget

    tools = {entry["tool"] for entry in action_catalog().values()}
    others: set[str] = set()
    for owner in (AnnDataViewer, Widget):
        for base in owner.__mro__:
            if base is generated.ViewerActions:
                continue
            others |= set(vars(base))
    others |= set(dir(anywidget.AnyWidget))
    assert tools & others == set()
    # The widget's methods are the generated ones.
    assert Widget.color_by is generated.ViewerActions.color_by


class _Sent:
    """What a viewer sent: each command, and the frame it became."""

    def __init__(self, viewer: AnnDataViewer, monkeypatch: pytest.MonkeyPatch) -> None:
        self.messages: list[dict[str, Any]] = []
        self.frames: list[str | bytearray] = []

        def send(message: dict[str, Any]) -> bool:
            self.messages.append(message)
            self.frames.append(wire._require_frontend_message(message))
            return True

        monkeypatch.setattr(viewer, "send_message", send)


@pytest.fixture
def viewer(monkeypatch: pytest.MonkeyPatch) -> tuple[AnnDataViewer, _Sent]:
    shown = serverless_viewer()
    shown._obs_names_cache = pd.Index([f"cell-{index}" for index in range(6)])
    shown.state.ready = {"n_cells": 6, "n_obs": 6, "dimensions": 2}
    return shown, _Sent(shown, monkeypatch)


def _decode(frame: bytes | bytearray) -> tuple[dict[str, Any], list[list[float]]]:
    (length,) = struct.unpack("<I", frame[:4])
    header = json.loads(bytes(frame[4 : 4 + length]))
    body = bytes(frame[4 + length :])
    arrays = []
    offset = 0
    for entry in header["arrays"]:
        dtype = wire._VALUE_DTYPES[entry["type"]]
        arrays.append(np.frombuffer(body, dtype=dtype, count=entry["length"], offset=offset).tolist())
        offset += entry["length"] * dtype.itemsize
    assert offset == len(body)
    return header, arrays


def test_cells_are_rows_a_mask_or_obs_names_in_the_order_given(viewer: tuple[AnnDataViewer, _Sent]) -> None:
    shown, sent = viewer
    shown.highlight_cells(cells=[4, 1])
    shown.highlight_cells(cells=np.array([5, 0, 3], dtype=np.int64))
    shown.highlight_cells(cells=[False, True, False, True, False, False])
    shown.highlight_cells(cells=np.array([True, False, False, False, False, True]))
    shown.highlight_cells(cells=pd.Index(["cell-2", "cell-0"]))
    shown.highlight_cells(cells=pd.Series([True, False, True], index=["cell-5", "cell-1", "cell-3"]))
    assert [message["params"]["cells"].tolist() for message in sent.messages] == [
        [4, 1], [5, 0, 3], [1, 3], [0, 5], [2, 0], [5, 3],
    ]
    assert {message["params"]["cells"].dtype.str for message in sent.messages} == {"<u4"}
    # A Series whose index names cells says which by those names, whatever its kind and order: a mask of any
    # boolean dtype, and rows. What is selected in the viewer is its cells.
    flags = {"cell-5": True, "cell-4": False, "cell-3": False, "cell-2": False, "cell-1": True, "cell-0": False}
    for dtype in ("bool", "boolean", "object"):
        shown.highlight_cells(cells=pd.Series(flags, dtype=dtype))
        assert sent.messages.pop()["params"]["cells"].tolist() == [5, 1]
        with_missing = pd.Series({**flags, "cell-0": None}, dtype="boolean" if dtype == "bool" else dtype)
        _refused(lambda cells=with_missing: shown.highlight_cells(cells=cells), "action-cells-mask")
        sent.frames.pop()
    shown.highlight_cells(cells=pd.Series([0, 1], index=["cell-5", "cell-3"]))
    assert sent.messages.pop()["params"]["cells"].tolist() == [5, 3]
    shown.highlight_cells(cells=pd.Series([4, 2], index=[7, 9]))
    assert sent.messages.pop()["params"]["cells"].tolist() == [4, 2], "an index of numbers names no cell"
    shown.highlight_cells(cells=Selection(cells=np.array([4, 0]), obs_names=None, source="lasso"))
    assert sent.messages.pop()["params"]["cells"].tolist() == [4, 0]
    del sent.frames[-3:]
    # A binary frame, its cells uint32 in the order given.
    header, arrays = _decode(sent.frames[1])
    assert header["action"] == "highlight.cells" and header["params"] == {"tool": "annotation"}
    assert header["arrays"] == [{"path": ["cells"], "type": "uint32", "length": 3}] and arrays == [[5, 0, 3]]
    for cells, code in [
        ([1, 1], "action-cells-twice"),
        ([-1], "cells-not-in-dataset"),
        ([6], "cells-not-in-dataset"),
        ([True, False], "action-cells-mask"),
        (["cell-9"], "cells-not-in-dataset"),
        ([1, "cell-2"], "action-cells-type"),
        ([], "action-items-few"),
        (None, "action-items-few"),
    ]:
        _refused(lambda cells=cells: shown.highlight_cells(cells=cells), code)
    assert len(sent.messages) == 6


#: A root as an option of kind ``cell`` is a parameter (the web app's ``definitions/analysis.js``): a field,
#: a category of it, and one cell (``x-cell``) by its original position or null for the category's earliest.
_ROOT = {
    "type": ["object", "null"], "additionalProperties": False, "required": ["field", "category"],
    "properties": {
        "field": {"type": "string", "minLength": 1, "x-array": "obs"},
        "category": {"type": "string", "minLength": 1},
        "cell": {"type": ["integer", "null"], "minimum": 0, "x-cell": True},
    },
}
_ROOTED = {
    "type": "order.from", "tool": "order_from", "title": "Order from a root", "summary": "Order the cells from a root.",
    "effect": "state", "confirm": None,
    "params": {
        "type": "object", "additionalProperties": False, "required": ["root"],
        "properties": {"root": _ROOT, "also": {"type": "array", "items": _ROOT}},
    },
}


def test_one_cell_beside_its_category_is_a_row_or_an_obs_name_sent_as_its_position(
    viewer: tuple[AnnDataViewer, _Sent], monkeypatch: pytest.MonkeyPatch
) -> None:
    from cellucid.jupyter import _actions

    catalog = {**_actions.action_catalog(), "order.from": _ROOTED}
    monkeypatch.setattr(_actions, "action_catalog", lambda: catalog)
    shown, sent = viewer
    shown.act("order.from", root={"field": "clusters", "category": "Ductal", "cell": "cell-4"})
    assert sent.messages[-1]["params"] == {"root": {"field": "clusters", "category": "Ductal", "cell": 4}}
    shown.act(
        "order.from",
        root={"field": "clusters", "category": "Ductal", "cell": np.int64(2)},
        also=[{"field": "clusters", "category": "Alpha", "cell": "cell-5"}, {"field": "clusters", "category": "Beta"}],
    )
    assert sent.messages[-1]["params"] == {
        "root": {"field": "clusters", "category": "Ductal", "cell": 2},
        "also": [{"field": "clusters", "category": "Alpha", "cell": 5}, {"field": "clusters", "category": "Beta"}],
    }
    # Left to the category (null, or left out): sent as given, and as JSON (no array frame).
    shown.act("order.from", root={"field": "clusters", "category": "Ductal", "cell": None})
    assert sent.messages[-1]["params"] == {"root": {"field": "clusters", "category": "Ductal", "cell": None}}
    assert isinstance(sent.frames[-1], str)
    count = len(sent.messages)
    for cell, code in [
        ("cell-9", "cells-not-in-dataset"),
        (6, "cells-not-in-dataset"),
        (-1, "cells-not-in-dataset"),
        (True, "action-cell-one"),
        ([1], "action-cell-one"),
        (1.0, "action-cell-one"),
    ]:
        _refused(lambda cell=cell: shown.act("order.from", root={"field": "clusters", "category": "Ductal", "cell": cell}), code)
    assert len(sent.messages) == count
    # The generated method says how it takes the cell.
    doc = _generator().method_source(_ROOTED)
    assert "root : dict or None" in doc
    assert "``cell`` (one cell: its 0-based row or its obs name or None; optional)" in " ".join(doc.split())


def test_a_field_given_as_a_text_alone_is_the_obs_column_of_that_name(viewer: tuple[AnnDataViewer, _Sent]) -> None:
    shown, sent = viewer
    shown.color_by("leiden")
    shown.category_rename(field="leiden", category="0", name="T")
    shown.cells_values(cells=[0, 1], fields=["leiden", {"source": "var", "key": "CD3D"}])
    colored, renamed, read = (message["params"] for message in sent.messages)
    leiden = {"source": "obs", "key": "leiden"}
    assert colored["field"] == renamed["field"] == leiden
    assert read["fields"] == [leiden, {"source": "var", "key": "CD3D"}]


def test_genes_given_as_a_list_alone_are_a_named_set(viewer: tuple[AnnDataViewer, _Sent]) -> None:
    shown, sent = viewer
    genes = ["CD3D", "CD3E"]
    shown.compute_score_genes(gene_list=genes)
    shown.compute_score_genes(gene_list=pd.Index(genes), key_added="T cells")
    shown.compute_score_genes_cell_cycle(s_genes=np.array(genes), g2m_genes={"name": "mine", "genes": genes})
    usual, named, cycle = (message["params"] for message in sent.messages)
    assert usual["gene_list"] == {"name": "score", "genes": genes}
    assert named["gene_list"] == {"name": "T cells", "genes": genes}
    # A published set is asked by its name: the viewer reads its genes.
    published = {"name": "Interferon gamma response", "library": "hallmark-human"}
    shown.compute_score_genes(gene_list=published)
    assert sent.messages[-1]["params"]["gene_list"] == published
    assert cycle["s_genes"] == {"name": "s_genes", "genes": genes}
    assert cycle["g2m_genes"] == {"name": "mine", "genes": genes}


def test_values_travel_as_their_value_type(viewer: tuple[AnnDataViewer, _Sent]) -> None:
    shown, sent = viewer
    for values, dtype in [
        (np.array([0, 1, 255, 2, 0, 1], dtype=np.uint8), "uint8"),
        (np.array([True, False, True, True, False, False]), "uint8"),
        (np.arange(6, dtype=np.int64), "float64"),
        (np.ones(6, dtype=np.float16), "float32"),
        ([0.5, 1.0, 2.0, 3.0, 4.0, 5.0], "float64"),
    ]:
        shown.field_push(key="k", kind="continuous", categories=None, n_obs=6, cells=None, values=values)
        assert sent.messages[-1]["params"]["values"].dtype.name == dtype
    header, arrays = _decode(sent.frames[0])
    assert header["params"] == {"key": "k", "kind": "continuous", "categories": None, "n_obs": 6, "cells": None}
    assert header["arrays"] == [{"path": ["values"], "type": "uint8", "length": 6}]
    assert arrays == [[0, 1, 255, 2, 0, 1]]


def test_the_parts_of_a_pushed_array_are_taken_as_they_are_and_the_array_itself_is_sent_to_its_own_method(
    viewer: tuple[AnnDataViewer, _Sent],
) -> None:
    from scipy import sparse

    shown, sent = viewer
    ring = sparse.csr_matrix(([1.0] * 12, ([0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5], [1, 5, 0, 2, 1, 3, 2, 4, 3, 5, 0, 4])))
    # Each cell is a neighbor of two others: its row stands twice among the indices, which name no selection.
    shown.graph_push(key="ring", n_obs=6, cells=None, indptr=ring.indptr, indices=ring.indices, data=ring.data)
    params = sent.messages[-1]["params"]
    assert params["indices"].tolist() == ring.indices.tolist()
    assert params["indptr"].tolist() == [0, 2, 4, 6, 8, 10, 12]
    # A table of coordinates has two orders to be flattened in: it is refused.
    with pytest.raises(ActionArgumentError) as refusal:
        shown.embedding_push(key="X", n_obs=6, cells=None, dimensions=2, values=np.zeros((6, 2)))
    assert refusal.value.code == "action-values-type"
    # Numbers named by their cells may stand in another order than the cells: the push of the column reads the names.
    named = pd.Series(np.arange(6.0), index=[f"cell-{index}" for index in reversed(range(6))])
    _refused(lambda: shown.field_push(key="k", kind="continuous", categories=None, n_obs=6, cells=None, values=named),
             "action-values-names")


def test_parameters_are_checked_by_the_catalogue_before_anything_is_sent(viewer: tuple[AnnDataViewer, _Sent]) -> None:
    shown, sent = viewer
    request = shown.act("history.get")
    assert sent.messages[-1]["params"] == {}
    assert isinstance(sent.frames[-1], str) and json.loads(sent.frames[-1]) == {
        "type": "action", "requestId": request.request_id, "action": "history.get", "params": {},
        "turn": None, "turnLabel": None,
    }
    # OMIT leaves a parameter out; the generated default is sent as given, the catalogue's.
    shown.history_get()
    defaults = next(action for action in json.loads(_catalog_text())["actions"] if action["type"] == "history.get")["params"]["properties"]
    assert sent.messages[-1]["params"] == {"all_branches": defaults["all_branches"]["default"], "limit": defaults["limit"]["default"]}
    shown.act("highlight.cells", cells=[1], label=OMIT)
    assert set(sent.messages[-1]["params"]) == {"cells"}
    # A keyword in Python is written with an underscore and sent as written in the catalogue.
    shown.analysis_markers_get(in_=2)
    assert sent.messages[-1]["params"] == {"in": 2}
    # NumPy values and pandas indexes become JSON.
    shown.gene_set_save(name="T", genes=pd.Index(["CD3E", "CD3D"]), description="markers")
    assert sent.messages[-1]["params"] == {"name": "T", "genes": ["CD3E", "CD3D"], "description": "markers"}
    shown.camera_reset(view=np.str_("live"))
    assert sent.messages[-1]["params"] == {"view": "live"}
    count = len(sent.messages)
    _refused(lambda: shown.act("color.by"), "action-parameter-missing")
    _refused(lambda: shown.act(7), "protocol-action-type")  # type: ignore[arg-type]
    _refused(lambda: shown.camera_reset(view=object()), "action-value-type")  # type: ignore[arg-type]
    _refused(lambda: shown.camera_reset(view=b"live"), "action-value-type")  # type: ignore[arg-type]
    _refused(lambda: shown.gene_set_save(name="T", genes={1: "CD3E"}), "action-list-names")  # type: ignore[arg-type]
    # The sentence names what the action takes, and the actions nearest to the name.
    unknown = _refused(lambda: shown.act("highlight.cells", cells=[1], colour="#ff0000"), "action-parameter-unknown")
    taken = ", ".join(action_catalog()["highlight.cells"]["params"]["properties"])
    assert str(unknown) == f"The action 'highlight.cells' has no parameter 'colour'; its parameters are: {taken}"
    unknown = _refused(lambda: shown.act("colour.by", field=None), "action-unknown")
    near = difflib.get_close_matches("colour.by", list(action_catalog()), n=3)
    assert near[0] == "color.by"
    assert str(unknown) == (
        f"There is no action 'colour.by'; did you mean {', '.join(map(repr, near))}? The viewer's actions are listed in "
        "cellucid.jupyter.action_catalog() (or as the viewer's methods)."
    )
    assert len(sent.messages) == count


def test_a_file_of_ones_own_goes_by_its_name_and_content(viewer: tuple[AnnDataViewer, _Sent], tmp_path: Path) -> None:
    shown, sent = viewer
    # Any bytes: a model is a binary file.
    content = bytes(range(256)) * 3
    path = tmp_path / "my model.pkl"
    path.write_bytes(content)
    shown.compute_celltypist(model=cellucid.library_file(path))
    model = sent.messages[-1]["params"]["model"]
    assert model == {"file": "my model.pkl", "content": base64.b64encode(content).decode()}
    # The form the action takes it in, inside an analysis's options as well.
    forms = action_catalog()["compute.celltypist"]["params"]["properties"]["model"]["oneOf"]
    assert [form["required"] for form in forms if "content" in form.get("properties", {})] == [["file", "content"]]
    shown.analysis_enrichment_set(options={"geneSets": cellucid.library_file(str(path))})
    assert sent.messages[-1]["params"]["options"]["geneSets"] == model
    # Printed by its name, never by its bytes.
    assert repr(cellucid.library_file(path)) == "library_file('my model.pkl')"
    with pytest.raises(FileNotFoundError):
        cellucid.library_file(tmp_path / "none.gmt")


def _answer(
    shown: AnnDataViewer, request_id: str, outcome: Any, step: dict[str, str] | None, unrecorded: str | None = None,
    said: tuple[str, ...] = (),
) -> None:
    shown._handle_frontend_message({
        "type": "action_result", "requestId": request_id, "step": step, "unrecorded": unrecorded, "said": list(said),
        "body": bytearray(json.dumps(outcome).encode("utf-8")),
    })


def test_a_request_is_answered_once_with_its_outcome_or_its_refusal(viewer: tuple[AnnDataViewer, _Sent]) -> None:
    shown, _sent = viewer
    request = shown.color_by(field={"source": "obs", "key": "cell_type"})
    assert not request.done and request.step is None
    assert repr(request) == "ActionRequest('color.by', waiting)"
    _answer(shown, request.request_id, {"shown": "cell_type"}, {"id": "s3", "label": "Colored by cell_type"})
    assert request.done and request.result(timeout=0) == {"shown": "cell_type"}
    assert request.step == {"id": "s3", "label": "Colored by cell_type"}
    # The outcome handed out is a copy.
    request.result()["shown"] = "changed"
    assert request.result() == {"shown": "cell_type"}

    refused = shown.color_by(field={"source": "obs", "key": "nope"})
    shown._handle_frontend_message({
        "type": "command_error", "command": "action", "requestId": refused.request_id,
        "reason": 'There is no field "nope" in obs', "code": "no-such-field", "kind": "no-target",
    })
    with pytest.raises(ActionError) as error:
        refused.result()
    # The refusal's rule and kind, as the viewer named them; its words are the viewer's.
    assert (error.value.code, error.value.kind) == ("no-such-field", "no-target")
    assert error.value.reason == 'There is no field "nope" in obs' and error.value.request_id == refused.request_id
    assert refused.step is None
    # Answered requests are forgotten: fire-and-forget actions do not pile up.
    assert shown._action_waiters == {} and shown._action_types == {}

    waiting = shown.history_get()
    with pytest.raises(TimeoutError):
        waiting.result(timeout=0.01)
    waiting.cancel()
    assert shown._action_waiters == {}
    with pytest.raises(RuntimeError) as withdrawn:
        waiting.result()
    # Withdrawn here: no refusal of the viewer's (an ActionError is a RuntimeError too).
    assert not isinstance(withdrawn.value, ActionError)
    # An answer to a request nobody awaits any more is dropped.
    _answer(shown, waiting.request_id, None, None)
    assert repr(waiting) == "ActionRequest('history.get', canceled)"


def test_save_to_places_the_file_of_an_action_or_a_picture(viewer: tuple[AnnDataViewer, _Sent], tmp_path: Path) -> None:
    shown, sent = viewer

    def saved(request: ActionRequest, name: str, content: bytes = b"<svg/>") -> Path:
        shown._take_file(request.request_id, name, iter([memoryview(content[:2]), memoryview(content[2:])]))
        _answer(shown, request.request_id, {"file": name}, None)
        outcome = request.result(timeout=0)
        assert outcome["file"] == name and Path(outcome["saved"]).read_bytes() == content
        return Path(outcome["saved"]).relative_to(tmp_path)

    # The ending is the format of an action that takes one; a format asked for stands.
    saved(shown.analysis_export(analysis="markers", save_to=tmp_path / "a" / "Markers.SVG"), "markers.svg")
    assert [message["type"] for message in sent.messages] == ["take_files", "action"]
    assert sent.messages[1]["params"] == {"analysis": "markers", "all": False, "format": "svg"} and sent.messages[1]["requestId"] == sent.messages[0]["requestId"]
    assert (tmp_path / "a" / "Markers.SVG").exists()
    # A path without an ending gets the file's; a file there is replaced.
    assert saved(shown.figure_export(save_to=tmp_path / "umap"), "Demo.svg", b"<svg>1</svg>") == Path("umap.svg")
    assert saved(shown.figure_export(save_to=tmp_path / "umap.svg"), "Demo.svg", b"<svg>2</svg>") == Path("umap.svg")
    assert saved(shown.history_anndata_save(save_to=tmp_path / "copy"), "Demo.zarr.zip") == Path("copy.zarr.zip")
    # Into a folder, there or named as one, under the file's own name, numbered where that is taken.
    assert saved(shown.figure_export(save_to=tmp_path / "a"), "Demo.svg") == Path("a/Demo.svg")
    assert saved(shown.figure_export(save_to=tmp_path / "a"), "Demo.svg") == Path("a/Demo (2).svg")
    assert saved(shown.figure_export(save_to=f"{tmp_path}/b/"), "Demo.svg") == Path("b/Demo.svg")
    # A picture is the answer itself, so the page is asked for nothing more; its bytes go to the file only.
    sent.messages.clear()
    picture = shown.view_picture(save_to=str(tmp_path / "view.png"))
    assert [message["type"] for message in sent.messages] == ["action"]
    _answer(shown, picture.request_id, {"png": base64.b64encode(b"\x89PNG").decode(), "width": 640}, None)
    assert picture.result(timeout=0) == {"width": 640, "saved": str(tmp_path / "view.png")}
    assert (tmp_path / "view.png").read_bytes() == b"\x89PNG"
    assert shown._action_files == {}
    assert not [path for path in tmp_path.rglob("*") if path.name.endswith(".partial")]


def test_save_to_is_refused_before_anything_is_sent_or_says_why_there_is_no_file(
    viewer: tuple[AnnDataViewer, _Sent], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    shown, sent = viewer
    (tmp_path / "file").write_text("one")
    for call, code in [
        (lambda: shown.act("fields.list", save_to=tmp_path), "action-writes-no-file"),
        (lambda: shown.cells_export(save_to=7), "argument-path"),
        (lambda: shown.cells_export(save_to=" "), "argument-path"),
        (lambda: shown.cells_export(save_to=tmp_path / "file" / "cells.csv"), "argument-path"),
        (lambda: shown.cells_export(save_to=tmp_path / "cells.tsv"), "argument-save-to-ending"),
        (lambda: shown.cells_export(format="csv", save_to=tmp_path / "cells.h5ad"), "argument-save-to-ending"),
    ]:
        with pytest.raises(ValueError) as error:
            call()
        assert error.value.code == code
    # A folder nobody may write in is told before the viewer draws the figure.
    if CAN_BE_SHUT:
        with shut_folder(tmp_path / "shut") as shut:
            with pytest.raises(cellucid.WriteError) as closed:
                shown.figure_export(save_to=shut / "umap.svg")
            assert closed.value.code == "write-not-allowed"
    assert sent.messages == [] and shown._action_waiters == {} and shown._action_files == {}

    # An action that takes no format writes the one it has.
    column = shown.field_export(field="leiden", save_to=tmp_path / "leiden.txt")
    shown._take_file(column.request_id, "leiden.csv", iter([memoryview(b"obs_name")]))
    _answer(shown, column.request_id, {"file": "leiden.csv"}, None)
    # A full disk is a WriteError, as wherever this package writes a file.
    full = shown.figure_export(save_to=tmp_path / "file.svg")

    def cut() -> Iterator[memoryview]:
        yield memoryview(b"<svg")
        raise OSError(errno.ENOSPC, "No space left on device")

    shown._take_file(full.request_id, "Demo.svg", cut())
    # An action that answers without a file (a report as text).
    text = shown.history_report(as_="text", pictures="none", save_to=tmp_path / "report.html")
    _answer(shown, text.request_id, {"html": "<html>", "file": None}, None)
    refused = shown.figure_export(save_to=tmp_path / "umap.svg")
    shown._handle_frontend_message({
        "type": "command_error", "command": "action", "requestId": refused.request_id, "reason": "no", "code": "no-positions", "kind": None,
    })
    for request, kind, code in [
        (column, cellucid.ArgumentError, "argument-save-to-ending"), (full, cellucid.WriteError, "write-cut"),
        (text, cellucid.ViewerError, "viewer-no-file"), (refused, ActionError, "no-positions"),
    ]:
        with pytest.raises(kind) as failure:
            request.result(timeout=0)
        assert failure.value.code == code
    assert [path.name for path in tmp_path.iterdir()] == ["file"] and shown._action_files == {}


def test_a_change_that_made_no_step_says_why_and_warns_when_collected(viewer: tuple[AnnDataViewer, _Sent]) -> None:
    """The viewer says why a change made no step (``unrecorded``): the request
    keeps it, and collecting the outcome warns with the sentence the shared
    protocol fixture gives for it; a step, or a read, warns nothing."""
    shown, _sent = viewer
    sentences = json.loads((ROOT / "tests" / "fixtures" / "viewer_protocol.json").read_text(encoding="utf-8"))["action"][
        "unrecorded"
    ]
    assert sentences == wire._ACTION_UNRECORDED
    for reason, sentence in sentences.items():
        request = shown.color_by(field={"source": "obs", "key": "cell_type"})
        assert request.unrecorded is None, "not answered yet"
        _answer(shown, request.request_id, {"field": "cell_type"}, None, reason)
        assert request.step is None and request.unrecorded == reason
        with pytest.warns(ActionNotRecordedWarning) as caught:
            assert request.result(timeout=0) == {"field": "cell_type"}
        assert [str(warning.message) for warning in caught] == [f"viewer.color_by(...): {sentence}"]
        notice = caught[0].message
        assert isinstance(notice, ActionNotRecordedWarning)
        assert (notice.action, notice.request_id, notice.unrecorded) == ("color.by", request.request_id, reason)
        assert caught[0].filename == __file__, "the warning names the line that collected it"
    assert issubclass(ActionNotRecordedWarning, UserWarning)

    made = shown.color_by(field={"source": "obs", "key": "cell_type"})
    _answer(shown, made.request_id, None, {"id": "s3", "label": "Colored by cell_type"})
    read = shown.fields_list()
    _answer(shown, read.request_id, {"fields": []}, None)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert made.result(timeout=0) is None and made.unrecorded is None
        assert read.result(timeout=0) == {"fields": []} and read.unrecorded is None
        assert made.said == () and read.said == ()


def test_a_gene_named_otherwise_is_said_and_warned_when_collected(viewer: tuple[AnnDataViewer, _Sent]) -> None:
    shown, _sent = viewer
    request = shown.color_by(field={"source": "var", "key": "PD-1"})
    assert request.said == (), "not answered yet"
    sentence = '"PD-1" is "PDCD1" in this dataset.'
    _answer(shown, request.request_id, None, {"id": "s3", "label": "Colored by PDCD1"}, said=(sentence,))
    assert request.said == (sentence,)
    with pytest.warns(ActionNamesWarning) as caught:
        assert request.result(timeout=0) is None
    assert [str(warning.message) for warning in caught] == [f"viewer.color_by(...): {sentence}"]
    assert caught[0].filename == __file__, "the warning names the line that collected it"
    for said in (None, "one sentence", [3], [""]):
        with pytest.raises(wire.ProtocolError):
            wire._require_inbound_jupyter_event({
                "type": "action_result", "requestId": "r1", "step": None, "unrecorded": None, "said": said,
                "body": bytearray(b"null"),
            })


def test_why_no_step_is_one_of_the_closed_set_and_never_beside_a_step() -> None:
    def event(step: dict[str, str] | None, unrecorded: object) -> dict[str, Any]:
        return {"type": "action_result", "requestId": "r1", "step": step, "unrecorded": unrecorded, "said": [], "body": bytearray(b"null")}

    for reason in wire._ACTION_UNRECORDED:
        _kind, payload = wire._require_inbound_jupyter_event(event(None, reason))
        assert payload["unrecorded"] == reason
    for unrecorded, step, code in [
        ("forgotten", None, "host-action-unrecorded"),
        ("unchanged", {"id": "s3", "label": "Colored by leiden"}, "host-action-unrecorded-step"),
        (3, None, "host-action-unrecorded"),
    ]:
        with pytest.raises(wire.ProtocolError) as refusal:
            wire._require_inbound_jupyter_event(event(step, unrecorded))
        assert refusal.value.code == code


def test_another_thread_waits_for_the_answer_and_a_stopped_viewer_ends_the_wait(
    viewer: tuple[AnnDataViewer, _Sent],
) -> None:
    shown, _sent = viewer
    request = shown.fields_list()
    caught: list[Any] = []
    worker = threading.Thread(target=lambda: caught.append(request.result(timeout=10)))
    worker.start()
    _answer(shown, request.request_id, {"fields": []}, None)
    worker.join(10)
    assert caught == [{"fields": []}]

    pending = shown.fields_list()
    failures: list[BaseException] = []

    def wait() -> None:
        try:
            pending.result(timeout=10)
        except BaseException as error:
            failures.append(error)

    worker = threading.Thread(target=wait)
    worker.start()
    with shown._event_cv:
        shown._stopped_reason = "the viewer was stopped"
        shown._event_cv.notify_all()
    worker.join(10)
    assert [getattr(error, "code", None) for error in failures] == ["viewer-stopped"]


def test_the_catalogue_is_listed_for_a_notebook() -> None:
    catalog = action_catalog()
    assert catalog["color.by"]["tool"] == "color_by"
    assert callable(getattr(jupyter.AnnDataViewer, catalog["color.by"]["tool"]))


def test_cells_by_row_never_read_the_obs_names() -> None:
    """Rows and masks name cells without the viewer's obs names: those are
    read (from the served file) only for cells named by name."""
    from cellucid.jupyter._actions import cell_positions

    def unreadable() -> None:
        raise AssertionError("the obs names were read for rows")

    rows = cell_positions(np.array([5, 0, 2]), label="cells", n_obs=6, obs_names=unreadable)
    assert rows.tolist() == [5, 0, 2] and rows.dtype == np.uint32
    mask = cell_positions([True, False, True], label="cells", n_obs=3, obs_names=unreadable)
    assert mask.tolist() == [0, 2]
    named = cell_positions(["c2", "c0"], label="cells", n_obs=3, obs_names=lambda: pd.Index(["c0", "c1", "c2"]))
    assert named.tolist() == [2, 0]


def test_the_catalog_is_the_one_the_web_apps_definitions_make_now() -> None:
    """Against the action definitions themselves (``renderActionCatalog``),
    not only the web app's committed file: a definition changed without
    writing the copies again fails here, as it fails the web suite."""
    assert rendered_by_web("scripts/generate-action-catalog.mjs", "renderActionCatalog") == _catalog_text(), (
        f"src/cellucid/action_catalog.json is not what the web app's definitions make: run `{SYNC_SHARED_FILES}` "
        f"in the web repository (cellucid){GENERATE_METHODS}."
    )
