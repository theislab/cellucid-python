"""
The action catalog, as the viewer API sends actions.

Everything a person can do in the viewer, and everything an agent or a
notebook reads from it, is an action of one catalog, defined once in the web
app (``assets/js/app/actions/``). ``cellucid/action_catalog.json`` is that
catalog's document byte for byte (``tests/test_action_catalog.py`` compares it
with the web repository's ``tests/fixtures/action-catalog.json``);
:class:`cellucid.jupyter.AnnDataViewer` has one generated method per action
(``_actions_generated.py``) and the generic :meth:`~AnnDataViewer.act`, both of
which check and convert parameters here, by the catalog, the same way for
every action:

- a parameter the action does not have, or a required one missing, is refused
  at once, naming the parameters it has;
- an ``x-cells`` parameter (cells by original position) takes rows, a boolean
  mask, obs names or a :class:`~cellucid.anndata_session._results.Selection`,
  and travels as ``uint32``;
- an ``x-cell`` value (one cell by original position, at any depth: a root's
  ``cell`` beside its category) takes a row or an obs name, and travels as
  its original position;
- a field (``{"source": ..., "key": ...}``, at any depth) given as a text
  alone is the column of ``obs`` of that name;
- an ``x-values`` parameter (a row of numbers, one a cell or the parts of a
  sparse matrix) travels as its value type; a Series whose index names cells is
  refused, since the numbers go in the order they stand in;
- anything else becomes JSON (NumPy scalars and arrays, tuples and pandas
  indexes as lists), and the viewer checks it against the action's schema.

Values are checked further by the viewer, which answers with the action's
outcome or the one sentence that says why it did not apply it.
"""

from __future__ import annotations

import base64
import difflib
import json
import os
from collections.abc import Callable, Mapping, Sequence
from functools import cache
from importlib import resources
from pathlib import Path
from typing import Any, Final, TypeAlias

import numpy as np
import pandas as pd

from .._cell_names import row_names
from .._plural import plural
from .._refusal import CodedError
from .._saved_file import SavedFile
from ..anndata_session._results import Selection
from ._wire import _MAX_CELL_INDEX

#: Cells an action names: 0-based rows of the viewer's ``obs`` (ints, a NumPy
#: integer array), a boolean mask of every cell, or obs names (a list of
#: names, a ``pandas.Index``), or what ``viewer.selection`` holds. A
#: ``pandas.Series`` of booleans or rows whose index names cells is read by
#: those names (of booleans, the cells that are True), whatever order it lists
#: them in. Rows and masks are original positions (the order
#: the data was given): a file ``prepare()`` wrote, read with anndata as
#: stored, is in priority order, so name its cells by obs name or a boolean
#: ``pandas.Series`` (or ``cellucid.restore_original_order`` it first).
CellsLike: TypeAlias = Sequence[int] | Sequence[bool] | Sequence[str] | np.ndarray | pd.Index | pd.Series | Selection

#: One number per cell: a NumPy array (``uint8``/``uint16``/``uint32`` codes or
#: floats) or a list of numbers.
ValuesLike: TypeAlias = Sequence[float] | np.ndarray | pd.Series


class ActionArgumentError(CodedError, ValueError):
    """An action this package cannot send as given: an unknown action, or a
    parameter it does not take, lacks, or cannot convert.

    Nothing was sent. :attr:`code` names the rule the call breaks, as the web
    app names it (``"protocol-action-type"``, ``"cells-not-in-dataset"``) or,
    for a rule only the packages check, as they do
    (``"action-parameter-missing"``, ``tests/fixtures/refusal_codes.json``);
    the message says what to give instead. What the viewer itself refuses is
    an :class:`~cellucid.jupyter.ActionError`.
    """


class Omit:
    """The default of an optional action parameter: leave it out, and the
    viewer applies the action's own default. Its one value is ``OMIT``."""

    __slots__ = ()
    _instance: Omit | None = None

    def __new__(cls) -> Omit:
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __repr__(self) -> str:
        return "OMIT"

    def __reduce__(self) -> tuple[type[Omit], tuple[()]]:
        return (Omit, ())


OMIT: Final = Omit()


class _FileSent(dict[str, str]):
    """A file as an action's parameter takes one; printed by its name, never by its bytes."""

    def __repr__(self) -> str:
        return f"library_file({self['file']!r})"


def library_file(path: str | os.PathLike[str]) -> dict[str, str]:
    """A file of your own, for an option that takes a file of the library: a
    CellTypist model (``.pkl``), gene sets (GMT, or a table), a network's table
    or a table of ligand-receptor pairs.

    The viewer reads it as it reads a file opened there: a model is read for its
    numbers and names, and nothing in it is run; what cannot be read is refused,
    saying why; and what is left out is said in the result's ``notes``. It is
    kept in that browser, and goes with a session saved there. The step holds
    its name and digest.

    Example::

        viewer.compute_celltypist(model=cellucid.library_file("my_model.pkl"))
        viewer.compute_ulm(network=cellucid.library_file("my_network.csv"))
    """
    source = Path(path).expanduser()
    return _FileSent(file=source.name, content=base64.b64encode(source.read_bytes()).decode("ascii"))


@cache
def action_catalog() -> dict[str, dict[str, Any]]:
    """Every action of the catalog this package was made with, by type."""
    text = resources.files("cellucid").joinpath("action_catalog.json").read_text(encoding="utf-8")
    document = json.loads(text)
    if document.get("schema") != 1:
        raise RuntimeError("cellucid/action_catalog.json is not an action catalog this package reads")
    return {entry["type"]: entry for entry in document["actions"]}


def tool_name(action: str) -> str:
    """The method an action is called by (``filter.category.visibility`` ->
    ``filter_category_visibility``), as the web app's ``toolNameOf`` makes it."""
    return action.replace(".", "_").replace("-", "_")


def require_action(action: object) -> dict[str, Any]:
    """The catalog's entry of ``action`` (its dotted type), or a refusal that
    names the nearest ones."""
    if type(action) is not str:
        raise ActionArgumentError("protocol-action-type", f"An action is named by its dotted type, such as 'color.by', not {action!r}")
    catalog = action_catalog()
    entry = catalog.get(action)
    if entry is not None:
        return entry
    near = difflib.get_close_matches(action, list(catalog), n=3)
    hint = f"; did you mean {', '.join(repr(name) for name in near)}?" if near else ""
    raise ActionArgumentError(
        "action-unknown",
        f"There is no action {action!r}{hint} The viewer's actions are listed in "
        "cellucid.jupyter.action_catalog() (or as the viewer's methods).",
    )


def is_picture(entry: Mapping[str, Any]) -> bool:
    """Whether an action's outcome is a picture (its ``png``, as base64)."""
    return "png" in (entry.get("result") or {}).get("properties", {})


def writes_file(entry: Mapping[str, Any]) -> bool:
    """Whether an action hands over a file ``save_to`` can place: one it
    writes, or its picture."""
    return entry.get("confirm") == "writes-file" or is_picture(entry)


def file_to_save(action: str, save_to: str | os.PathLike[str], params: Mapping[str, Any]) -> tuple[SavedFile, dict[str, Any]]:
    """Where ``action``'s file goes, and its parameters with the ``format``
    the path's ending says, for an action that takes one and is given none."""
    entry = require_action(action)
    if not writes_file(entry):
        named = ", ".join(tool_name(name) for name, each in action_catalog().items() if writes_file(each))
        raise ActionArgumentError("action-writes-no-file", f"{tool_name(action)} writes no file, so there is none to save; save_to is for {named}.")
    file, asked = SavedFile(save_to), dict(params)
    formats = entry["params"].get("properties", {}).get("format", {}).get("enum", [])
    given = file.ending.removeprefix(".").lower()
    if formats and given:
        allowed = formats if asked.get("format", OMIT) is OMIT else [asked["format"]]
        if given not in allowed:
            raise ActionArgumentError(
                "argument-save-to-ending",
                f"save_to ends in {file.ending}, and {tool_name(action)} writes {' or '.join(allowed)}: end the path in that, or name a folder.",
            )
        asked["format"] = given
    return file, asked


def _annotated(schema: Mapping[str, Any], key: str) -> bool:
    return schema.get(key) is True or any(_annotated(sub, key) for sub in schema.get("oneOf", []))


def _fewest_items(schema: Mapping[str, Any], key: str) -> int:
    """The ``minItems`` of the array form of an ``x-cells``/``x-values`` schema."""
    if schema.get(key) is True:
        return int(schema.get("minItems", 0))
    return max((_fewest_items(sub, key) for sub in schema.get("oneOf", []) if _annotated(sub, key)), default=0)


def _json_param(value: Any, label: str) -> Any:
    """A parameter value as JSON: NumPy scalars and arrays, tuples and pandas
    indexes become their Python values and lists."""
    if value is None or type(value) in (bool, int, float, str):
        return value
    if isinstance(value, np.generic):
        return _json_param(value.item(), label)
    if isinstance(value, np.ndarray):
        return [_json_param(item, label) for item in value.tolist()]
    if isinstance(value, Mapping):
        out: dict[str, Any] = {}
        for key, item in value.items():
            if not isinstance(key, str):
                raise ActionArgumentError("action-list-names", f"{label} keys must be text, not {key!r}")
            out[key] = _json_param(item, f"{label}.{key}")
        return out
    if isinstance(value, str | bytes):
        raise ActionArgumentError("action-value-type", f"{label} must be text, not bytes")
    tolist = getattr(value, "tolist", None)
    if callable(tolist) and not isinstance(value, Sequence):
        # A pandas Index or Series.
        return _json_param(tolist(), label)
    if isinstance(value, Sequence):
        return [_json_param(item, f"{label}[{index}]") for index, item in enumerate(value)]
    raise ActionArgumentError("action-value-type", f"{label} must be JSON-like (text, numbers, lists, dicts), not {type(value).__name__}")


#: The viewer's method that makes a push's parameters from the object itself.
_PUSHES_THE_OBJECT: Final = {"embedding.push": "push_embedding", "field.push": "push", "graph.push": "push_graph"}


def _values_param(value: Any, label: str, *, action: str, means: str) -> np.ndarray:
    """A row of numbers (``means``: what the catalog says they are), as the
    value type it travels as: unsigned codes as they are, floats as
    float32/float64, booleans as uint8, other integers as float64 (exact up to
    2**53). They go in the order they stand in, so a Series whose index names
    cells is refused: the push of the object itself reads it by those names."""
    if row_names(value) is not None:
        method = _PUSHES_THE_OBJECT.get(action)
        raise ActionArgumentError(
            "action-values-names",
            f"{label} takes the values in the order of the cells, and this Series names whose they are:"
            + ("" if method is None else f" viewer.{method}() takes it by those names, or")
            + " pass the values alone (.to_numpy()).",
        )
    to_numpy = getattr(value, "to_numpy", None)
    array = np.asarray(to_numpy() if callable(to_numpy) else value)
    if array.ndim != 1:
        method = _PUSHES_THE_OBJECT.get(action)
        raise ActionArgumentError(
            "action-values-type",
            f"{label} must be one-dimensional: {means[:1].lower()}{means[1:]}"
            + ("" if method is None else f" viewer.{method}() takes the object itself."),
        )
    kind, size = array.dtype.kind, array.dtype.itemsize
    if kind == "b":
        return array.astype(np.uint8)
    if kind == "u" and size <= 4:
        return array
    if kind == "f" and size in (4, 8):
        return array
    if kind == "f" and size == 2:
        return array.astype(np.float32)
    if kind in "iuf":
        return array.astype(np.float64)
    try:
        return array.astype(np.float64)
    except (TypeError, ValueError) as error:
        raise ActionArgumentError("action-values-type", f"{label} must be numbers, not {array.dtype}") from error


def _one_cell(value: Any, label: str, cells: Callable[[Any, str], np.ndarray]) -> int:
    """One cell (an ``x-cell`` value: a row or an obs name) as its original
    position, by the same rule as a list of cells."""
    if isinstance(value, bool | np.bool_) or not isinstance(value, str | int | np.integer):
        raise ActionArgumentError("action-cell-one", f"{label} must be one cell: its 0-based row or its obs name, not {value!r}")
    return int(cells([value], label)[0])


def _names_field(schema: Mapping[str, Any]) -> bool:
    """Whether a schema is a field's name: ``{"source": ..., "key": ...}``."""
    return set(schema.get("properties") or ()) == {"source", "key"}


def _names_gene_set(schema: Mapping[str, Any]) -> bool:
    """Whether a schema is one named gene set: ``{"name": ..., "genes": [...]}``, or one of the library's by its name."""
    return set(schema.get("properties") or ()) - {"library"} == {"name", "genes"}


def _gene_set_name(parameter: str, params: Mapping[str, Any]) -> str:
    """The name of a gene set given as a list of genes alone. The set of
    ``gene_list`` names the result: the ``key_added`` asked for, else scanpy's
    own ``score``. Another set names no result and takes its parameter's name."""
    if parameter != "gene_list":
        return parameter
    asked = params.get("key_added")
    return asked if isinstance(asked, str) and asked else "score"


def _holds_named(schema: Mapping[str, Any]) -> bool:
    """Whether a schema names one cell (``x-cell``) or a field at any depth."""
    if schema.get("x-cell") is True or _names_field(schema):
        return True
    nested = [*schema.get("oneOf", []), *(schema.get("properties") or {}).values()]
    items = schema.get("items")
    if isinstance(items, Mapping):
        nested.append(items)
    return any(_holds_named(sub) for sub in nested)


def _named_in(schema: Mapping[str, Any], value: Any, label: str, cells: Callable[[Any, str], np.ndarray]) -> Any:
    """``value`` (as JSON) with each ``x-cell`` its schema names, at any depth,
    as an original position, and each field given as a text alone as the
    column of ``obs`` of that name; everything else as it is."""
    if value is None or not _holds_named(schema):
        return value
    if schema.get("x-cell") is True:
        return _one_cell(value, label, cells)
    if isinstance(value, str) and _names_field(schema):
        return {"source": "obs", "key": value}
    properties = schema.get("properties")
    if isinstance(value, dict) and isinstance(properties, Mapping):
        return {
            key: _named_in(properties[key], item, f"{label}[{key!r}]", cells) if key in properties else item
            for key, item in value.items()
        }
    items = schema.get("items")
    if isinstance(value, list) and isinstance(items, Mapping):
        return [_named_in(items, item, f"{label}[{index}]", cells) for index, item in enumerate(value)]
    # A value of one of several forms: the form of its shape that names a cell or a field.
    for form in schema.get("oneOf", []):
        shaped = (isinstance(value, dict) and "properties" in form) or (isinstance(value, list) and "items" in form)
        if shaped and _holds_named(form):
            return _named_in(form, value, label, cells)
    return value


def action_params(
    action: str,
    params: Mapping[str, Any],
    *,
    cells: Callable[[Any, str], np.ndarray],
) -> dict[str, Any]:
    """Check ``params`` against ``action``'s parameters and convert them for
    the wire; one it cannot is an :class:`ActionArgumentError`. ``OMIT`` values are left out; ``cells(value, label)`` turns an
    ``x-cells`` value into original positions (``uint32``), and one cell of
    an ``x-cell`` (a row or an obs name) is turned the same way; a field
    given as a text alone is the column of ``obs`` of that name, and a gene
    set given as a list of genes alone is named (:func:`_gene_set_name`)."""
    entry = require_action(action)
    schema = entry["params"]
    properties: dict[str, Any] = schema.get("properties", {})
    out: dict[str, Any] = {}
    for name, value in params.items():
        if value is OMIT:
            continue
        sub = properties.get(name)
        if sub is None:
            known = ", ".join(properties) or "none"
            raise ActionArgumentError("action-parameter-unknown", f"The action {action!r} has no parameter {name!r}; its parameters are: {known}")
        label = f"{tool_name(action)}({name}=...)"
        if value is None and sub.get("x-cells") is True and sub["type"] == "array":
            value = []  # What ``viewer.selection`` is with nothing selected: no cell, where the action needs one.
        if value is None:
            out[name] = None
        elif _annotated(sub, "x-cells") or _annotated(sub, "x-values"):
            key = "x-cells" if _annotated(sub, "x-cells") else "x-values"
            array = (
                cells(value, label) if key == "x-cells"
                else _values_param(value, label, action=action, means=sub["description"])
            )
            fewest = _fewest_items(sub, key)
            if array.size < fewest:
                what = "cell" if key == "x-cells" else "value"
                raise ActionArgumentError("action-items-few", f"{label} needs at least {fewest} {plural(fewest, what)}")
            out[name] = array
        else:
            given = _json_param(value, label)
            if isinstance(given, list) and _names_gene_set(sub):
                given = {"name": _gene_set_name(name, params), "genes": given}
            out[name] = _named_in(sub, given, label, cells)
    missing = [name for name in schema.get("required", []) if name not in out]
    if missing:
        raise ActionArgumentError(
            "action-parameter-missing", f"The action {action!r} needs {', '.join(repr(name) for name in missing)}"
        )
    return out


def _mask_of(series: pd.Series, label: str) -> np.ndarray | None:
    """The true and false of a Series that is a mask of cells (NumPy, nullable
    and Arrow booleans, and objects that are all True or False); None for
    anything else. A missing one is refused: it does not say whether its cell
    is meant."""
    boolean = pd.api.types.is_bool_dtype(series.dtype) or (
        series.dtype == object and pd.api.types.infer_dtype(series, skipna=True) == "boolean"
    )
    if not boolean:
        return None
    missing = int(series.isna().sum())
    if missing:
        raise ActionArgumentError(
            "action-cells-mask",
            f"{label} is a mask with {missing} missing {plural(missing, 'value')}: say true or false for each cell (.fillna(False))",
        )
    return np.asarray(series, dtype=bool)


def _named_positions(names: Any, label: str, obs_names: Callable[[], pd.Index | None]) -> np.ndarray:
    """The original positions of the cells ``names`` names."""
    known = obs_names()
    if known is None:
        raise ActionArgumentError(
            "action-cells-names",
            f"{label} names cells by obs name, and this viewer's dataset has none this process can read; name them by row",
        )
    if not known.is_unique:
        raise ActionArgumentError(
            "action-cells-names",
            f"{label}: this viewer's dataset repeats obs names, so a name does not say which cell it is; "
            "name the cells by row",
        )
    named = pd.Index(names)
    positions = np.asarray(known.get_indexer(named))
    if (positions < 0).any():
        missing = named[positions < 0]
        raise ActionArgumentError(
            "cells-not-in-dataset",
            f"{label}: {missing.size} of the cells named are not in the viewer's dataset (first: {missing[0]!r})",
        )
    return positions


def cell_positions(
    value: Any, *, label: str, n_obs: int | None, obs_names: Callable[[], pd.Index | None]
) -> np.ndarray:
    """Cells as original positions (``uint32``), in the order given, each once.

    ``value`` is rows (ints, a NumPy integer array), a boolean mask of every
    cell (a list, a NumPy or pandas boolean array), obs names (text, a
    ``pandas.Index``), or a viewer's :class:`Selection`. A Series of booleans
    or of rows whose index names cells (:func:`.._cell_names.row_names`) says
    which by those names, never by its order; an integer index is rows.
    ``obs_names()`` gives the viewer's obs names (None: this process cannot
    read them); it is asked only for cells named by name, since reading the
    names of a large file costs what rows never need.
    """
    if isinstance(value, str | bytes):
        raise ActionArgumentError("action-cells-type", f"{label} must list the cells (rows, a mask or obs names), not be one string")
    if isinstance(value, Selection):
        value = value.cells
    names: pd.Index | None = None
    if isinstance(value, np.ndarray | pd.Index | pd.Series | pd.api.extensions.ExtensionArray):
        if value.ndim != 1:
            raise ActionArgumentError("action-cells-type", f"{label} must be one-dimensional")
        series = value if isinstance(value, pd.Series) else pd.Series(value)
        given, mask = row_names(series), _mask_of(series, label)
        if mask is None:
            array = series.to_numpy()
            names = given if array.dtype.kind in "iu" else None
        elif given is None:
            array = mask
        else:
            array = given[mask].to_numpy()
    else:
        items = list(value)
        kinds = {bool if type(item) is bool else int if isinstance(item, int | np.integer) else str if isinstance(item, str)
                 else type(item) for item in items}
        if len(kinds) > 1 or not kinds <= {bool, int, str}:
            raise ActionArgumentError("action-cells-type", f"{label} must be rows (ints), a mask (bools) or obs names (text), not a mix")
        array = np.asarray(items, dtype=object if kinds == {str} else None)
    if array.ndim != 1:
        raise ActionArgumentError("action-cells-type", f"{label} must be one-dimensional")
    if array.size == 0:
        positions = np.empty(0, dtype=np.int64)
    elif array.dtype.kind == "b":
        if n_obs is not None and array.size != n_obs:
            raise ActionArgumentError(
                "action-cells-mask",
                f"{label} is a mask of {array.size} {plural(array.size, 'cell')}; the viewer's dataset has {n_obs}",
            )
        positions = np.flatnonzero(array)
    elif array.dtype.kind in "OUS":
        positions = _named_positions(array, label, obs_names)
    elif array.dtype.kind in "iu":
        positions = array.astype(np.int64)
    else:
        raise ActionArgumentError("action-cells-type", f"{label} must be rows, a boolean mask or obs names, not {array.dtype}")
    positions = _each_once(positions, label, n_obs)
    if names is not None and not pd.api.types.is_integer_dtype(names.dtype):
        # Rows whose index names cells: numbers in the order of the Series they
        # were counted in, which is not said to be the viewer's.
        positions = _each_once(_named_positions(names, label, obs_names), label, n_obs)
    return positions.astype(np.uint32)


def _each_once(positions: np.ndarray, label: str, n_obs: int | None) -> np.ndarray:
    """``positions``, each a cell of the dataset and named once."""
    if positions.size:
        if int(positions.min()) < 0:
            raise ActionArgumentError("cells-not-in-dataset", f"{label} must be non-negative rows")
        if int(positions.max()) > _MAX_CELL_INDEX or (n_obs is not None and int(positions.max()) >= n_obs):
            limit = "2**32" if n_obs is None else f"the dataset's {n_obs} {plural(n_obs, 'cell')}"
            raise ActionArgumentError("cells-not-in-dataset", f"{label} names row {int(positions.max())}, beyond {limit}")
        if np.unique(positions).size != positions.size:
            raise ActionArgumentError("action-cells-twice", f"{label} names a cell more than once")
    return positions
