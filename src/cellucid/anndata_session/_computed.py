"""
The computed results of a step, applied to an AnnData or a MuData.

A session's ``computed`` state value names the results of the computations
the dataset was shown with (a clustering, an embedding, a neighbor graph, an
``uns`` record), each by the recipe it was computed from; the session file
carries their values beside its history when it was saved with them
(:attr:`cellucid.CellucidSession.computed`). Applying a step writes each
element the file carries into the object **by its structure**, never by its
method: ``computed_structures.json`` (the web app's
``app/compute/structures.js``, shipped with the package) says for each
structure where it is (``slot``), how it is encoded and what a cell outside
the cells it was computed on holds (``outside``). A method added to the web
app therefore needs nothing here unless it writes a structure the table does
not have. No method is computed here: a result the file holds as its recipe
only is reported as not applied, with how to get its values.

- **Rows**, one an element of every result the step mounts, in the value's
  order, named ``slot/key`` (``obsm/X_umap``), before every other row: the
  labels, user fields and colors of the step are planned against the object
  with these elements written, so a computed column renamed, relabeled or
  recolored in the session is, on the object.
- **Statuses**: ``write`` (the object lacks the key and the file carries the
  values); ``unchanged`` (the object holds it from this result already:
  ``uns['cellucid']['computed']`` says so); ``replace`` (an earlier apply
  wrote the key from another result, with ``overwrite=True``);
  ``not-applied`` with the reason: a key the object holds that Cellucid did
  not write is never replaced, and a result whose values the file does not
  carry says how to get them.
- **On the object's rows.** A result holds one value a cell of its scope
  (the cells it was computed on, by original position); the object's other
  cells hold what the structure's ``outside`` says: no category (a
  categorical's missing value), a row of NaN, no edge.
- **The record.** ``uns['cellucid']['computed']`` (JSON text: a list of the
  history model's ``AppliedComputed``, ``{id, method, recipe, keys}``) names
  each result the object holds elements of, with the recipe that says how
  they were made (:func:`computed_applied` reads it).

The web app's "Save AnnData with this state…" plans the same rows
(``app/history/exports/anndata-copy.js``) and cellucid-r's
``cellucid_apply_session()`` too; the shared golden history pins them
(``history_golden.expected.json``, ``apply.sequence`` and ``computed``).
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass
from functools import cache, partial
from importlib import resources
from typing import Any

import numpy as np
import pandas as pd

from .. import _history_rules as _rules
from .._anndata_files import is_mudata
from .._plural import plural
from ..session import CarriedElement, CarriedResult

#: The state domain the results of computations are named in.
COMPUTED_DOMAIN = "computed"
#: The plan row of one element of a computed result.
COMPUTED_KIND = "computed"
#: Where the computed results an apply wrote are recorded (``uns['cellucid']``, JSON text).
COMPUTED_KEY = "computed"
#: The method of a result nobody computed: an embedding or a graph a notebook
#: pushed (the web app's ``PUSHED_METHOD``).
PUSHED_METHOD = "pushed"
#: Why an element is not written when the file holds its recipe only, by its
#: role, with how to get its values, and for an array a notebook pushed (the
#: web app's and cellucid-r's words).
RECIPE_ONLY_NOTES = {
    "final": (
        "Only its recipe is here, not its values. Cellucid computes it again when its values are first needed "
        "(Analysis › Computed › Make); then save the session with its values (Share › Results: Include), or save the AnnData again."
    ),
    "intermediate": (
        "Only its recipe is here, not its values. Cellucid computes it again when its values are first needed "
        "(Analysis › Computed › Make); then save the session with its values (Share › Intermediates: Include), or save the AnnData again."
    ),
    "pushed": "Only its record is here, not its values: a notebook pushed it, and nothing computes it. Push it again, then save the session or the AnnData again.",
}
REPLACED_ELEMENT_NOTE = "Written by an earlier apply from another computation; replaced."


@cache
def computed_structures() -> dict[str, Any]:
    """What each kind of computed element is (``computed_structures.json``,
    the web app's ``STRUCTURES``): for each structure its ``slot``, its
    ``encoding`` (anndata's own ``encoding-type``), what a cell outside the
    result's scope holds (``outside``) and what landing does with it in the
    viewer (``lands``)."""
    text = resources.files("cellucid").joinpath("computed_structures.json").read_text(encoding="utf-8")
    document = json.loads(text)
    if not isinstance(document, dict) or document.get("schema") != 1 or not isinstance(document.get("structures"), dict):
        raise ValueError("computed_structures.json is not the structure table this version reads (schema 1).")
    return document


def element_words(slot: str, key: str, modality: str | None) -> str:
    """A computed element as the object names it: ``obsm['X_umap']``, a modality's ``mod['rna'].var['x']``."""
    return f"{slot}['{key}']" if modality is None else f"mod['{modality}'].{slot}['{key}']"


def element_name(slot: str, key: str, modality: str | None) -> str:
    """How an element is named among the computed ones: ``slot/key``, under its modality when it has one."""
    return f"{slot}/{key}" if modality is None else f"{modality}:{slot}/{key}"


def taken_element_note(slot: str, key: str, modality: str | None) -> str:
    return f"The object already has {element_words(slot, key, modality)} that Cellucid did not write; it is never replaced."


def owned_element_note(slot: str, key: str, modality: str | None) -> str:
    return f"An earlier apply wrote {element_words(slot, key, modality)} from another computation; overwrite replaces it."


def computed_applied(adata: Any) -> list[dict[str, Any]]:
    """The computed results applied to an object or saved into its file
    (``uns['cellucid']['computed']``), oldest first.

    Each is the history model's ``AppliedComputed`` as JSON: the result's
    ``id`` (the SHA-256 of its recipe), the ``method`` that made it, its
    ``recipe`` (everything its values depend on: the method's parameters,
    its inputs, the cells, the seed and the keys) and ``keys``, the elements
    of it the object holds, each as ``slot/key`` (``obs/leiden``,
    ``obsm/X_umap``). Written by
    :func:`~cellucid.apply_cellucid_session_to_anndata` and by the web app's
    "Save AnnData with this state…"; an object without the record has none.

    Parameters
    ----------
    adata : anndata.AnnData or mudata.MuData
        The object (a MuData keeps the record in its global ``uns``).

    Returns
    -------
    list of dict

    Raises
    ------
    TypeError
        ``adata.uns`` or ``adata.uns['cellucid']`` is not a dictionary.
    ValueError
        The record is not as an apply writes it.
    """
    uns = getattr(adata, "uns", None)
    if not isinstance(uns, Mapping):
        raise TypeError("adata.uns must be a dictionary")
    record = uns.get("cellucid")
    if record is None:
        return []
    if not isinstance(record, Mapping):
        raise TypeError("adata.uns['cellucid'] must be a dictionary if present")
    text = record.get(COMPUTED_KEY)
    if text is None:
        return []
    if not isinstance(text, str):
        raise ValueError("adata.uns['cellucid']['computed'] must be JSON text (a list of computed results).")
    try:
        entries = json.loads(text)
    except ValueError as error:
        raise ValueError("adata.uns['cellucid']['computed'] is not JSON.") from error
    if not isinstance(entries, list):
        raise ValueError("adata.uns['cellucid']['computed'] must be a list of computed results.")
    for index, entry in enumerate(entries):
        try:
            _rules.check_record("AppliedComputed", entry, f"computed[{index}]")
        except _rules.HistoryModelError as error:
            raise ValueError(f"adata.uns['cellucid']['computed'] is not as an apply writes it: {error}.") from error
    return entries


def computed_keys(value: Any, slot: str) -> set[str]:
    """The keys of one slot the results of a ``computed`` value present (no modality's)."""
    results = value.get("results", []) if isinstance(value, Mapping) else []
    return {
        element["key"]
        for result in results
        for element in result["elements"]
        if element["slot"] == slot and element.get("modality") is None
    }


def mapping_without_computed(mapping: Mapping[str, Any], carried: Mapping[str, Any]) -> dict[str, Any]:
    """A session's data mapping without the keys its own computed results
    present (``manifest.computed``): an embedding, the neighbor graph, the
    latent space and a vector field found there are the session's own,
    written by the apply, and are not asked of the dataset (the web app's
    ``verifySessionFingerprint``)."""
    made: dict[str, set[str]] = {"obsm": set(), "obsp": set()}
    for result in carried["results"]:
        for element in result["elements"]:
            if element["slot"] in made:
                made[element["slot"]].add(element["key"])
    if not made["obsm"] and not made["obsp"]:
        return dict(mapping)
    embeddings = mapping["embeddings"]
    return {
        **mapping,
        "embeddings": {
            "enabled": [ref for ref in embeddings["enabled"] if ref["key"] not in made["obsm"]],
            "defaults": {slot: None if ref is not None and ref["key"] in made["obsm"] else ref for slot, ref in embeddings["defaults"].items()},
        },
        "knn": None if mapping["knn"] in made["obsp"] else mapping["knn"],
        "latent": None if mapping["latent"] in made["obsm"] else mapping["latent"],
        "vectorFields": [
            binding for binding in mapping["vectorFields"]
            if binding["key"] not in made["obsm"] and binding["embedding"]["key"] not in made["obsm"]
        ],
    }


# ---------------------------------------------------------------------------
# An element on the object's rows, by its structure


def _scope_rows(cells: np.ndarray | None, n_obs: int, rows: int, what: str) -> np.ndarray | None:
    """The object's row of each scope row (None: the element's rows are the
    object's, in order: computed on every cell, or not per cell at all)."""
    if cells is None:
        if rows != n_obs:
            raise ValueError(f"This session's {what} holds {rows} {plural(rows, 'row')} for the {n_obs} the object has.")
        return None
    if rows != cells.size:
        raise ValueError(f"This session's {what} holds {rows} {plural(rows, 'row')} for the {cells.size} {plural(cells.size, 'cell')} it was computed on.")
    if cells.size and int(cells[-1]) >= n_obs:
        raise ValueError(f"This session's {what} was computed on a cell the object does not have.")
    return cells.astype(np.int64)


def _column(element: CarriedElement, cells: np.ndarray | None, index: pd.Index, what: str) -> pd.Series:
    """An ``obs`` (or ``var``) column over every row: a categorical with no
    category, a float column with NaN, an integer or boolean column masked
    (its nullable dtype) at a cell outside the scope."""
    literals = element.literals
    kind = literals.get("kind")
    n = len(index)
    part = element.parts
    if kind == "categorical":
        rows = _scope_rows(cells, n, part["codes"].size, what)
        codes = np.full(n, -1, dtype=np.int64)
        codes[slice(None) if rows is None else rows] = part["codes"]
        categories = pd.Index([str(category) for category in literals["categories"]], dtype=object)
        return pd.Series(pd.Categorical.from_codes(codes, categories=categories, ordered=bool(literals.get("ordered"))), index=index)
    values = part["values"]
    rows = _scope_rows(cells, n, values.size, what)
    known = np.zeros(n, dtype=bool)
    known[slice(None) if rows is None else rows] = True
    if kind in ("nullable-integer", "nullable-boolean"):
        known[slice(None) if rows is None else rows] = part["mask"] == 0
    if kind == "numbers" and values.dtype.kind == "f":
        out = np.full(n, np.nan, dtype=values.dtype)
        out[slice(None) if rows is None else rows] = values
        return pd.Series(out, index=index)
    boolean = kind in ("booleans", "nullable-boolean")
    placed = np.zeros(n, dtype=bool if boolean else values.dtype)
    placed[slice(None) if rows is None else rows] = values.astype(placed.dtype)
    if bool(known.all()):
        return pd.Series(placed, index=index)
    # A cell without a value is masked: pandas' nullable dtypes, as anndata writes them.
    array = pd.arrays.BooleanArray(placed, ~known) if boolean else pd.arrays.IntegerArray(placed, ~known)
    return pd.Series(array, index=index)


def _rows(element: CarriedElement, cells: np.ndarray | None, n_obs: int, what: str) -> np.ndarray:
    """A dense array of rows over every cell: NaN at a cell outside the scope."""
    shape = [int(extent) for extent in element.literals["shape"]]
    values = element.parts["values"].reshape(shape)
    rows = _scope_rows(cells, n_obs, shape[0], what)
    if rows is None:
        return np.array(values)
    if values.dtype.kind != "f":
        raise ValueError(f"This session's {what} holds whole numbers on some of the cells; a row outside them has no value to hold.")
    out = np.full((n_obs, *shape[1:]), np.nan, dtype=values.dtype)
    out[rows] = values
    return out


def _sparse(literals: Mapping[str, Any], parts: Mapping[str, np.ndarray], prefix: str = "") -> Any:
    """A sparse matrix as stored (scipy's own type of its format)."""
    from scipy import sparse

    maker = sparse.csr_matrix if literals["format"] == "csr" else sparse.csc_matrix
    shape = tuple(int(extent) for extent in literals["shape"])
    return maker((np.array(parts[f"{prefix}data"]), np.array(parts[f"{prefix}indices"]), np.array(parts[f"{prefix}indptr"])), shape=shape)


def _graph(element: CarriedElement, cells: np.ndarray | None, n_obs: int, what: str) -> Any:
    """A cells-by-cells matrix in rows over every cell: a cell outside the
    scope has an empty row and an empty column."""
    from scipy import sparse

    matrix = _sparse(element.literals, element.parts).tocsr()
    rows = _scope_rows(cells, n_obs, matrix.shape[0], what)
    if matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"This session's {what} is not a cells by cells matrix.")
    if rows is None:
        return matrix
    counts = np.zeros(n_obs + 1, dtype=np.int64)
    counts[rows + 1] = np.diff(matrix.indptr)
    indptr = np.cumsum(counts)
    return sparse.csr_matrix((matrix.data, rows[matrix.indices], indptr), shape=(n_obs, n_obs))


def _record(value: Any, parts: Mapping[str, np.ndarray]) -> Any:
    """An ``uns`` record as scanpy keeps one: its JSON, an array inside it
    (``{"$part", "shape"}``) as a numpy array and a sparse matrix
    (``{"$sparse", "format", "shape"}``) as scipy's."""
    if isinstance(value, list):
        return [_record(item, parts) for item in value]
    if not isinstance(value, dict):
        return value
    if isinstance(value.get("$part"), str):
        return np.array(parts[value["$part"]]).reshape([int(extent) for extent in value["shape"]])
    if isinstance(value.get("$sparse"), str):
        return _sparse(value, parts, f"{value['$sparse']}/")
    return {key: _record(item, parts) for key, item in value.items()}


#: What writes each encoding of the structure table, with the rule for a
#: cell outside the scope it writes by: a structure of another encoding or
#: rule is one this version does not write (``_writer_of`` says so).
_WRITERS = {
    ("categorical", "missing"): "column",
    ("array", "nan"): "rows",
    ("csr_matrix", "no-edge"): "graph",
    ("dict", None): "record",
}


def _writer_of(structure: str) -> str:
    structures = computed_structures()["structures"]
    if structure not in structures:
        raise ValueError(
            f"This session holds a computed element of the structure {structure!r}, which this version of cellucid "
            "does not know; update the package."
        )
    entry = structures[structure]
    writer = _WRITERS.get((entry["encoding"], entry["outside"]))
    if writer is None:
        raise ValueError(
            f"This version of cellucid does not write the structure {structure!r} ({entry['encoding']}); update the package."
        )
    return writer


# ---------------------------------------------------------------------------
# The plan


@dataclass(frozen=True)
class _ComputedWrite:
    """One computed element to write: where, and its values on the object's rows."""

    slot: str
    key: str
    modality: str | None
    value: Any


@dataclass(frozen=True)
class _ComputedPlan:
    """The computed rows of a plan and what applying them writes.

    ``rows``: one a mounted element; ``writes``: the elements written or
    replaced; ``obs``: the ``obs`` columns among them, by key (what the
    labels of the step are planned against); ``record``: what
    ``uns['cellucid']['computed']`` becomes (JSON text), or None when it
    stays as it is.
    """

    rows: list[dict[str, Any]]
    writes: list[_ComputedWrite]
    obs: dict[str, pd.Series]
    record: str | None


def _row(name: str, cells: int | None, status: str, note: str | None = None) -> dict[str, Any]:
    """The plan row of one computed element."""
    return {"kind": COMPUTED_KIND, "domain": COMPUTED_DOMAIN, "name": name, "column": None, "from": [],
            "cells": cells, "status": status, "note": note}


def _holder(adata: Any, slot: str, modality: str | None) -> Any:
    """The mapping (or frame) of the object an element of ``slot`` is held in."""
    owner = adata if modality is None else adata.mod[modality]
    return getattr(owner, slot)


def _holds(adata: Any, slot: str, key: str, modality: str | None) -> bool:
    if modality is not None and (not is_mudata(adata) or modality not in adata.mod):
        return False
    holder = _holder(adata, slot, modality)
    return key in (holder.columns if slot in ("obs", "var") else holder)


def plan_computed(
    value: Any,
    adata: Any,
    carried: Mapping[str, CarriedResult],
    *,
    overwrite: bool,
) -> _ComputedPlan:
    """One row an element of every computed result a step mounts, and what
    applying them writes into ``adata`` (nothing is written here)."""
    results = value.get("results", []) if isinstance(value, Mapping) else []
    earlier = computed_applied(adata)
    owner = {name: entry["id"] for entry in earlier for name in entry["keys"]}
    n_obs = int(adata.n_obs)
    rows: list[dict[str, Any]] = []
    writes: list[_ComputedWrite] = []
    obs: dict[str, pd.Series] = {}
    wrote: dict[str, dict[str, Any]] = {}
    for result in results:
        held_result = carried.get(result["id"])
        scope = result["recipe"].get("scope") if isinstance(result.get("recipe"), Mapping) else None
        per_cell = scope.get("n") if isinstance(scope, Mapping) else None
        for element in result["elements"]:
            slot, key, modality = element["slot"], element["key"], element.get("modality")
            name = element_name(slot, key, modality)

            # The cells it was computed on, for an element that holds a value a cell.
            cells = per_cell if slot in ("obs", "obsm", "obsp") and isinstance(per_cell, int) else None
            row = partial(_row, name, cells)
            held = _holds(adata, slot, key, modality)
            by = owner.get(name)
            has_values = held_result is not None and held_result.elements is not None
            if held and by == result["id"]:
                rows.append(row("unchanged"))
                continue
            if held and by is None:
                rows.append(row("not-applied", taken_element_note(slot, key, modality)))
                continue
            if not has_values:
                why = "pushed" if result.get("method") == PUSHED_METHOD else "intermediate" if element.get("role") == "intermediate" else "final"
                rows.append(row("not-applied", RECIPE_ONLY_NOTES[why]))
                continue
            if held and not overwrite:
                rows.append(row("not-applied", owned_element_note(slot, key, modality)))
                continue
            assert held_result is not None and held_result.elements is not None
            values = held_result.elements.get((slot, key, modality))
            if values is None:
                raise ValueError(f"This session carries the computed result {result['id'][:12]}… without its {element_words(slot, key, modality)}.")
            what = element_words(slot, key, modality)
            writer = _writer_of(element["structure"])
            # A value a cell is on the cells computed on; a gene's (var, varm) is on the object's own rows.
            feature_owner = adata if modality is None else adata.mod[modality]
            if writer == "column":
                frame = _holder(adata, slot, modality)
                made: Any = _column(values, held_result.cells if slot == "obs" else None, frame.index, what)
                if slot == "obs" and modality is None:
                    obs[key] = made
            elif writer == "rows":
                made = _rows(values, held_result.cells if slot == "obsm" else None, n_obs if slot == "obsm" else int(feature_owner.n_vars), what)
            elif writer == "graph":
                made = _graph(values, held_result.cells, n_obs, what)
            else:
                made = _record(values.literals["value"], values.parts)
            writes.append(_ComputedWrite(slot=slot, key=key, modality=modality, value=made))
            entry = wrote.setdefault(result["id"], {"method": result["method"], "recipe": result["recipe"], "keys": []})
            entry["keys"].append(name)
            rows.append(row("replace", REPLACED_ELEMENT_NOTE) if held else row("write"))
    if not wrote:
        return _ComputedPlan(rows=rows, writes=writes, obs=obs, record=None)
    # The record: each earlier result with the keys it still holds, then what this apply wrote.
    taken = {name for entry in wrote.values() for name in entry["keys"]}
    entries: list[dict[str, Any]] = []
    for entry in earlier:
        kept = [name for name in entry["keys"] if name not in taken]
        again = wrote.pop(entry["id"], None)
        if again is not None:
            entries.append({"id": entry["id"], "method": again["method"], "recipe": again["recipe"], "keys": [*kept, *again["keys"]]})
        elif kept:
            entries.append({**entry, "keys": kept})
    entries.extend({"id": result_id, **entry} for result_id, entry in wrote.items())
    for index, entry in enumerate(entries):
        _rules.check_record("AppliedComputed", entry, f"computed[{index}]")
    record = json.dumps(entries, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return _ComputedPlan(rows=rows, writes=writes, obs=obs, record=record)


def write_computed(adata: Any, writes: list[_ComputedWrite]) -> None:
    """Write the computed elements of a plan into the object: an ``obs`` or
    ``var`` column after the frame's own, an ``obsm``, ``obsp`` or ``varm``
    array and an ``uns`` record under its key."""
    for write in writes:
        holder = _holder(adata, write.slot, write.modality)
        if write.slot in ("obs", "var"):
            owner = adata if write.modality is None else adata.mod[write.modality]
            # A new column goes after the frame's own; a replaced one keeps its place.
            frame = holder.copy(deep=False)
            extension = isinstance(write.value.dtype, pd.api.extensions.ExtensionDtype)
            frame[write.key] = write.value.array if extension else write.value.to_numpy()
            setattr(owner, write.slot, frame)
        else:
            holder[write.key] = write.value
