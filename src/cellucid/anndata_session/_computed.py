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
structure where it is (``slot``), the form it takes there and the axis its
rows are on (``form``, ``axis``), how it is encoded and what a cell outside
the cells it was computed on holds (``outside``). Each element is written by
its ``(form, axis)``: a method added to the web app therefore needs nothing
here unless it writes a structure of a pair this module does not write.
No method is computed here: a result the file holds as its recipe only is
reported as not applied, with how to get its values.

- **Rows**, one an element of every result the step mounts, in the value's
  order, named ``slot/key`` (``obsm/X_umap``; a modality's
  ``<modality>:slot/key``), before every other row: the labels, user fields
  and colors of the step are planned against the object with these elements
  written, so a computed column renamed, relabeled or recolored in the
  session is, on the object. A row's ``cells`` are the cells its result was
  computed on, for an element on an axis (cells or genes); None for an
  ``uns`` record.
- **Statuses**: ``write`` (the object lacks the key and the file carries the
  values); ``unchanged`` (the object holds it from this result already:
  ``uns['cellucid']['computed']`` says so); ``replace`` (an earlier apply
  wrote the key from another result, with ``overwrite=True``);
  ``not-applied`` with the reason: a key the object holds that Cellucid did
  not write is never replaced, nor one that differs from it only in letter
  case or Unicode form (a file system takes the two for one folder); an
  element of a modality the object does not have, or of the raw matrix's
  genes on an object without one, has no place; a result whose values the
  file does not carry says how to get them; and an element written only
  with another of its result (its structure's ``with``: PCA's loadings and
  record with its ``X_pca``) is not applied when that one is not.
- **Where.** An element goes to its slot: ``obs``, ``var``, ``obsm``,
  ``varm``, ``obsp``, ``uns``, or the raw matrix's ``raw.var`` and
  ``raw.varm`` (a gene-axis element of a computation that read ``raw.X``).
  A modality's element (``modality``) goes into ``mdata.mod[modality]``:
  its ``obs``, ``obsm`` and ``uns`` as its ``var`` and ``varm``; a value a
  cell on the modality's own rows, through the MuData's ``obsmap``.

  ========================  ======================================  ===========================
  ``(form, axis)``          written as                              on the rows of
  ========================  ======================================  ===========================
  ``(column, cells)``       a frame's column (its nullable dtype    the cells (a modality's
                            where whole numbers or booleans have    through its ``obsmap``)
                            cells outside)
  ``(column, genes)``       a frame's column                        every gene of the axis
  ``(array, cells)``        a dense array, NaN rows outside         the cells
  ``(array, genes)``        a dense array                           every gene of the axis
  ``(sparse, cells)``       a CSR matrix, no edge outside           the cells, both ways
  ``(value, None)``         a dict as scanpy keeps one, its         none
                            arrays numpy arrays of the type the
                            session carries
  ========================  ======================================  ===========================
- **On the object's rows.** A result holds one value a cell of its scope
  (the cells it was computed on, by original position); the object's other
  cells hold what the structure's ``outside`` says: no category (a
  categorical's missing value), NaN, a masked value, no edge. An element of
  the genes holds a value for every gene of its axis.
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
import unicodedata
from collections.abc import Mapping
from dataclasses import dataclass
from functools import cache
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
    the web app's ``STRUCTURES``): for each structure its ``slot``, the
    ``form`` and ``axis`` of that slot, its ``encoding`` (anndata's own
    ``encoding-type``), what a cell outside the result's scope holds
    (``outside``), what a gene the method did not use holds (``unused``),
    what landing does with it in the viewer (``lands``) and the structure it
    is written with (``with``)."""
    text = resources.files("cellucid").joinpath("computed_structures.json").read_text(encoding="utf-8")
    document = json.loads(text)
    if not isinstance(document, dict) or document.get("schema") != 2 or not isinstance(document.get("structures"), dict):
        raise ValueError("computed_structures.json is not the structure table this version reads (schema 2); update the package.")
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
    ``obsm/X_umap``, ``raw.var/highly_variable``), a modality's as
    ``<modality>:slot/key`` (``rna:obsm/X_pca``). Written by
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


def page_ref(slot: str, key: str, modality: str | None) -> tuple[str, str, str | None]:
    """What the viewer calls an element (the web app's ``pageRef``), as
    ``(slot, key, modality)``: a modality's ``obs`` or ``obsm`` element is
    the dataset's under ``<modality>:<key>``, the name a MuData presents a
    stored modality column or array by; any other element is itself (a
    gene-axis one of its modality's axis)."""
    if modality is not None and slot in ("obs", "obsm"):
        return slot, f"{modality}:{key}", None
    return slot, key, modality


def _carried_page_refs(value: Any) -> set[tuple[str, str, str | None]]:
    """Each element the results of a ``computed`` value (or of a manifest's
    ``computed``) present, by the name the viewer finds it by
    (:func:`page_ref`)."""
    results = value.get("results", []) if isinstance(value, Mapping) else []
    return {
        page_ref(element["slot"], element["key"], element.get("modality"))
        for result in results
        for element in result["elements"]
    }


def computed_keys(value: Any, slot: str) -> set[str]:
    """The keys of one slot the results of a ``computed`` value present to
    the viewer: a modality's ``obs`` column as ``<modality>:<key>``
    (:func:`page_ref`)."""
    return {key for at, key, modality in _carried_page_refs(value) if at == slot and modality is None}


def mapped_gene_slot(mapping: Mapping[str, Any]) -> str | None:
    """The slot of the genes a data mapping reads: ``raw.var`` for the raw
    matrix, ``var`` for ``X`` or a layer, None when it reads none (the web
    app's ``geneSetFrame``): where its highly variable genes are a column,
    and where an apply marks its gene sets."""
    expression = mapping.get("expression")
    return None if expression is None else "raw.var" if expression == "raw" else "var"


def mapping_without_computed(mapping: Mapping[str, Any], carried: Mapping[str, Any]) -> dict[str, Any]:
    """A session's data mapping without the keys its own computed results
    present (``manifest.computed``): an embedding, the neighbor graph, the
    latent space (a modality's as ``<modality>:<key>``), a vector field and
    the highly variable genes (a column on the gene axis and modality of the
    matrix the mapping reads) found there are the session's own, written by
    the apply, and are not asked of the dataset (the web app's
    ``verifySessionFingerprint``)."""
    named = _carried_page_refs(carried)

    def carries(slot: str, key: Any, modality: str | None = None) -> bool:
        return isinstance(key, str) and (slot, key, modality) in named

    if not named:
        return dict(mapping)
    gene_slot = mapped_gene_slot(mapping)
    embeddings = mapping["embeddings"]
    highly_variable = mapping.get("highlyVariable")
    return {
        **mapping,
        "embeddings": {
            "enabled": [ref for ref in embeddings["enabled"] if not carries("obsm", ref["key"])],
            "defaults": {slot: None if ref is not None and carries("obsm", ref["key"]) else ref for slot, ref in embeddings["defaults"].items()},
        },
        "knn": None if carries("obsp", mapping["knn"]) else mapping["knn"],
        "latent": None if carries("obsm", mapping["latent"]) else mapping["latent"],
        "highlyVariable": (
            None if gene_slot is not None and carries(gene_slot, highly_variable, mapping.get("modality")) else highly_variable
        ),
        "vectorFields": [
            binding for binding in mapping["vectorFields"]
            if not carries("obsm", binding["key"]) and not carries("obsm", binding["embedding"]["key"])
        ],
    }


# ---------------------------------------------------------------------------
# Where an element goes in the object


def _folded(name: str) -> str:
    """The form two names that are one folder share (the web app's
    ``folderKey``): Unicode composed (NFC), lower-cased as JavaScript's
    ``toLowerCase`` does (Python's ``str.lower``, the same full case
    mapping)."""
    return unicodedata.normalize("NFC", name).lower()


@dataclass(frozen=True)
class _Place:
    """Where an element of one slot goes: the object that holds it (the
    AnnData or MuData, a MuData's modality, or the raw matrix of either) and
    the attribute of it (``obs``, ``var``, ``obsm``, ``varm``, ``obsp``,
    ``uns``)."""

    owner: Any
    attribute: str
    #: The raw matrix's ``var`` and ``varm`` are written in place: ``Raw`` takes no new frame.
    raw: bool

    @property
    def holder(self) -> Any:
        return getattr(self.owner, self.attribute)

    def keys(self) -> list[str]:
        holder = self.holder
        return [str(key) for key in (holder.columns if self.attribute in ("obs", "var") else holder.keys())]

    def held_key(self, key: str) -> str | None:
        """The key the object holds an element under that is ``key``, or
        another spelling of it (letter case and Unicode form folded: a file
        system takes the two for one folder), or None."""
        keys = self.keys()
        if key in keys:
            return key
        folded = _folded(key)
        return next((held for held in keys if _folded(held) == folded), None)


def absent_modality_note(slot: str, key: str, modality: str) -> str:
    return (
        f"{element_words(slot, key, modality)} is an element of the modality '{modality}', which this object does not "
        "have; apply the session to the MuData (or the object) it was made on."
    )


def absent_raw_note(slot: str, key: str, modality: str | None) -> str:
    return f"{element_words(slot, key, modality)} is on the genes of the raw matrix, which this object does not have."


def folded_element_note(slot: str, key: str, modality: str | None, held: str) -> str:
    return (
        f"The object has {element_words(slot, held, modality)}, which differs only in letter case from "
        f"{element_words(slot, key, modality)}; it is never replaced."
    )


def with_element_note(slot: str, key: str, modality: str | None) -> str:
    return f"Written with {element_words(slot, key, modality)}, which is not applied."


def _place(adata: Any, slot: str, key: str, modality: str | None) -> _Place | str:
    """Where an element goes in ``adata``, or why it cannot go there: a
    modality the object does not have (an AnnData has none), or the raw
    matrix's genes on an object with no raw matrix. Nothing is written."""
    owner = adata
    if modality is not None:
        if not is_mudata(adata) or modality not in adata.mod:
            return absent_modality_note(slot, key, modality)
        owner = adata.mod[modality]
    if slot.startswith("raw."):
        raw = getattr(owner, "raw", None)
        if raw is None:
            return absent_raw_note(slot, key, modality)
        return _Place(owner=raw, attribute=slot.removeprefix("raw."), raw=True)
    return _Place(owner=owner, attribute=slot, raw=False)


# ---------------------------------------------------------------------------
# An element on the object's rows, by its structure


def _on_rows(rows: np.ndarray | None, n: int, size: int, what: str) -> np.ndarray | None:
    """The row of the object (or of its modality) each of an element's rows
    goes to, checked: ``rows`` the object's row of each scope row, None when
    the element's rows are the object's, in order (computed on every cell,
    or on the genes)."""
    if rows is None:
        if size != n:
            raise ValueError(f"This session's {what} holds {size} {plural(size, 'row')} for the {n} the object has.")
        return None
    if size != rows.size:
        raise ValueError(f"This session's {what} holds {size} {plural(size, 'row')} for the {rows.size} {plural(rows.size, 'cell')} it was computed on.")
    if rows.size and int(rows.max()) >= n:
        raise ValueError(f"This session's {what} was computed on a cell the object does not have.")
    return rows.astype(np.int64)


def _column(element: CarriedElement, rows: np.ndarray | None, index: pd.Index, what: str) -> pd.Series:
    """An ``obs`` (or ``var``) column over every row: a categorical with no
    category, a float column with NaN, an integer or boolean column masked
    (its nullable dtype) at a row outside the scope."""
    literals = element.literals
    kind = literals.get("kind")
    n = len(index)
    part = element.parts
    if kind == "categorical":
        at = _on_rows(rows, n, part["codes"].size, what)
        codes = np.full(n, -1, dtype=np.int64)
        codes[slice(None) if at is None else at] = part["codes"]
        categories = pd.Index([str(category) for category in literals["categories"]], dtype=object)
        return pd.Series(pd.Categorical.from_codes(codes, categories=categories, ordered=bool(literals.get("ordered"))), index=index)
    values = part["values"]
    at = _on_rows(rows, n, values.size, what)
    known = np.zeros(n, dtype=bool)
    known[slice(None) if at is None else at] = True
    if kind in ("nullable-integer", "nullable-boolean"):
        known[slice(None) if at is None else at] = part["mask"] == 0
    if kind == "numbers" and values.dtype.kind == "f":
        out = np.full(n, np.nan, dtype=values.dtype)
        out[slice(None) if at is None else at] = values
        return pd.Series(out, index=index)
    boolean = kind in ("booleans", "nullable-boolean")
    placed = np.zeros(n, dtype=bool if boolean else values.dtype)
    placed[slice(None) if at is None else at] = values.astype(placed.dtype)
    if bool(known.all()):
        return pd.Series(placed, index=index)
    # A row without a value is masked: pandas' nullable dtypes, as anndata writes them.
    array = pd.arrays.BooleanArray(placed, ~known) if boolean else pd.arrays.IntegerArray(placed, ~known)
    return pd.Series(array, index=index)


def _rows(element: CarriedElement, rows: np.ndarray | None, n: int, what: str) -> np.ndarray:
    """A dense array of rows over every row of the object: NaN at a row outside the scope."""
    shape = [int(extent) for extent in element.literals["shape"]]
    values = element.parts["values"].reshape(shape)
    at = _on_rows(rows, n, shape[0], what)
    if at is None:
        return np.array(values)
    if values.dtype.kind != "f":
        raise ValueError(f"This session's {what} holds whole numbers on some of the cells; a row outside them has no value to hold.")
    out = np.full((n, *shape[1:]), np.nan, dtype=values.dtype)
    out[at] = values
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
    rows = _on_rows(cells, n_obs, matrix.shape[0], what)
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
    (``{"$part", "shape"}``) as a numpy array of the type the session
    carries, and a sparse matrix (``{"$sparse", "format", "shape"}``) as
    scipy's."""
    if isinstance(value, list):
        return [_record(item, parts) for item in value]
    if not isinstance(value, dict):
        return value
    if isinstance(value.get("$part"), str):
        return np.array(parts[value["$part"]]).reshape([int(extent) for extent in value["shape"]])
    if isinstance(value.get("$sparse"), str):
        return _sparse(value, parts, f"{value['$sparse']}/")
    return {key: _record(item, parts) for key, item in value.items()}


#: What writes each ``(form, axis)`` of the structure table: a column of a
#: frame on the cells or on the genes, a dense array of rows on either, a
#: graph of the cells, an ``uns`` record. A structure of another pair is one
#: this version does not write (``_writer_of`` says so).
_WRITERS = {
    ("column", "cells"): "column",
    ("column", "genes"): "column",
    ("array", "cells"): "rows",
    ("array", "genes"): "rows",
    ("sparse", "cells"): "graph",
    ("value", None): "record",
}


def _structure(structure: str) -> dict[str, Any]:
    structures = computed_structures()["structures"]
    if structure not in structures:
        raise ValueError(
            f"This session holds a computed element of the structure {structure!r}, which this version of cellucid "
            "does not know; update the package."
        )
    entry: dict[str, Any] = structures[structure]
    return entry


def _writer_of(structure: str) -> str:
    entry = _structure(structure)
    writer = _WRITERS.get((entry["form"], entry["axis"]))
    if writer is None:
        raise ValueError(
            f"This version of cellucid does not write the structure {structure!r} ({entry['form']} on {entry['axis']}); update the package."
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
    replaced; ``obs``: the global ``obs`` columns among them, by key (what
    the labels of the step are planned against); ``record``: what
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


@dataclass
class _Decided:
    """One element of a result, its place in the object and its status (before the ``with`` rule)."""

    element: Mapping[str, Any]
    place: _Place | None
    status: str
    note: str | None


def _decide(
    element: Mapping[str, Any], result: Mapping[str, Any], adata: Any, *, owner: Mapping[str, str], has_values: bool, overwrite: bool,
) -> _Decided:
    """An element's status on its own: why it is not applied (no place for
    it, a key held in another letter case or held of the object's own, an
    earlier apply's without ``overwrite``, its values not in the file), or
    written, replaced, already there."""
    slot, key, modality = element["slot"], element["key"], element.get("modality")
    place = _place(adata, slot, key, modality)
    if isinstance(place, str):
        return _Decided(element, None, "not-applied", place)
    held = place.held_key(key)
    if held is not None and held != key:
        return _Decided(element, place, "not-applied", folded_element_note(slot, key, modality, held))
    if held is None and modality is not None and slot in ("obs", "obsm"):
        # A modality's per-cell element is presented as the dataset's `<modality>:<key>`: a global one of that name is another.
        presented = page_ref(slot, key, modality)[1]
        shown = _Place(owner=adata, attribute=slot, raw=False).held_key(presented)
        if shown is not None:
            return _Decided(element, place, "not-applied", taken_element_note(slot, shown, None))
    by = owner.get(element_name(slot, key, modality))
    if held is not None and by == result["id"]:
        return _Decided(element, place, "unchanged", None)
    if held is not None and by is None:
        return _Decided(element, place, "not-applied", taken_element_note(slot, key, modality))
    if not has_values:
        why = "pushed" if result.get("method") == PUSHED_METHOD else "intermediate" if element.get("role") == "intermediate" else "final"
        return _Decided(element, place, "not-applied", RECIPE_ONLY_NOTES[why])
    if held is None:
        return _Decided(element, place, "write", None)
    if overwrite:
        return _Decided(element, place, "replace", REPLACED_ELEMENT_NOTE)
    return _Decided(element, place, "not-applied", owned_element_note(slot, key, modality))


def _apply_with_rule(decided: list[_Decided]) -> None:
    """An element written only with another of its result (its structure's
    ``with``: PCA's loadings and record with its latent space) is not
    applied when that one is not: an object never holds loadings beside
    another computation's scores."""
    for entry in decided:
        joined = _structure(entry.element["structure"])["with"]
        if joined is None or entry.status == "not-applied":
            continue
        latent = next((other for other in decided if other.element["structure"] == joined), None)
        if latent is not None and latent.status == "not-applied":
            entry.status = "not-applied"
            entry.note = with_element_note(latent.element["slot"], latent.element["key"], latent.element.get("modality"))


def _values_of(
    element: Mapping[str, Any], place: _Place, adata: Any, held_result: CarriedResult, result_id: str,
) -> Any:
    """An element's values on the rows of the object (or modality) it is
    written into: a value a cell on the cells its result was computed on, a
    gene's on every gene of its axis, a record as scanpy keeps one."""
    from ._mudata import modality_rows

    slot, key, modality = element["slot"], element["key"], element.get("modality")
    assert held_result.elements is not None
    values = held_result.elements.get((slot, key, modality))
    what = element_words(slot, key, modality)
    if values is None:
        raise ValueError(f"This session carries the computed result {result_id[:12]}… without its {what}.")
    writer = _writer_of(element["structure"])
    if writer == "record":
        return _record(values.literals["value"], values.parts)
    if writer == "graph":
        return _graph(values, held_result.cells, int(adata.n_obs), what)
    on_cells = _structure(element["structure"])["axis"] == "cells"
    rows: np.ndarray | None = None
    if on_cells:
        # A modality's rows are its own: each scope cell's row through the MuData's obsmap.
        rows = held_result.cells if modality is None else modality_rows(adata, modality, held_result.cells, what)
    if writer == "column":
        return _column(values, rows, place.holder.index, what)
    return _rows(values, rows, int(place.owner.n_obs if on_cells else place.owner.n_vars), what)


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
    rows: list[dict[str, Any]] = []
    writes: list[_ComputedWrite] = []
    obs: dict[str, pd.Series] = {}
    wrote: dict[str, dict[str, Any]] = {}
    for result in results:
        held_result = carried.get(result["id"])
        has_values = held_result is not None and held_result.elements is not None
        scope = result["recipe"].get("scope") if isinstance(result.get("recipe"), Mapping) else None
        scoped = scope.get("n") if isinstance(scope, Mapping) else None
        decided = [
            _decide(element, result, adata, owner=owner, has_values=has_values, overwrite=overwrite) for element in result["elements"]
        ]
        _apply_with_rule(decided)
        for decision in decided:
            element = decision.element
            slot, key, modality = element["slot"], element["key"], element.get("modality")
            name = element_name(slot, key, modality)
            # The cells its result was computed on, for an element on an axis (a value a cell or a gene).
            on_axis = _structure(element["structure"])["axis"] is not None
            rows.append(_row(name, scoped if on_axis and isinstance(scoped, int) and not isinstance(scoped, bool) else None, decision.status, decision.note))
            if decision.status not in ("write", "replace"):
                continue
            assert decision.place is not None and held_result is not None
            made = _values_of(element, decision.place, adata, held_result, result["id"])
            if slot == "obs" and modality is None:
                obs[key] = made
            writes.append(_ComputedWrite(slot=slot, key=key, modality=modality, value=made))
            wrote.setdefault(result["id"], {"method": result["method"], "recipe": result["recipe"], "keys": []})["keys"].append(name)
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


def write_column(place: _Place, key: str, values: pd.Series | np.ndarray) -> None:
    """Write one column of a frame (``obs``, ``var``, the raw matrix's
    ``var``): a new one after the frame's own, one of the same key replaced
    in its place. A frame of the object is set anew with the column in it;
    the raw matrix's is written in place (anndata's ``Raw`` takes no new
    frame). A series keeps its pandas dtype (a nullable one among them)."""
    column = values
    if isinstance(values, pd.Series):
        column = values.array if isinstance(values.dtype, pd.api.extensions.ExtensionDtype) else values.to_numpy()
    if place.raw:
        place.holder[key] = column
    else:
        frame = place.holder.copy(deep=False)
        frame[key] = column
        setattr(place.owner, place.attribute, frame)


def write_computed(adata: Any, writes: list[_ComputedWrite]) -> None:
    """Write the computed elements of a plan into the object: a column of a
    frame (``obs``, ``var``, the raw matrix's ``var``) by :func:`write_column`,
    an array (``obsm``, ``varm``, ``obsp``, the raw matrix's ``varm``) and an
    ``uns`` record under its key; a modality's into the modality."""
    for write in writes:
        place = _place(adata, write.slot, write.key, write.modality)
        assert isinstance(place, _Place)
        if place.attribute in ("obs", "var"):
            write_column(place, write.key, write.value)
        else:
            place.holder[write.key] = write.value
