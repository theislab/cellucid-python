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
  record with its ``X_pca``, a diffusion map's eigenvalues with its
  eigenvectors) is not applied when that one is not, and an element that
  follows its labeling is not applied where the grouping column is not the
  one it was computed by; ``remove``: one the object holds from this result
  already whose grouping column this apply replaces or relabels away from
  the categories it was computed by, taken off the object with why. A data
  frame whose column names a store cannot hold is the session's defect,
  refused before anything is written.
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
  ``(frame, cells)``        a data frame of float32 columns named   the cells
                            as the session names them, NaN rows
                            outside, indexed by ``obs_names``
  ``(frame, genes)``        the same, indexed by the axis's         every gene of the axis
                            ``var_names``
  ``(sparse, cells)``       a CSR matrix, no edge outside           the cells, both ways
  ``(value, None)``         a dict as scanpy keeps one, its         none
                            arrays numpy arrays of the type the
                            session carries
  ``(cell, None)``          one cell as its row among the           none
                            object's cells, from 0 (``int64``,
                            scanpy's ``iroot``)
  ``(cells, None)``         cells as the object's names of them     none
                            (an object array, Palantir's
                            waypoints)
  ========================  ======================================  ===========================
- **Cells by original position.** A session names a cell by its original
  position. A cell (``uns['iroot']``) is written as its row on the object,
  and cells (``uns['palantir_waypoints']``) as the object's names of them:
  the row a scanpy reader indexes by and the names Palantir reads. A
  modality's are its own rows and names, through the MuData's ``obsmap``.
- **Follows its labeling.** An element whose structure follows the labeling
  its result read (``follows``: PAGA's ``uns['paga']`` and its
  ``uns['<groups>_sizes']``) holds its entries by that column's categories
  in order. It is written only where the grouping column, as this apply
  leaves the object, holds exactly those categories in order (a category the
  apply renames counts as itself); otherwise it is not applied, with why:
  the grouping is a computed column this apply does not write, the object
  has no such column, or its categories are others (merged, added, dropped,
  reordered, another column under the key). One the object holds already
  is held to the same rule (against the object's own column where the
  grouping is not applied), whether or not the step mounts its result: the
  record keeps each such element's labeling with its result, and the apply
  that changes its column takes it off the object, with the same why. A
  modality's own (PAGA by a
  modality's grouping, as ``sc.tl.paga(mdata['rna'], groups='cell_type')``
  writes it into the modality) is by the modality's column, which an apply
  never relabels.
- **On the object's rows.** A result holds one value a cell of its scope
  (the cells it was computed on, by original position); the object's other
  cells hold what the structure's ``outside`` says: no category (a
  categorical's missing value), NaN, a masked value, no edge. An element of
  the genes holds a value for every gene of its axis.
- **The record.** ``uns['cellucid']['computed']`` (JSON text: a list of the
  history model's ``AppliedComputed``, ``{id, method, recipe, keys,
  follows}``) names each result the object holds elements of, with the
  recipe that says how they were made, and the labeling each element by a
  labeling's categories was computed by (:func:`computed_applied` reads
  it).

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
#: What a person does once an element by a labeling's groups is no longer by its column's categories (the web app's
#: ``COMPUTE_AGAIN``, ``data/anndata/paga-record.js``).
COMPUTE_AGAIN = "Compute it again on the column as it is now."
#: The name of a data frame's index in a store (anndata's ``_index``): no column of a frame takes it.
FRAME_INDEX = "_index"


#: The version of ``computed_structures.json`` this package reads: each
#: structure with its own ``form`` (a slot takes several) and ``follows``.
STRUCTURES_SCHEMA = 4


@cache
def computed_structures() -> dict[str, Any]:
    """What each kind of computed element is (``computed_structures.json``,
    the web app's ``STRUCTURES``): for each structure its ``slot``, the
    ``form`` it takes there (a slot takes several: ``obsm`` an ``array`` or
    a ``frame``, ``uns`` a ``value``, a ``cell`` or ``cells``) and the
    ``axis`` of that slot, its ``encoding`` (anndata's own
    ``encoding-type``), what a cell outside the result's scope holds
    (``outside``), what a gene the method did not use holds (``unused``),
    what landing does with it in the viewer (``lands``), the structure it
    is written with (``with``) and what its values are by besides its rows
    (``follows``: ``labeling``, the categories of the grouping its result
    read); and scanpy's records that name an ``obs`` column (``groupings``:
    what follows a column an apply renames, ``._groupings``)."""
    text = resources.files("cellucid").joinpath("computed_structures.json").read_text(encoding="utf-8")
    document = json.loads(text)
    if not isinstance(document, dict) or document.get("schema") != STRUCTURES_SCHEMA or not isinstance(document.get("structures"), dict):
        raise ValueError(
            f"computed_structures.json is not the structure table this version reads (schema {STRUCTURES_SCHEMA}); update the package."
        )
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
    ``<modality>:slot/key`` (``rna:obsm/X_pca``), and ``follows``: of those,
    each element by the categories of a labeling (a graph of groups, each
    group's size) with that labeling, ``{key, groups, categories}``, what
    every later apply holds it to. Written by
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
    return computed_record_of(getattr(adata, "uns", None))


def computed_record_of(uns: Any) -> list[dict[str, Any]]:
    """:func:`computed_applied` of an object's ``uns`` (a file's, read as a mapping)."""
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


def computed_obsm_entries(value: Any) -> list[dict[str, Any]]:
    """The ``obsm`` elements the results of a ``computed`` value present,
    as entries of the obsm column name rule (:mod:`._obsm_fields`), by the
    name the viewer gives them (:func:`page_ref`): a data frame's columns
    and an array's width, as each element's ``about`` says. A field naming
    one of their columns (``X_diffmap[1]``) is the session's own, as a
    computed ``obs`` column is."""
    results = value.get("results", []) if isinstance(value, Mapping) else []
    entries: list[dict[str, Any]] = []
    for result in results:
        for element in result["elements"]:
            if element["slot"] != "obsm":
                continue
            key = page_ref(element["slot"], element["key"], element.get("modality"))[1]
            about = element.get("about") if isinstance(element.get("about"), Mapping) else {}
            columns = about.get("columns")
            if isinstance(columns, list):
                entries.append({"key": key, "kind": "frame", "columns": [str(column) for column in columns]})
                continue
            shape = about.get("shape")
            width = 0
            if isinstance(shape, list) and len(shape) in (1, 2) and all(isinstance(extent, int) for extent in shape):
                width = 1 if len(shape) == 1 else shape[1]
            entries.append({"key": key, "kind": "array", "width": width})
    return entries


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
    carries, a sparse matrix (``{"$sparse", "format", "shape"}``) as
    scipy's, and an empty list as an empty array of text."""
    if isinstance(value, list):
        # A list of nothing is text, as the web app's element writer writes one (a gene list none of whose genes
        # was found): anndata writes an empty object array as text, an empty list as float64.
        return [_record(item, parts) for item in value] if value else np.array([], dtype=object)
    if not isinstance(value, dict):
        return value
    if isinstance(value.get("$part"), str):
        return np.array(parts[value["$part"]]).reshape([int(extent) for extent in value["shape"]])
    if isinstance(value.get("$sparse"), str):
        return _sparse(value, parts, f"{value['$sparse']}/")
    return {key: _record(item, parts) for key, item in value.items()}


def require_frame_columns(columns: Any, width: int, what: str) -> list[str]:
    """A data frame's column names as a session names them, checked as the
    store checks them where it keeps a frame (the web app's
    ``requireFrameColumns``): one a column, each a name a store can hold,
    none the index's, none twice in another letter case. A session file made
    elsewhere is refused here, as its defect: nothing is renamed."""
    from ..prepare_data._inputs import require_distinct_element_keys, require_element_key

    label = f"This session's {what}: a column"
    if not isinstance(columns, list) or len(columns) != width:
        held = len(columns) if isinstance(columns, list) else 0
        raise ValueError(f"This session's {what} names {held} of its {width} {plural(width, 'column')}.")
    for column in columns:
        require_element_key(column, label)
        if column == FRAME_INDEX:
            raise ValueError(f"{label} is named '{FRAME_INDEX}', the name of its index.")
    require_distinct_element_keys(columns, label)
    return list(columns)


def _frame(element: CarriedElement, rows: np.ndarray | None, index: pd.Index, what: str) -> pd.DataFrame:
    """A data frame of numbers over every row (the cells, NaN at a row
    outside the scope; or every gene of the axis), its columns named as the
    session names them, indexed by the object's names on that axis (anndata
    takes an ``obsm`` or ``varm`` frame only so)."""
    shape = [int(extent) for extent in element.literals["shape"]]
    columns = require_frame_columns(element.literals.get("columns"), shape[1], what)
    values = _rows(element, rows, len(index), what)
    return pd.DataFrame(values, index=index, columns=pd.Index(columns, dtype=object))


def _cell_rows(positions: np.ndarray, adata: Any, modality: str | None, what: str) -> np.ndarray:
    """The row of each cell (by original position) on the object, or on its
    modality's own rows through the MuData's ``obsmap``: an object's cells
    are in their original order (an apply refuses one in a stored order), so
    a cell's row is its position. A cell the object does not have is the
    session's defect, refused with how many there are."""
    from ._mudata import modality_rows

    n_obs = int(adata.n_obs)
    outside = int(np.count_nonzero(positions >= n_obs))
    if outside:
        raise ValueError(f"This session's {what} names {outside} {plural(outside, 'cell')} the object does not have.")
    return positions if modality is None else modality_rows(adata, modality, positions, what)


def _cell(element: CarriedElement, adata: Any, modality: str | None, what: str) -> np.int64:
    """One cell as its row among the object's (or its modality's) cells,
    from 0: scanpy's ``iroot``."""
    position = element.literals.get("cell")
    if isinstance(position, bool) or not isinstance(position, int) or position < 0:
        raise ValueError(f"This session's {what} names no cell.")
    return np.int64(_cell_rows(np.asarray([position], dtype=np.int64), adata, modality, what)[0])


def _cells(element: CarriedElement, owner: Any, adata: Any, modality: str | None, what: str) -> np.ndarray:
    """Cells, in the order the session keeps them, as the object's (or its
    modality's) names of them: Palantir's waypoints."""
    positions = np.asarray(element.parts["values"]).astype(np.int64)
    rows = _cell_rows(positions, adata, modality, what)
    return np.asarray(owner.obs_names[rows], dtype=object)


#: What writes each ``(form, axis)`` of the structure table: a column of a
#: frame on the cells or on the genes, a dense array of rows on either, a
#: data frame of named columns on either, a graph of the cells, an ``uns``
#: record, a cell, cells. A structure of another pair is one this version
#: does not write (``_writer_of`` says so).
_WRITERS = {
    ("column", "cells"): "column",
    ("column", "genes"): "column",
    ("array", "cells"): "rows",
    ("array", "genes"): "rows",
    ("frame", "cells"): "frame",
    ("frame", "genes"): "frame",
    ("sparse", "cells"): "graph",
    ("value", None): "record",
    ("cell", None): "cell",
    ("cells", None): "cells",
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
    replaced; ``removes``: those taken off the object (the ``follows`` rule's,
    each its ``value`` None); ``record``: what ``uns['cellucid']['computed']``
    becomes (JSON text), or None when it stays as it is.
    """

    rows: list[dict[str, Any]]
    writes: list[_ComputedWrite]
    removes: list[_ComputedWrite]
    record: str | None


def _row(name: str, cells: int | None, status: str, note: str | None = None) -> dict[str, Any]:
    """The plan row of one computed element."""
    return {"kind": COMPUTED_KIND, "domain": COMPUTED_DOMAIN, "name": name, "column": None, "from": [],
            "cells": cells, "status": status, "note": note}


@dataclass
class _Decided:
    """One element of a result: its place in the object, its status and
    note, and the value it is written as when it is written or replaced."""

    element: Mapping[str, Any]
    place: _Place | None
    status: str
    note: str | None
    value: Any = None


@dataclass(frozen=True)
class DecidedResult:
    """One result a step mounts and its elements as :func:`decide_computed` decides them; or, ``result`` None, the
    elements of no result of the step that the ``follows`` rule takes off the object (:func:`follow_labelings`)."""

    result: Mapping[str, Any] | None
    entries: list[_Decided]


def _decide(
    element: Mapping[str, Any], result: Mapping[str, Any], adata: Any, *, owner: Mapping[str, str], has_values: bool, overwrite: bool,
    renamed: Mapping[str, str],
) -> _Decided:
    """An element's status on its own: why it is not applied (no place for
    it, a key held in another letter case or held of the object's own, an
    earlier apply's without ``overwrite``, its values not in the file), or
    written, replaced, already there. A column of the result that the step
    renames (``renamed``), which the object holds under its new name from
    that result already (an earlier apply renamed it, and its record with
    it), is there already."""
    slot, key, modality = element["slot"], element["key"], element.get("modality")
    place = _place(adata, slot, key, modality)
    if isinstance(place, str):
        return _Decided(element, None, "not-applied", place)
    held = place.held_key(key)
    if held is None and slot == "obs" and modality is None and key in renamed:
        now = renamed[key]
        if owner.get(element_name("obs", now, None)) == result["id"] and place.held_key(now) == now:
            return _Decided(element, place, "unchanged", None)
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
    ``with``: PCA's loadings and record with its latent space, a diffusion
    map's eigenvalues with its eigenvectors) is not applied when that one is
    not: an object never holds loadings beside another computation's
    scores, nor eigenvalues beside another computation's eigenvectors."""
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
    gene's on every gene of its axis, a record as scanpy keeps one, a cell
    as its row and cells as their names."""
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
    if writer == "cell":
        return _cell(values, adata, modality, what)
    if writer == "cells":
        return _cells(values, place.owner, adata, modality, what)
    if writer == "graph":
        return _graph(values, held_result.cells, int(adata.n_obs), what)
    on_cells = _structure(element["structure"])["axis"] == "cells"
    rows: np.ndarray | None = None
    if on_cells:
        # A modality's rows are its own: each scope cell's row through the MuData's obsmap.
        rows = held_result.cells if modality is None else modality_rows(adata, modality, held_result.cells, what)
    if writer == "column":
        return _column(values, rows, place.holder.index, what)
    if writer == "frame":
        return _frame(values, rows, place.owner.obs_names if on_cells else place.owner.var_names, what)
    return _rows(values, rows, int(place.owner.n_obs if on_cells else place.owner.n_vars), what)


def decide_computed(
    value: Any,
    adata: Any,
    carried: Mapping[str, CarriedResult],
    *,
    overwrite: bool,
    renamed: Mapping[str, str],
) -> list[DecidedResult]:
    """Each element of every computed result a step mounts, in the value's
    order, with its status and note decided on its own, then by the ``with``
    rule over its result's, and the value it is written as when it is
    written or replaced (made once; a session's defect is refused here,
    before anything is written). ``renamed``: the obs columns the step
    renames, each to its new name. The ``follows`` rule needs the labels
    plan, and is decided after it (:func:`follow_labelings`), the rows last
    (:func:`computed_rows`)."""
    results = value.get("results", []) if isinstance(value, Mapping) else []
    owner = {name: entry["id"] for entry in computed_applied(adata) for name in entry["keys"]}
    out: list[DecidedResult] = []
    for result in results:
        held_result = carried.get(result["id"])
        has_values = held_result is not None and held_result.elements is not None
        decided = [
            _decide(element, result, adata, owner=owner, has_values=has_values, overwrite=overwrite, renamed=renamed)
            for element in result["elements"]
        ]
        _apply_with_rule(decided)
        for entry in decided:
            if entry.status in ("write", "replace"):
                assert entry.place is not None and held_result is not None
                entry.value = _values_of(entry.element, entry.place, adata, held_result, result["id"])
        out.append(DecidedResult(result=result, entries=decided))
    return out


def computed_obs_columns(decided: list[DecidedResult]) -> dict[str, pd.Series]:
    """The global ``obs`` columns a decided plan writes, by key: what the
    labels, fields and colors of the step are planned against."""
    return {
        entry.element["key"]: entry.value
        for each in decided for entry in each.entries
        if entry.status in ("write", "replace") and entry.element["slot"] == "obs" and entry.element.get("modality") is None
    }


def computed_presented(decided: list[DecidedResult], adata: Any) -> tuple[dict[str, Any], dict[str, Any]]:
    """The ``obs`` columns and ``obsm`` elements a decided plan writes, each
    by the name the viewer gives it (:func:`page_ref`), a modality's placed
    among the cells as a MuData's own are
    (:class:`._mudata.MuDataSessionView`): what a person's copy of a field
    reads, planned against the object as the apply leaves it, as the
    viewer's copy reads the field it shows."""
    from ._mudata import _placed_column, _PlacedRows, _placement

    obs: dict[str, Any] = {}
    obsm: dict[str, Any] = {}
    for each in decided:
        for entry in each.entries:
            slot, key, modality = entry.element["slot"], entry.element["key"], entry.element.get("modality")
            if entry.status not in ("write", "replace") or slot not in ("obs", "obsm"):
                continue
            value = entry.value
            if modality is not None:
                rows = _placement(adata, modality)
                if slot == "obs":
                    value = pd.Series(_placed_column(value, rows), index=adata.obs_names)
                elif isinstance(value, pd.DataFrame):
                    # A MuData presents no modality's data frame among the cells.
                    continue
                else:
                    value = _PlacedRows(value, rows)
            (obs if slot == "obs" else obsm)[page_ref(slot, key, modality)[1]] = value
    return obs, obsm


def grouping_not_applied_note(column: str) -> str:
    return f"Computed by the groups of {column}, which is not applied."


def grouping_absent_note(column: str) -> str:
    return f"Computed by the groups of {column}, which this object does not have."


def unaligned_note(key: str, groups: str, recorded: list[str], categories: list[str] | None) -> str | None:
    """Why an element by a labeling's categories (``recorded``, in order) is
    not by the categories the grouping column holds now (``categories``,
    None when it holds none), or None when it is: the rule the viewer's
    PAGA overlay draws by (the web app's ``pagaAligned``), held to every
    structure that follows its labeling (a dendrogram as a graph of groups),
    so its words name no method."""
    column = f"obs['{groups}']"
    if categories is None:
        return f"uns['{key}'] is by the groups of {column}, which this dataset does not hold as categories."
    again = COMPUTE_AGAIN
    if len(recorded) != len(categories):
        return (f"Computed by the {len(recorded):,} {plural(len(recorded), 'group')} {column} had; it now has "
                f"{len(categories)}. {again}")
    if recorded == categories:
        return None
    return f"Computed by the groups {column} had; its categories changed since. {again}"


#: The statuses of an element the ``follows`` rule holds to its grouping: one the apply writes, and one the object holds.
_FOLLOWED_STATUSES = ("write", "replace", "unchanged")


def element_of_name(name: str) -> tuple[str, str, str | None] | None:
    """The element a name stands for (:func:`element_name`'s ``slot/key``, a modality's ``<modality>:slot/key``) as
    ``(slot, key, modality)``: a ``:`` after the first ``/`` is the key's own. None for a name that is no element."""
    slash, colon = name.find("/"), name.find(":")
    modality = name[:colon] if 0 <= colon < slash else None
    rest = name if modality is None else name[colon + 1:]
    slot, sep, key = rest.partition("/")
    if not sep or not key or not slot:
        return None
    return slot, key, modality


def earlier_labels(earlier: list[dict[str, Any]]) -> dict[str, dict[str, str]]:
    """By the obs column the object holds now, each label an earlier apply gave a category and the category it was
    before any apply renamed it: the renames earlier applies recorded (``Provenance.renamed``, oldest first), each
    column followed through the applies that renamed it. A category renamed counts as itself
    (:func:`follow_labelings`), whatever step renamed it."""
    by_column: dict[str, dict[str, str]] = {}
    for entry in earlier:
        if entry["kind"] == "column":
            moved = by_column.pop(entry["from"], None)
            if moved is not None:
                by_column[entry["to"]] = moved
        elif entry["kind"] == "category":
            labels = by_column.setdefault(entry["column"], {})
            labels[entry["to"]] = labels.get(entry["from"], entry["from"])
    return by_column


def follow_labelings(
    decided: list[DecidedResult], adata: Any, obs: pd.DataFrame, labels: Any, earlier: list[dict[str, Any]],
) -> DecidedResult | None:
    """The ``follows`` rule: an element by the categories of the labeling
    its result read (a structure whose ``follows`` is ``labeling``: a graph
    of groups, each group's size) is written only where that column, as
    this apply leaves the object, holds exactly the categories the element
    records (its ``about``'s ``groups`` and ``categories``), in order, a
    category the session renames counting as itself: in this apply, or in an
    earlier one, whose label the column holds now. The column is the one the
    object holds under the element's key before the apply (or that this
    apply renames to it, or an earlier one renamed from it); a rename the
    apply makes takes the element along, and it names the column by its new
    name (``._groupings``; ``groups`` in the record of computed results,
    :func:`computed_rows`). Otherwise it is not applied, with why: the
    grouping is a computed column this apply does not write, the object has
    no such column, or its categories are others (merged, added, dropped,
    reordered). One
    the object holds already is held to the same rule against the column as
    the apply leaves it (the object's own, where the grouping is not
    applied), whether or not the step mounts its result: one of a result the
    step mounts (``unchanged``) by the labeling the result records, and every
    other the object's record lists (``uns['cellucid']['computed']``, each
    entry's ``follows``: a result the step no longer mounts, or one held
    under a key another result of the step is not applied to) by the
    labeling the record keeps. The apply that replaces or relabels that
    column takes it off the object (``remove``), with the same why. A
    modality's own element is by its modality's column, which an apply never
    relabels: held to its categories as computed or stored.

    ``obs``: the global ``obs`` with the computed columns of the plan
    written; ``labels``: the labels plan over it (``._labels._plan_labels``);
    ``earlier``: the renames earlier applies recorded, oldest first. Returns the elements the record lists that no result of the step decides
    and that no longer follow their grouping, each to ``remove``, or None.
    """
    from ._groupings import column_names_after
    from ._labels import _labels_of, label_text

    entries = [entry for each in decided for entry in each.entries]
    before = {new: old for old, new in labels.rename.items()}
    # A name an earlier apply renamed, to the column the object holds by it now.
    held_as = column_names_after([str(name) for name in obs.columns], {}, earlier)
    relabeled = {plan.name: plan.values for plan in labels.replaced}
    restored = earlier_labels(earlier)

    def unfollowed_note(key: str, groups: str, categories: list[Any], modality: str | None, held_already: bool) -> str | None:
        """Why an element by ``groups``' ``categories`` does not follow the column as this apply leaves it, or None."""
        column = element_words("obs", groups, modality)
        grouping = next(
            (other for other in entries
             if other.element["slot"] == "obs" and other.element["key"] == groups and other.element.get("modality") == modality),
            None,
        )
        if not held_already and grouping is not None and grouping.status == "not-applied":
            return grouping_not_applied_note(column)
        recorded = [str(category) for category in categories]
        if modality is not None:
            # A modality's obs is never relabeled by an apply: its column, as this apply writes it or as stored, holds
            # the categories recorded, in order.
            if grouping is not None and grouping.status in ("write", "replace"):
                held_column = grouping.value
            elif groups in adata.mod[modality].obs.columns:
                held_column = adata.mod[modality].obs[groups]
            else:
                return grouping_absent_note(column)
            held = _labels_of(held_column)
            return unaligned_note(key, groups, recorded, None if held is None else [label_text(category) for category in held])
        # The column the key names in the object before the apply: held under it, renamed to it by this apply, or
        # renamed from it by an earlier one. A rename takes the element along with it.
        source = groups if groups in obs.columns else before.get(groups, held_as.get(groups))
        if source is None:
            return grouping_absent_note(column)
        held = _labels_of(obs[source])
        if held is None:
            return unaligned_note(key, groups, recorded, None)
        # A category an earlier apply renamed is the one it was renamed from.
        before_renames = restored.get(source, {})
        shown = [before_renames.get(label_text(category), label_text(category)) for category in held]
        # A category renamed counts as itself; categories merged by the apply are fewer, and say so.
        after = _labels_of(relabeled[source]) if source in relabeled else None
        if after is not None and len(after) != len(shown):
            shown = [label_text(category) for category in after]
        return unaligned_note(key, groups, recorded, shown)

    # The elements a result of the step holds to its labeling here: the record's labeling of them is not asked.
    examined: set[str] = set()
    for entry in entries:
        element = entry.element
        if _structure(element["structure"])["follows"] != "labeling" or entry.status not in _FOLLOWED_STATUSES:
            continue
        modality = element.get("modality")
        examined.add(element_name(element["slot"], element["key"], modality))
        about = element.get("about")
        groups = about.get("groups") if isinstance(about, Mapping) else None
        categories = about.get("categories") if isinstance(about, Mapping) else None
        if not isinstance(groups, str) or not isinstance(categories, list):
            raise ValueError(
                f"This session's {element_words(element['slot'], element['key'], modality)} is by the categories of a labeling, "
                "and does not say which (its about's groups and categories)."
            )
        held_already = entry.status == "unchanged"
        note = unfollowed_note(element["key"], groups, categories, modality, held_already)
        if note is not None:
            entry.status = "remove" if held_already else "not-applied"
            entry.note = note
    # Every other element the object's record lists by a labeling, by the labeling the record keeps with it.
    by_name = {element_name(entry.element["slot"], entry.element["key"], entry.element.get("modality")): entry for entry in entries}
    held_followers: list[_Decided] = []
    for applied in computed_applied(adata):
        for follower in applied["follows"]:
            other = by_name.get(follower["key"])
            if follower["key"] in examined or (other is not None and other.status != "not-applied"):
                continue
            ref = element_of_name(follower["key"])
            if ref is None:
                continue
            slot, key, modality = ref
            place = _place(adata, slot, key, modality)
            if isinstance(place, str) or place.held_key(key) != key:
                continue
            note = unfollowed_note(key, follower["groups"], follower["categories"], modality, True)
            if note is not None:
                held_followers.append(_Decided({"slot": slot, "key": key, "modality": modality}, place, "remove", note))
    return DecidedResult(result=None, entries=held_followers) if held_followers else None


def computed_rows(decided: list[DecidedResult], adata: Any, names: Mapping[str, str]) -> _ComputedPlan:
    """The rows of a decided plan, the elements it writes and takes off the
    object, and what the object's record of computed results becomes: each
    earlier entry with the keys it still holds, then what this apply wrote.
    Each entry's ``follows`` keeps the labeling of every element of it the
    object holds by one (a structure whose ``follows`` is ``labeling``), as
    the element's result records it: what a later apply holds the element
    to, whether or not its step mounts the result (:func:`follow_labelings`).
    A column renamed is named by its name in the object once the apply is
    made (``names``, :func:`._groupings.column_names_after`), as the object
    holds it: an ``obs`` column's key, the labeling an element follows
    (``groups``), and the key scanpy names a record by its column
    (``dendrogram_<column>``, ``<column>_sizes``), which the apply moves
    (one moved onto a key another entry lists takes that key off it)."""
    earlier = computed_applied(adata)
    rows: list[dict[str, Any]] = []
    writes: list[_ComputedWrite] = []
    removes: list[_ComputedWrite] = []
    wrote: dict[str, dict[str, Any]] = {}
    for each in decided:
        result = each.result
        recipe = result.get("recipe") if result is not None else None
        scope = recipe.get("scope") if isinstance(recipe, Mapping) else None
        scoped = scope.get("n") if isinstance(scope, Mapping) else None
        for entry in each.entries:
            element = entry.element
            slot, key, modality = element["slot"], element["key"], element.get("modality")
            name = element_name(slot, key, modality)
            # The cells its result was computed on, for an element on an axis (a value a cell or a gene).
            on_axis = "structure" in element and _structure(element["structure"])["axis"] is not None
            rows.append(_row(name, scoped if on_axis and isinstance(scoped, int) and not isinstance(scoped, bool) else None, entry.status, entry.note))
            if entry.status == "remove":
                removes.append(_ComputedWrite(slot=slot, key=key, modality=modality, value=None))
            if entry.status not in ("write", "replace"):
                continue
            assert result is not None
            writes.append(_ComputedWrite(slot=slot, key=key, modality=modality, value=entry.value))
            applied = wrote.setdefault(result["id"], {"method": result["method"], "recipe": result["recipe"], "keys": [], "follows": []})
            applied["keys"].append(name)
            if _structure(element["structure"])["follows"] == "labeling":
                about = element["about"]
                applied["follows"].append({"key": name, "groups": about["groups"], "categories": [str(category) for category in about["categories"]]})

    from ._groupings import moved_grouping_key

    def renamed_key(name: str) -> str:
        """A key as the object holds it once the apply's renames are made."""
        ref = element_of_name(name)
        if ref is None or ref[2] is not None:
            return name
        slot, key, _ = ref
        to = names.get(key) if slot == "obs" else moved_grouping_key(key, names) if slot == "uns" else None
        return name if to is None else element_name(slot, to, None)

    def renamed_follower(follower: dict[str, Any]) -> dict[str, Any]:
        """A labeling an element follows, as the object names it once the apply is made (a modality's never)."""
        ref = element_of_name(follower["key"])
        to = names.get(follower["groups"]) if ref is not None and ref[2] is None else None
        return follower if to is None else {**follower, "groups": to}

    renames = any(
        any(renamed_key(name) != name for name in applied["keys"])
        or any(renamed_follower(follower) is not follower for follower in applied["follows"])
        for applied in earlier
    )
    if not wrote and not removes and not renames:
        return _ComputedPlan(rows=rows, writes=writes, removes=removes, record=None)
    # The record: each earlier result with the keys it still holds, then what this apply wrote.
    taken = {name for applied in wrote.values() for name in applied["keys"]}
    taken |= {element_name(remove.slot, remove.key, remove.modality) for remove in removes}
    entries: list[dict[str, Any]] = []
    for applied in earlier:
        kept = [name for name in applied["keys"] if name not in taken]
        follows = [follower for follower in applied["follows"] if follower["key"] not in taken]
        again = wrote.pop(applied["id"], None)
        if again is not None:
            entries.append({"id": applied["id"], "method": again["method"], "recipe": again["recipe"],
                            "keys": [*kept, *again["keys"]], "follows": [*follows, *again["follows"]]})
        elif kept:
            entries.append({**applied, "keys": kept, "follows": follows})
    entries.extend({"id": result_id, **applied} for result_id, applied in wrote.items())
    # A key moved onto another the record lists replaces it there, as the apply writes it.
    moved_onto = {renamed_key(name) for applied in entries for name in applied["keys"] if renamed_key(name) != name}
    renamed_entries = []
    for applied in entries:
        kept = [name for name in applied["keys"] if renamed_key(name) != name or name not in moved_onto]
        if not kept:
            continue
        renamed_entries.append({
            **applied, "keys": [renamed_key(name) for name in kept],
            "follows": [{**renamed_follower(follower), "key": renamed_key(follower["key"])} for follower in applied["follows"] if follower["key"] in kept],
        })
    entries = renamed_entries
    for index, applied in enumerate(entries):
        _rules.check_record("AppliedComputed", applied, f"computed[{index}]")
    record = json.dumps(entries, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return _ComputedPlan(rows=rows, writes=writes, removes=removes, record=record)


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
    an array or a data frame (``obsm``, ``varm``, ``obsp``, the raw matrix's
    ``varm``) and an ``uns`` value (a record, a cell's row, cells' names)
    under its key; a modality's into the modality."""
    for write in writes:
        place = _place(adata, write.slot, write.key, write.modality)
        assert isinstance(place, _Place)
        if place.attribute in ("obs", "var"):
            write_column(place, write.key, write.value)
        else:
            place.holder[write.key] = write.value


def remove_computed(adata: Any, removes: list[_ComputedWrite]) -> None:
    """Take the elements a plan removes off the object: each an ``uns``
    record (the only slot a structure that follows its labeling is in), of a
    modality from the modality's."""
    for remove in removes:
        place = _place(adata, remove.slot, remove.key, remove.modality)
        assert isinstance(place, _Place) and place.attribute == "uns"
        del place.holder[remove.key]
