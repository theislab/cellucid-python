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
  ``uns`` record and a layer.
- **Statuses**: ``write`` (the object lacks the key and the file carries the
  values); ``unchanged`` (the object holds these values already:
  ``uns['cellucid']['computed']`` names this result by the same code);
  ``replace`` (an earlier apply wrote the key from another result, or from
  this one by another version of a method, with ``overwrite=True``);
  ``not-applied`` with the reason: a key the object holds that Cellucid did
  not write is never replaced, nor one that differs from it only in letter
  case or Unicode form (a file system takes the two for one folder); an
  element of a modality the object does not have, or of the raw matrix's
  genes on an object without one, has no place; a layer made of a matrix
  the object does not have, or that holds no counts there, says so; a result
  whose values the file does not carry says how to get them; and an element written only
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
  ``varm``, ``obsp``, ``layers``, ``uns``, or the raw matrix's ``raw.var`` and
  ``raw.varm`` (a gene-axis element of a computation that read ``raw.X``).
  A modality's element (``modality``) goes into ``mdata.mod[modality]``:
  its ``obs``, ``obsm``, ``layers`` and ``uns`` as its ``var`` and ``varm``; a value a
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
  ``(table, None)``         a data frame of rows of its own (the    none
                            interactions of cell types), text and
                            numbers, its index counting them
  ``(cell, None)``          one cell as its row among the           none
                            object's cells, from 0 (``int64``,
                            scanpy's ``iroot``)
  ``(cells, None)``         cells as the object's names of them     none
                            (an object array, Palantir's
                            waypoints)
  ``(matrix, None)``        float32 values made of the object's     the cells; one outside
                            counts: without their ambient RNA, in   keeps its counts, or has
                            the layout those have, or normalized    no value (NaN)
                            by dsb, dense
  ========================  ======================================  ===========================
- **Counts without their ambient RNA.** A session holds no value of the
  matrix ``layers['decontXcounts']``: only which matrix it is made from
  (``X`` or a layer) and the elements of its result that say how (each cell's
  share, its cluster, and the ratio of the ambient profile to the cluster's
  own at each gene). It is made from the object's own counts when the plan is
  applied: ``count / (1 + ratio * share / (1 - share))``, in float64 and
  rounded to float32 once, the web app's own arithmetic
  (``numerics/corrected-counts.js``). A cell with no share or no cluster
  keeps its counts. The matrix has to hold counts (whole numbers): one
  normalized since, or absent, leaves the layer out, with why.
- **Proteins normalized by dsb.** ``layers['dsb']`` of the proteins is made
  the same way, of each protein's mean, spread and slope and each cell's
  noise: ``(log(count + 10) - mean) / sd - slope * noise``, in float64 and
  rounded to float32 once (``numerics/dsb-values.js``). A count of 0 has a
  value too, so the layer is dense; a cell with no noise estimated and a
  protein with no background have none (NaN).
- **Cells by original position.** A session names a cell by its original
  position. A cell (``uns['iroot']``) is written as its row on the object,
  and cells (``uns['palantir_waypoints']``) as the object's names of them:
  the row a scanpy reader indexes by and the names Palantir reads. A
  modality's are its own rows and names, through the MuData's ``obsmap``.
- **Follows its labeling.** An element whose structure follows the labeling
  its result read (``follows``: PAGA's ``uns['paga']`` and its
  ``uns['<groups>_sizes']``) holds its entries by that column's categories
  in order, or names them in its text (a table: the sender and the receiver
  of an interaction). It is written only where the grouping column, as this apply
  leaves the object, holds exactly those categories in order (a category the
  apply renames counts as itself); otherwise it is not applied, with why:
  the grouping is a computed column this apply does not write, the object
  has no such column, its categories are others (merged, added, dropped,
  reordered, another column under the key), or its numbered clusters are
  another run's (:class:`ClustersAfter`), which a record that names the column
  and no categories is held to as well. One the object holds already
  is held to the same rule (against the object's own column where the
  grouping is not applied), whether or not the step mounts its result: the
  record keeps each such element's labeling with its result, and the apply
  that changes its column takes it off the object, with the same why. A
  table is written, and one the object holds is kept, with each category
  under the name its column has once the apply is made. A
  modality's own (PAGA by a
  modality's grouping, as ``sc.tl.paga(mdata['rna'], groups='cell_type')``
  writes it into the modality) is by the modality's column. One by a **field of the person's own** (their result notes
  which, ``own``: made from highlight pages, by merging or duplicating, or
  pushed from a notebook) is by the column this apply writes of that field:
  it is written while the field's groups hold the cells they held at the
  run, under the names the field and its categories have now, and is not
  applied where the field is not, or a category was merged or deleted since.
- **On the object's rows.** A result holds one value a cell of its scope
  (the cells it was computed on, by original position); the object's other
  cells hold what the structure's ``outside`` says: no category (a
  categorical's missing value), NaN, a masked value, no edge. An element of
  the genes holds a value for every gene of its axis.
- **The record.** ``uns['cellucid']['computed']`` (JSON text: a list of the
  history model's ``AppliedComputed``, ``{id, code, method, recipe, keys,
  tables, follows}``) names each result the object holds elements of, with
  the code behind their values and the recipe that says how they were made;
  which of the elements are tables (a structure encoded as a data frame),
  whose columns every reader keeps the names of; and the labeling each
  element by a labeling's categories was computed by, with the columns of a
  table that name them (:func:`computed_applied` reads it).

The web app's "Save AnnData with this state…" plans the same rows
(``app/history/exports/anndata-copy.js``) and cellucid-r's
``cellucid_apply_session()`` too; the shared golden history pins them
(``history_golden.expected.json``, ``apply.sequence`` and ``computed``).
"""

from __future__ import annotations

import hashlib
import json
import unicodedata
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from functools import cache, partial
from importlib import resources
from typing import Any

import numpy as np
import pandas as pd

from .. import _history_rules as _rules
from .._anndata_files import is_mudata
from .._plural import plural
from ..data_mapping import own_name, shown_name
from ..session import CarriedElement, CarriedResult
from ._columns import ShownColumns
from ._feature_tables import TableAxis, feature_tables
from ._obsm_fields import parse_obsm_column_key
from ._primitives import RoundTripError
from ._records import applied_records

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
        "(Analysis › Computed › Make); then save the session with its values (Save… › Results: Include), or save the AnnData again."
    ),
    "intermediate": (
        "Only its recipe is here, not its values. Cellucid computes it again when its values are first needed "
        "(Analysis › Computed › Make); then save the session with its values (Save… › Intermediates: Include), or save the AnnData again."
    ),
    "pushed": "Only its record is here, not its values: a notebook pushed it, and nothing computes it. Push it again, then save the session or the AnnData again.",
}
REPLACED_ELEMENT_NOTE = "Written by an earlier apply from another computation; replaced."
#: What a person does once an element by a labeling's groups is no longer by its column's categories (the web app's
#: ``COMPUTE_AGAIN``, ``data/anndata/paga-record.js``).
COMPUTE_AGAIN = "Compute it again on the column as it is now."
#: Values stored by gene on an object whose genes are others, or in another order, than those they were computed for.
OTHER_GENES_NOTE = "Computed for other genes than this object has here, or for them in another order. Compute it again on this object."
#: The name of a data frame's index in a store (anndata's ``_index``): no column of a frame takes it.
FRAME_INDEX = "_index"
#: The largest share below 1 a float32 holds: what a share of 1 is read as, so that no count becomes 0.
LARGEST_SHARE = 1 - 2.0**-24
#: How many entries of a matrix are corrected, or normalized, at once.
CORRECTED_BLOCK = 1 << 22
#: What dsb adds to a count before its logarithm.
DSB_PSEUDOCOUNT = 10


#: The version of ``computed_structures.json`` this package reads: each
#: structure with its own ``form`` (a slot takes several) and ``follows``.
STRUCTURES_SCHEMA = 5


@cache
def computed_structures() -> dict[str, Any]:
    """What each kind of computed element is (``computed_structures.json``,
    the web app's ``STRUCTURES``): for each structure its ``slot``, the
    ``form`` it takes there (a slot takes several: ``obsm`` an ``array`` or
    a ``frame``, ``uns`` a ``value``, a ``table``, a ``cell`` or ``cells``) and the
    ``axis`` of that slot, its ``encoding`` (anndata's own
    ``encoding-type``), what a cell outside the result's scope holds
    (``outside``), what a gene the method did not use holds (``unused``),
    what landing does with it in the viewer (``lands``), the structure it
    is written with (``with``) and what its values are by besides its rows
    (``follows``: ``labeling``, the categories of the grouping its result
    read); and the records that name an ``obs`` column (``groupings``:
    what follows a column an apply renames, ``._groupings``)."""
    text = resources.files("cellucid").joinpath("computed_structures.json").read_text(encoding="utf-8")
    document = json.loads(text)
    if not isinstance(document, dict) or document.get("schema") != STRUCTURES_SCHEMA or not isinstance(document.get("structures"), dict):
        raise RoundTripError(
            "apply-package-table",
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
    ``id`` (the SHA-256 of its recipe), the ``code`` behind its values (each
    method it was computed by, its own and those of the results it read,
    with the fingerprint of the version that ran; empty for an array a
    notebook pushed), the ``method`` that made it, its
    ``recipe`` (everything its values depend on: the method's parameters,
    its inputs, the cells, the seed and the keys) and ``keys``, the elements
    of it the object holds, each as ``slot/key`` (``obs/leiden``,
    ``obsm/X_umap``, ``raw.var/highly_variable``), a modality's as
    ``<modality>:slot/key`` (``rna:obsm/X_pca``); ``tables``: of those, the
    data frames, whose columns' names are kept as they are (``1`` and ``2``
    are two clusters, never the places of two columns); and ``follows``: of
    those, each element by the categories of a labeling (a graph of groups, each
    group's size, a table that names the groups) with that labeling, ``{key,
    groups, categories}`` and the ``columns`` of a table that name them, what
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
    RoundTripError
        ``adata.uns`` or ``adata.uns['cellucid']`` is not a dictionary, or
        the record is not one this version reads (another version wrote it,
        or it was changed): the message says how to delete it.
    """
    return computed_record_of(getattr(adata, "uns", None))


def computed_record_of(uns: Any) -> list[dict[str, Any]]:
    """:func:`computed_applied` of an object's ``uns`` (a file's, read as a mapping)."""
    return applied_records(uns, COMPUTED_KEY, "AppliedComputed")


def page_ref(slot: str, key: str, modality: str | None) -> tuple[str, str, str | None]:
    """What the viewer calls an element (the web app's ``pageRef``), as
    ``(slot, key, modality)``: a modality's ``obs`` or ``obsm`` element is
    the dataset's under ``<modality>:<key>``, the name a MuData presents a
    stored modality column or array by; any other element is itself (a
    gene-axis one of its modality's axis)."""
    if modality is not None and slot in ("obs", "obsm"):
        return slot, shown_name(key, modality), None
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


def is_computed_field(value: Any, key: str) -> bool:
    """Whether a result of a ``computed`` value made the field of the cells
    ``key``, by the name the viewer gives it: an ``obs`` column, or a column
    of an ``obsm`` element (``X_diffmap[1]``)."""
    return key in computed_keys(value, "obs") or parse_obsm_column_key(key, computed_obsm_entries(value)) is not None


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
    ``layers``, ``uns``)."""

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


def base_absent_note(words: str) -> str:
    return f"It is made from {words}, which this object does not have."


def base_not_counts_note(words: str) -> str:
    return f"It is made from the counts in {words}, which holds other values in this object."


def _place(adata: Any, slot: str, key: str, modality: str | None) -> _Place | str:
    """Where an element goes in ``adata``, or why it cannot go there: a
    modality the object does not have (an AnnData has none but its tables), or the raw
    matrix's genes on an object with no raw matrix. Nothing is written."""
    owner = adata
    if modality is not None:
        table = feature_tables(adata).get(modality) if slot in ("var", "varm", "layers") else None
        if table is not None:
            # A value a protein, or a matrix of them, of a table an AnnData keeps beside its genes (`._feature_tables`).
            return _Place(owner=TableAxis(adata, table), attribute=slot, raw=False)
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
            raise RoundTripError("object-column-length", f"This session's {what} holds {size} {plural(size, 'row')} for the {n} the object has.")
        return None
    if size != rows.size:
        raise RoundTripError("object-column-length", f"This session's {what} holds {size} {plural(size, 'row')} for the {rows.size} {plural(rows.size, 'cell')} it was computed on.")
    if rows.size and int(rows.max()) >= n:
        raise RoundTripError("apply-cell-outside", f"This session's {what} was computed on a cell the object does not have.")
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
        raise RoundTripError("apply-computed-partial", f"This session's {what} holds whole numbers on some of the cells; a row outside them has no value to hold.")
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
        raise RoundTripError("apply-computed-graph-shape", f"This session's {what} is not a cells by cells matrix.")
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
        raise RoundTripError("apply-computed-column-count", f"This session's {what} names {held} of its {width} {plural(width, 'column')}.")
    if FRAME_INDEX in columns:
        raise RoundTripError("apply-computed-column-index", f"{label} is named '{FRAME_INDEX}', the name of its index.")
    try:
        for column in columns:
            require_element_key(column, label)
        require_distinct_element_keys(columns, label)
    except (TypeError, ValueError) as error:
        raise RoundTripError("apply-computed-column-name", str(error)) from error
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


def _table(element: CarriedElement, what: str) -> pd.DataFrame:
    """A table of rows of its own, its index counting them from 0: each
    column its numbers, or its text a row (the text its code names: a text
    of the column, or a category of the labeling the table is by, under the
    name the run read it). A file whose codes name no text, or whose
    columns are not of one length, is refused as its defect."""
    literals = element.literals
    given = literals["columns"]
    names = require_frame_columns([column["name"] for column in given], len(given), what)
    categories = (literals.get("labeling") or {}).get("categories", [])
    columns: dict[str, np.ndarray] = {}
    rows = 0
    for index, (name, column) in enumerate(zip(names, given, strict=True)):
        values = element.parts[name]
        if index == 0:
            rows = int(values.size)
        elif values.size != rows:
            raise RoundTripError(
                "apply-computed-table-rows",
                f"This session's {what} holds {values.size} {plural(values.size, 'row')} in its column '{name}' and {rows} in its first."
            )
        if column["kind"] == "numbers":
            columns[name] = np.array(values)
            continue
        texts = np.array([str(text) for text in (categories if column["kind"] == "labels" else column["texts"])], dtype=object)
        if values.size and not 0 <= int(values.min()) <= int(values.max()) < texts.size:
            raise RoundTripError("apply-computed-table-text", f"This session's {what} names a text its column '{name}' does not hold.")
        columns[name] = texts[values.astype(np.int64)]
    return pd.DataFrame(columns, index=pd.RangeIndex(rows), columns=pd.Index(names, dtype=object))


@dataclass(frozen=True)
class TableNames:
    """What of a table an apply names anew: its ``columns`` that name
    categories of an ``obs`` column, and each category's name in them to the
    column's (``names``), every one at once: two may change places."""

    columns: list[str]
    names: dict[str, str]


def _renamed_table(table: pd.DataFrame, change: TableNames) -> pd.DataFrame:
    """``table`` with its columns that name categories naming them anew,
    however each holds its text (one a person made a categorical stays one)."""
    out = table.copy(deep=False)
    for column in change.columns:
        if column in out.columns:
            out[column] = out[column].map(lambda text: change.names.get(text, text), na_action="ignore")
    return out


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
        raise RoundTripError("apply-cell-outside", f"This session's {what} names {outside} {plural(outside, 'cell')} the object does not have.")
    return positions if modality is None else modality_rows(adata, modality, positions, what)


def _cell(element: CarriedElement, adata: Any, modality: str | None, what: str) -> np.int64:
    """One cell as its row among the object's (or its modality's) cells,
    from 0: scanpy's ``iroot``."""
    position = element.literals.get("cell")
    if isinstance(position, bool) or not isinstance(position, int) or position < 0:
        raise RoundTripError("apply-computed-no-cell", f"This session's {what} names no cell.")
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
#: record, a table, a cell, cells. A structure of another pair is one this version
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
    ("table", None): "table",
    ("cell", None): "cell",
    ("cells", None): "cells",
    ("matrix", None): "made",
}


def _entries(matrix: Any) -> np.ndarray:
    """The values a matrix holds: the stored entries of a sparse one, every value of a dense one."""
    from scipy import sparse

    return np.asarray(matrix.data if sparse.issparse(matrix) else matrix)


def _holds_counts(matrix: Any) -> bool:
    """Whether every value of a matrix is a whole number, none below 0."""
    values = _entries(matrix).reshape(-1)
    for start in range(0, values.size, CORRECTED_BLOCK):
        part = values[start : start + CORRECTED_BLOCK]
        if not bool(np.all(part >= 0) and (part.dtype.kind in "iub" or np.all(np.floor(part) == part))):
            return False
    return True


def _counts_of(owner: Any, of: Mapping[str, Any], modality: str | None) -> tuple[Any, str | None]:
    """The matrix of an object a layer is made from (``X``, or the layer
    ``of`` names), in memory, or (None and) why the layer is not made: the
    object has no such matrix, or it holds no counts."""
    from scipy import sparse

    if of["slot"] == "X":
        words = "X" if modality is None else f"the table of {modality}" if isinstance(owner, TableAxis) else f"mod['{modality}'].X"
        matrix = owner.X
    else:
        words = element_words("layers", of["key"], modality)
        matrix = owner.layers.get(of["key"])
    if matrix is None:
        return None, base_absent_note(words)
    # One left in its file (a backed object's) is read whole, as the layer made of it is held.
    if not sparse.issparse(matrix) and not isinstance(matrix, np.ndarray):
        matrix = matrix.to_memory() if hasattr(matrix, "to_memory") else np.asarray(matrix)
    if sparse.issparse(matrix) and matrix.format not in ("csr", "csc"):
        matrix = matrix.tocsr()
    return (matrix, None) if _holds_counts(matrix) else (None, base_not_counts_note(words))


def without_ambient(counts: np.ndarray, ratios: np.ndarray, odds: np.ndarray) -> np.ndarray:
    """Counts without their ambient RNA: ``count / (1 + ratio * odds)``, each
    of a gene's ratio in its cell's cluster and of its cell's odds
    (``share / (1 - share)``). A count of a cell of no odds, or of a gene with
    no ratio (NaN), stays as it is."""
    kept = counts.astype(np.float32, copy=False)
    made = kept.astype(np.float64) / (1.0 + ratios.astype(np.float64) * odds)
    return np.where((odds == 0) | np.isnan(ratios), kept, made.astype(np.float32))


def _corrected(counts: Any, held: CarriedResult, by: Mapping[str, Any], modality: str | None, rows: np.ndarray | None, what: str) -> Any:
    """``counts`` (cells by genes) without their ambient RNA, by the elements
    of the result ``by`` names: a matrix of float32 in the layout of
    ``counts``, corrected a block of entries at a time."""
    from scipy import sparse

    assert held.elements is not None
    n, genes = counts.shape
    share, groups, ratio = (held.elements.get((slot, by[part], modality)) for slot, part in (("obs", "share"), ("obs", "groups"), ("varm", "ratio")))
    if share is None or groups is None or ratio is None:
        raise RoundTripError("apply-computed-values-missing", f"This session carries {what} without what it is made by.")
    shares = share.parts["values"]
    at = _on_rows(rows, n, shares.size, what)
    ratios = ratio.parts["values"].reshape([int(extent) for extent in ratio.literals["shape"]])
    if ratios.shape[0] != genes:
        raise RoundTripError("object-column-length", f"This session's {what} is made by the ratios of {ratios.shape[0]} {plural(ratios.shape[0], 'gene')} for the {genes} the object has.")
    codes = groups.parts["codes"].astype(np.int64)
    below = np.minimum(np.nan_to_num(shares.astype(np.float64), nan=0.0), LARGEST_SHARE)
    odds, columns = np.zeros(n), np.zeros(n, dtype=np.int64)
    here = slice(None) if at is None else at
    odds[here] = np.where((below > 0) & (codes >= 0), below / (1.0 - below), 0.0)
    columns[here] = np.maximum(codes, 0)
    if not sparse.issparse(counts):
        out = np.empty(counts.shape, dtype=np.float32)
        band = max(1, CORRECTED_BLOCK // max(1, genes))
        for start in range(0, n, band):
            block = slice(start, start + band)
            out[block] = without_ambient(np.asarray(counts[block]), ratios[:, columns[block]].T, odds[block, None])
        return out
    data = np.empty(counts.data.size, dtype=np.float32)
    indptr = counts.indptr
    major = 0
    while major < indptr.size - 1:
        # The rows (of a CSC, the genes) that begin within a block's entries, one at least.
        end = max(major + 1, int(np.searchsorted(indptr, int(indptr[major]) + CORRECTED_BLOCK, side="right")) - 1)
        entries = slice(int(indptr[major]), int(indptr[end]))
        lines = np.repeat(np.arange(major, end), np.diff(indptr[major : end + 1]))
        cells, of = (lines, counts.indices[entries]) if counts.format == "csr" else (counts.indices[entries], lines)
        data[entries] = without_ambient(counts.data[entries], ratios[of, columns[cells]], odds[cells])
        major = end
    return type(counts)((data, counts.indices.copy(), indptr.copy()), shape=counts.shape)


def _normalized(counts: Any, held: CarriedResult, by: Mapping[str, Any], modality: str | None, rows: np.ndarray | None, what: str) -> np.ndarray:
    """``counts`` (cells by proteins) normalized by dsb, by the elements of
    the result ``by`` names: a dense matrix of float32, made some cells at a
    time. A cell outside the result's cells has no value (NaN)."""
    from scipy import sparse

    assert held.elements is not None
    n, proteins = counts.shape
    background = [held.elements.get(("var", by[part], modality)) for part in ("mean", "sd", "slope")]
    # A column of the cells of a table an AnnData keeps is the object's own (`._feature_tables`).
    noise = held.elements.get(("obs", by["noise"], modality)) or held.elements.get(("obs", by["noise"], None))
    if noise is None or any(part is None for part in background):
        raise RoundTripError("apply-computed-values-missing", f"This session carries {what} without what it is made by.")
    mean, sd, slope = (part.parts["values"].astype(np.float64) for part in background if part is not None)
    if mean.size != proteins or sd.size != proteins or slope.size != proteins:
        raise RoundTripError("object-column-length", f"This session's {what} is made by the background of {mean.size} proteins for the {proteins} the object has.")
    noises = np.full(n, np.nan)
    at = _on_rows(rows, n, noise.parts["values"].size, what)
    noises[slice(None) if at is None else at] = noise.parts["values"]
    out = np.empty(counts.shape, dtype=np.float32)
    held_by_row = counts.tocsr() if sparse.issparse(counts) else counts
    band = max(1, CORRECTED_BLOCK // max(1, proteins))
    for start in range(0, n, band):
        cells = slice(start, start + band)
        part = held_by_row[cells].toarray() if sparse.issparse(held_by_row) else np.asarray(held_by_row[cells])
        with np.errstate(divide="ignore", invalid="ignore"):
            out[cells] = (np.log(part.astype(np.float64) + DSB_PSEUDOCOUNT) - mean) / sd - slope * noises[cells, None]
    return out


def _made(counts: Any, held: CarriedResult, by: Mapping[str, Any], modality: str | None, rows: np.ndarray | None, what: str) -> Any:
    """The matrix a session says how to make of ``counts``: normalized by dsb
    where it names a noise, else without the ambient RNA."""
    return (_normalized if "noise" in by else _corrected)(counts, held, by, modality, rows, what)


def _structure(structure: str) -> dict[str, Any]:
    structures = computed_structures()["structures"]
    if structure not in structures:
        raise RoundTripError(
            "apply-structure-unknown",
            f"This session holds a computed element of the structure {structure!r}, which this version of Cellucid "
            "does not know; update the package."
        )
    entry: dict[str, Any] = structures[structure]
    return entry


def _writer_of(structure: str) -> str:
    entry = _structure(structure)
    writer = _WRITERS.get((entry["form"], entry["axis"]))
    if writer is None:
        raise RoundTripError(
            "apply-structure-unwritten",
            f"This version of Cellucid does not write the structure {structure!r} ({entry['form']} on {entry['axis']}); update the package."
        )
    return writer


# ---------------------------------------------------------------------------
# The plan


@dataclass(frozen=True)
class _ComputedWrite:
    """One computed element to write: where, and its values on the object's
    rows, or (a matrix, as large as the object's own) what makes them when
    they are written."""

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
    #: The labeling the object's record says the element follows, where it is not as its result records it (``about``):
    #: a field of the person's own, by the names its categories have now.
    labeling: Mapping[str, Any] | None = None
    #: The key the object holds it under from this result already, where what names it is called otherwise there.
    held_key: str | None = None


@dataclass(frozen=True)
class OwnField:
    """A field of the person's own as an apply leaves it: the column it is in
    (``key``), what the apply does with it (``status``, its row's), and what it
    says of the object's cells (``values``, a categorical column; None where
    the session applies none, or for a field of numbers)."""

    key: str
    status: str
    values: pd.Series | None


@dataclass(frozen=True)
class DecidedResult:
    """One result a step mounts, the ``code`` behind the values an apply writes of it, and its elements as
    :func:`decide_computed` decides them; or, ``result`` and ``code`` None, the elements of no result of the step that
    the ``follows`` rule takes off the object (:func:`follow_labelings`)."""

    result: Mapping[str, Any] | None
    code: str | None
    entries: list[_Decided]


#: What names the values of a computed result: its id, and the code behind them. A mend of a method changes the values
#: and not the id, so an object, a file and a step mean the same values where both are the same.
ValuesName = tuple[str, str]


def carried_of(result: Mapping[str, Any], carried: Mapping[ValuesName, CarriedResult]) -> CarriedResult | None:
    """What the session file carries of a result a step mounts: the values the
    step names, else those of the result the browser that saved it held (by
    another version of a method: the step's were not kept)."""
    exact = carried.get((result["id"], result["code"]))
    return exact if exact is not None else next((one for one in carried.values() if one.id == result["id"]), None)


def _decide(
    element: Mapping[str, Any], result: Mapping[str, Any], adata: Any, *, owner: Mapping[str, ValuesName], values: ValuesName,
    carried: CarriedResult | None, genes_of: Callable[[_Place], str], overwrite: bool, earlier: Sequence[tuple[str, str]], own: Mapping[str, str],
) -> _Decided:
    """An element's status on its own: why it is not applied (no place for
    it, a key held in another letter case or held of the object's own, an
    earlier apply's without ``overwrite``, its values not in the file, values
    a gene of other genes than the object's there, ``genes_of``), or
    written, replaced, already there (the object's record names ``values``,
    the ones this apply would write). One named by a column an earlier apply
    renamed (``earlier``: each earlier name of a column with the one it has
    now, as the viewer shows them), or by a field of the person's own renamed since the run (``own``) --
    the column itself, or a record scanpy keys by it,
    :func:`._groupings.moved_grouping_key` --, which the object holds under its
    new name from that result, is there already (``held_key``: where),
    whatever has the old name now."""
    from ._groupings import moved_grouping_key

    slot, key, modality = element["slot"], element["key"], element.get("modality")
    place = _place(adata, slot, key, modality)
    if isinstance(place, str):
        return _Decided(element, None, "not-applied", place)
    held = place.held_key(key)
    by = owner.get(element_name(slot, key, modality))
    if not (held == key and by == values) and slot in ("obs", "uns"):
        renames = [*earlier, *(own.items() if slot == "uns" and modality is None else [])]
        for shown_was, shown_to in renames:
            was, to = own_name(shown_was, modality), own_name(shown_to, modality)
            if was is None or to is None:
                continue
            now = (to if was == key else None) if slot == "obs" else moved_grouping_key(key, {was: to})
            if now is not None and owner.get(element_name(slot, now, modality)) == values and place.held_key(now) == now:
                return _Decided(element, place, "unchanged", None, held_key=now)
    if held is not None and held != key:
        return _Decided(element, place, "not-applied", folded_element_note(slot, key, modality, held))
    if held is None and modality is not None and slot in ("obs", "obsm"):
        # A modality's per-cell element is presented as the dataset's `<modality>:<key>`: a global one of that name is another.
        presented = page_ref(slot, key, modality)[1]
        shown = _Place(owner=adata, attribute=slot, raw=False).held_key(presented)
        if shown is not None:
            return _Decided(element, place, "not-applied", taken_element_note(slot, shown, None))
    if held is not None and by == values:
        return _Decided(element, place, "unchanged", None)
    if held is not None and by is None:
        return _Decided(element, place, "not-applied", taken_element_note(slot, key, modality))
    if carried is None or carried.elements is None:
        why = "pushed" if result.get("method") == PUSHED_METHOD else "intermediate" if element.get("role") == "intermediate" else "final"
        return _Decided(element, place, "not-applied", RECIPE_ONLY_NOTES[why])
    kept = carried.elements.get((slot, key, modality))
    if kept is not None and kept.genes is not None and kept.genes != genes_of(place):
        return _Decided(element, place, "not-applied", OTHER_GENES_NOTE)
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
    as its row and cells as their names; of a matrix made of another, what
    makes it when it is written, or why it is not made (text)."""
    from ._mudata import modality_rows

    slot, key, modality = element["slot"], element["key"], element.get("modality")
    assert held_result.elements is not None
    values = held_result.elements.get((slot, key, modality))
    what = element_words(slot, key, modality)
    if values is None:
        raise RoundTripError("apply-computed-values-missing", f"This session carries the computed result {result_id[:12]}… without its {what}.")
    writer = _writer_of(element["structure"])
    if writer == "record":
        return _record(values.literals["value"], values.parts)
    if writer == "table":
        return _table(values, what)
    if writer == "cell":
        return _cell(values, adata, modality, what)
    if writer == "cells":
        return _cells(values, place.owner, adata, modality, what)
    if writer == "graph":
        return _graph(values, held_result.cells, int(adata.n_obs), what)
    on_cells = _structure(element["structure"])["axis"] == "cells"
    rows: np.ndarray | None = None
    if on_cells or writer == "made":
        # A modality's rows are its own: each scope cell's row through the MuData's obsmap. A table's are the object's.
        rows = held_result.cells if modality is None or isinstance(place.owner, TableAxis) else modality_rows(adata, modality, held_result.cells, what)
    if writer == "made":
        by = values.literals["matrix"]
        counts, unmade = _counts_of(place.owner, by["of"], modality)
        return unmade if unmade is not None else partial(_made, counts, held_result, by, modality, rows, what)
    if writer == "column":
        return _column(values, rows, place.holder.index, what)
    if writer == "frame":
        return _frame(values, rows, place.owner.obs_names if on_cells else place.owner.var_names, what)
    return _rows(values, rows, int(place.owner.n_obs if on_cells else place.owner.n_vars), what)


def decide_computed(
    value: Any,
    adata: Any,
    carried: Mapping[ValuesName, CarriedResult],
    *,
    overwrite: bool,
    earlier: Sequence[tuple[str, str]],
    field_keys: Mapping[str, str],
) -> list[DecidedResult]:
    """Each element of every computed result a step mounts, in the value's
    order, with its status and note decided on its own, then by the ``with``
    rule over its result's, and the value it is written as when it is
    written or replaced (made once; a session's defect is refused here,
    before anything is written). ``earlier``: each earlier name of an obs
    column with the one it has now (:func:`._names.earlier_names`);
    ``field_keys``: each field of the person's own by its id, to its name at
    the step. The ``follows`` rule needs the labels
    plan, and is decided after it (:func:`follow_labelings`), the rows last
    (:func:`computed_rows`)."""
    results = value.get("results", []) if isinstance(value, Mapping) else []
    from ._apply import gene_order_digest

    owner = {name: (entry["id"], entry["code"]) for entry in computed_applied(adata) for name in entry["keys"]}
    digests: dict[int, str] = {}

    def genes_of(place: _Place) -> str:
        """The digest of the genes of the object (or its raw matrix) an element goes into, made once an object."""
        if id(place.owner) not in digests:
            digests[id(place.owner)] = gene_order_digest(place.owner.var_names)
        return digests[id(place.owner)]

    out: list[DecidedResult] = []
    for result in results:
        held_result = carried_of(result, carried)
        values = (result["id"], result["code"] if held_result is None else held_result.code)
        own = {_input_key(result, role): field_keys.get(note["field"]) for role, note in (result.get("own") or {}).items()}
        moved = {was: now for was, now in own.items() if now is not None and now != was}
        decided = [
            _decide(element, result, adata, owner=owner, values=values, carried=held_result, genes_of=genes_of, overwrite=overwrite, earlier=earlier, own=moved)
            for element in result["elements"]
        ]
        _apply_with_rule(decided)
        for entry in decided:
            if entry.status in ("write", "replace"):
                assert entry.place is not None and held_result is not None
                entry.value = _values_of(entry.element, entry.place, adata, held_result, result["id"])
                if _writer_of(entry.element["structure"]) == "made" and isinstance(entry.value, str):
                    entry.status, entry.note, entry.value = "not-applied", entry.value, None
        out.append(DecidedResult(result=result, code=values[1], entries=decided))
    return out


def computed_obs_columns(decided: list[DecidedResult]) -> dict[tuple[str | None, str], pd.Series]:
    """The ``obs`` columns a decided plan writes, by where they go (their
    modality, or None, and their key there): what the labels, fields and
    colors of the step are planned against (:class:`._columns.ShownColumns`)."""
    return {
        (entry.element.get("modality"), entry.element["key"]): entry.value
        for each in decided for entry in each.entries
        if entry.status in ("write", "replace") and entry.element["slot"] == "obs"
    }


def grouping_not_applied_note(column: str) -> str:
    return f"Computed by the groups of {column}, which is not applied."


def grouping_absent_note(column: str) -> str:
    return f"Computed by the groups of {column}, which this object does not have."


def grouping_changed_note(column: str) -> str:
    return f"Computed by the groups of {column}, which are of other cells now. {COMPUTE_AGAIN}"


def grouping_name_note(column: str, was: str) -> str:
    return f'Computed by the groups of {column}, then called "{was}", a name another field has had since. {COMPUTE_AGAIN}'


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


def _own_codes_digest(values: pd.Series, cells: np.ndarray | None) -> str:
    """The digest a result notes of the groups of a field of the person's own
    (``own``'s ``values``): of the code of each cell it was computed on, −1 for
    none, as 32-bit integers (the web app's ``own-fields.js`` ``readOwn``)."""
    codes = values.cat.codes.to_numpy()
    return hashlib.sha256((codes if cells is None else codes[cells]).astype("<i4").tobytes()).hexdigest()


def _input_key(result: Mapping[str, Any], role: str) -> str:
    """The key a result's recipe gives the input it reads as ``role``."""
    return str(next(one["key"] for one in result["recipe"]["inputs"] if one["role"] == role))


def _own_role(result: Mapping[str, Any], groups: str) -> str | None:
    """The input of a result that is a field of the person's own whose categories it calls ``groups``; None where they are a column's."""
    return next((role for role in result.get("own") or {} if _input_key(result, role) == groups), None)


def own_categories_now(
    result: Mapping[str, Any], role: str, fields: Mapping[str, OwnField], carried: Mapping[ValuesName, CarriedResult],
) -> list[str] | None:
    """What the categories of the field of the person's own a result read as
    ``role`` are called at the step, by the codes the run read; None where the
    apply has no values of the field, or it says something else of the run's
    cells."""
    from ._labels import label_text

    note = result["own"][role]
    now = fields.get(note["field"])
    if now is None or now.values is None:
        return None
    held_result = carried_of(result, carried)
    assert held_result is not None
    if _own_codes_digest(now.values, held_result.cells) != note["values"]:
        return None
    return [label_text(category) for category in now.values.cat.categories]


def own_names_after(
    decided: list[DecidedResult], fields: Mapping[str, OwnField], *, names: Mapping[str, str], held: set[str],
) -> dict[str, str]:
    """The name each field of the person's own that a written element calls by
    the name it had at the run has now, as :func:`._groupings.column_names_after`
    says a renamed column's: what the elements computed by it are held to. None
    where another column has the old name (``held``: the ``obs`` columns the
    object holds once the apply is made), or another of the names is by it
    already (``names``): then nothing says which of the two a record means."""
    own: dict[str, str] = {}
    for each in decided:
        if each.result is None or not any(entry.status in ("write", "replace") for entry in each.entries):
            continue
        for role, note in (each.result.get("own") or {}).items():
            was = _input_key(each.result, role)
            now = fields.get(note["field"])
            if now is None or now.status == "not-applied" or now.key == was:
                continue
            if was not in held and was not in names and was not in own:
                own[was] = now.key
    return own


def _clusters_of(result: Mapping[str, Any], groups: str) -> str | None:
    """The digest of the numbered clusters a result read of the column its recipe names ``groups`` (``clusters``, by the
    input's role); None where it read categories with names of their own, or where which clusters is known nowhere."""
    return next((note["of"] for role, note in (result.get("clusters") or {}).items() if _input_key(result, role) == groups), None)


class ClustersAfter:
    """Whether a column of numbered clusters is, once the apply is made, of
    the clusters a result read (``of``: the digest of their values, which the
    session notes; None for a column of names, and where it was known nowhere;
    the web app's ``clustersAfter``). Another run gives its clusters the same
    numbers, so the names never say it. Each method gives why it is of
    others, or None.

    ``obs``: the object's columns with the computed ones of the plan written;
    ``rename``: the columns the apply renames; ``names``: the names the
    object's records are held to; ``column_of``: the column the object holds
    that the session calls so."""

    def __init__(
        self, decided: list[DecidedResult], obs: ShownColumns, *, rename: Mapping[str, str], names: Mapping[str, str],
        column_of: Callable[[str], str | None],
    ) -> None:
        self._obs = obs
        self._names = names
        self._column_of = column_of
        #: The step's computed columns, by the name the session has for each, and by the one the object has once the apply is made.
        self._called: dict[str, _Decided] = {}
        self._after: dict[str, _Decided] = {}
        for entry in (entry for each in decided for entry in each.entries):
            element = entry.element
            if element["slot"] != "obs":
                continue
            modality = element.get("modality")
            called = shown_name(element["key"], modality)
            after = rename.get(called, called) if entry.held_key is None else shown_name(entry.held_key, modality)
            self._called.setdefault(called, entry)
            self._after.setdefault(after, entry)

    def _words(self, column: str) -> str:
        """A column as the object names it, from the name the viewer shows it by."""
        entry = self._called.get(column)
        modality = self._obs.modality_of(column) if entry is None else entry.element.get("modality")
        return element_words("obs", own_name(column, modality) or column, modality)

    def _others(self, entry: _Decided, column: str, of: str) -> str | None:
        return None if entry.element["digest"] in ("", of) else grouping_changed_note(self._words(column))

    def read(self, column: str, of: str | None) -> str | None:
        """Of what the apply would write, by the column the session calls so.
        The clusters the apply does not write are none the object holds: a
        column of that name there is its own."""
        if of is None:
            return None
        entry = self._called.get(column)
        if entry is not None and entry.status != "not-applied":
            return self._others(entry, column, of)
        return None if self._column_of(column) is None else grouping_not_applied_note(self._words(column))

    def held(self, column: str, of: str | None) -> str | None:
        """Of what the object holds, by the column its record calls so: that
        one was of these clusters, and shows others only where this apply
        writes them."""
        if of is None:
            return None
        now = self._names.get(column, column)
        entry = self._after.get(now)
        return None if entry is None or entry.status == "not-applied" else self._others(entry, now, of)


@dataclass(frozen=True)
class Followed:
    """What the ``follows`` rule decides of the elements the object holds
    (:func:`follow_labelings`): ``removed``, the ones its record lists that no
    result of the step decides and that no longer follow their grouping, each to
    ``remove`` (None: none); ``relabeled``, by element, the categories the
    column of one that stays has from now on; ``tables``, by element too, each
    table that stays whose text calls a category otherwise than its column
    will."""

    removed: DecidedResult | None
    relabeled: dict[str, list[str]]
    tables: dict[str, TableNames]


def follow_labelings(
    decided: list[DecidedResult], adata: Any, obs: ShownColumns, labels: Any, applied: list[dict[str, Any]],
    *, carried: Mapping[ValuesName, CarriedResult], fields: Mapping[str, OwnField], replaced: Mapping[str, pd.Series], names: Mapping[str, str],
    column_of: Callable[[str], str | None], clusters: ClustersAfter,
) -> Followed:
    """The ``follows`` rule: an element by the categories of the labeling
    its result read (a structure whose ``follows`` is ``labeling``: a graph
    of groups, each group's size) is written only where that column, as
    this apply leaves the object, holds exactly the categories the element
    records (its ``about``'s ``groups`` and ``categories``), in order, a
    category the session renames counting as itself: in this apply, or in an
    earlier one, whose label the column holds now. The column is the one the
    session calls so (``column_of``, :func:`._names.session_column_of`), and
    for an element the object holds the one its record calls so
    (:func:`._names.record_column_of`); a rename the
    apply makes takes the element along, and it names the column by its new
    name (``._groupings``; ``groups`` in the record of computed results,
    :func:`computed_rows`). Otherwise it is not applied, with why: the
    grouping is a computed column this apply does not write, the object has
    no such column, its categories are others (merged, added, dropped,
    reordered), or its numbered clusters are another run's (``clusters``),
    which a record that names the column and no categories is held to as
    well. One
    the object holds already is held to the same rule against the column as
    the apply leaves it (the object's own, where the grouping is not
    applied), whether or not the step mounts its result: one of a result the
    step mounts (``unchanged``) by the labeling the result records, and every
    other the object's record lists (``uns['cellucid']['computed']``, each
    entry's ``follows``: a result the step no longer mounts, or one held
    under a key another result of the step is not applied to) by the
    labeling the record keeps. The apply that replaces or relabels that
    column takes it off the object (``remove``), with the same why. A table
    names its categories in its text: one written has the names its column has
    once the apply is made (its value here), and one that stays is given them
    (``tables``). A modality's own element is by its modality's column.

    An element by a field of the person's own (``own``, by the input's role in
    its result) that this apply writes is by that field's column as the apply
    leaves it: written where the apply writes or holds the field, while its
    codes on the run's cells are those the run read, since a field's categories
    say what they are called now and not what they were. It then names the
    column and its categories as the field does (``names``). One the object
    holds already is by the column the object's record says, which this apply
    may write over from the field: it stays while each cell keeps its group.

    ``obs``: the object's ``obs`` columns with the computed ones of the plan
    written; ``labels``: the labels plan over it (``._labels._plan_labels``);
    ``applied``: the earlier applies, oldest first;
    ``carried``: the session's results (the cells each was computed
    on); ``fields``: each field of the person's own, by its id; ``replaced``:
    the columns this apply writes over ones the object holds, by name;
    ``names``: the names the object's records are held to
    (:func:`computed_rows`).
    """
    from ._groupings import NAMING_STRUCTURES, category_lists
    from ._labels import _labels_of, label_text
    from ._names import record_column_of

    entries = [entry for each in decided for entry in each.entries]
    recorded_of = record_column_of(obs.names, applied)
    changed_labels = {plan.name: plan.values for plan in labels.replaced}
    relabeled: dict[str, list[str]] = {}
    tables: dict[str, TableNames] = {}
    # By element that follows a column the apply may relabel: its categories' names in the object now, and once the
    # apply is made, each in order.
    named: dict[str, tuple[list[str], list[str]]] = {}

    def table_names(name: str, columns: list[str] | None, held_names: list[str] | None) -> TableNames | None:
        """What to name anew in the text of a table that follows its column, whose ``columns`` name categories as
        ``held_names`` does (None: as the object's column does now); None where nothing is."""
        if not columns or name not in named:
            return None
        before, after = named[name]
        changed = {was: now for was, now in zip(before if held_names is None else held_names, after, strict=True) if was != now}
        return TableNames(list(columns), changed) if changed else None

    def texts(column: pd.Series) -> list[str] | None:
        held = _labels_of(column)
        return None if held is None else [label_text(category) for category in held]

    def unfollowed_note(
        key: str, groups: str, categories: list[Any], of: str | None, modality: str | None, held_already: bool,
        source_of: Callable[[str], str | None],
    ) -> str | None:
        """Why an element by ``groups``' ``categories`` does not follow the column as this apply leaves it, or None.
        ``of``: which clusters they are, of numbered ones.
        ``source_of``: the column the object holds that ``groups`` is, by the names the viewer shows."""
        column, name = element_words("obs", groups, modality), element_name("uns", key, modality)
        grouping = next(
            (other for other in entries
             if other.element["slot"] == "obs" and other.element["key"] == groups and other.element.get("modality") == modality),
            None,
        )
        if not held_already and grouping is not None and grouping.status == "not-applied":
            return grouping_not_applied_note(column)
        others = (clusters.held if held_already else clusters.read)(shown_name(groups, modality), of)
        if others is not None:
            return others
        recorded = [str(category) for category in categories]
        source = source_of(shown_name(groups, modality))
        if source is None:
            return grouping_absent_note(column)
        held = texts(obs[source])
        if held is None:
            return unaligned_note(key, groups, recorded, None)
        # A category renamed counts as itself: the ones recorded are what the column's were called now or before an
        # earlier apply.
        lists = category_lists(source, held, applied)
        shown = next((listed for listed in lists if listed == recorded), lists[-1])
        over = replaced.get(source) if source not in labels.rename else None
        if over is not None:
            # A field of the person's own, written over what an earlier apply wrote of it.
            stored = obs[source]
            written = texts(over)
            if (
                written is not None and len(written) == len(shown) and unaligned_note(key, groups, recorded, shown) is None
                and isinstance(stored.dtype, pd.CategoricalDtype) and np.array_equal(stored.cat.codes, over.cat.codes)
            ):
                relabeled[name] = written
                named[name] = (held, written)
                return None
            return unaligned_note(key, groups, recorded, written) or grouping_changed_note(column)
        # A category renamed counts as itself; categories merged by the apply are fewer, and say so.
        after = texts(changed_labels[source]) if source in changed_labels else None
        if after is not None and len(after) != len(shown):
            shown = after
        else:
            named[name] = (held, held if after is None else after)
        return unaligned_note(key, groups, recorded, shown)

    def own_unfollowed_note(entry: _Decided, result: Mapping[str, Any], groups: str, categories: list[Any], role: str) -> str | None:
        """Why an element this apply writes does not follow the field of the person's own it is by; or None, and then by which categories it is."""
        now = fields.get(result["own"][role]["field"])
        name = groups if now is None else now.key
        column = element_words("obs", name, None)
        if now is None or now.status == "not-applied" or now.values is None:
            return grouping_not_applied_note(column)
        shown = own_categories_now(result, role, fields, carried)
        if shown is None:
            others = [label_text(category) for category in now.values.cat.categories]
            return unaligned_note(entry.element["key"], name, [str(category) for category in categories], others) or grouping_changed_note(column)
        if name != groups and names.get(groups) != name:
            return grouping_name_note(column, groups)
        entry.labeling = {"groups": groups, "categories": shown}
        named[element_name("uns", entry.element["key"], None)] = (shown, shown)
        return None

    # A record that names a column by the session's name for it, which another column of the object has from now on,
    # would be read as computed by that one.
    for each in decided:
        result = each.result
        if result is None:
            continue
        for read in result["recipe"]["inputs"]:
            if read["slot"] != "obs" or read["role"] in (result.get("own") or {}):
                continue
            called = shown_name(read["key"], read.get("modality"))
            source = column_of(called)
            after = None if source is None else labels.rename.get(source, source)
            if after is None or names.get(called, called) == after:
                continue
            for entry in each.entries:
                element = entry.element
                if entry.status not in ("write", "replace") or element["slot"] != "uns":
                    continue
                if _structure(element["structure"])["follows"] == "labeling" or element["structure"] in NAMING_STRUCTURES:
                    entry.status, entry.note = "not-applied", grouping_name_note(element_words("obs", after, None), called)
            break
    # A record that names a column of numbered clusters, and not their categories, is held to the clusters alone. One of
    # the clusters its own result made is by those it wrote.
    for each in decided:
        result = each.result
        if result is None:
            continue
        made = {shown_name(entry.element["key"], entry.element.get("modality")) for entry in each.entries if entry.element["slot"] == "obs"}
        numbered = [
            (shown_name(read["key"], read.get("modality")), result["clusters"][read["role"]]["of"]) for read in result["recipe"]["inputs"]
            if read["slot"] == "obs" and read["role"] in (result.get("clusters") or {})
        ]
        for entry in each.entries:
            structure = entry.element["structure"]
            if entry.status not in _FOLLOWED_STATUSES or structure not in NAMING_STRUCTURES or _structure(structure)["follows"] == "labeling":
                continue
            held_already = entry.status == "unchanged"
            told = clusters.held if held_already else clusters.read
            note = next(filter(None, (told(column, of) for column, of in numbered if column not in made)), None)
            if note is None:
                continue
            entry.status, entry.note = "remove" if held_already else "not-applied", note
            if entry.held_key is not None:
                # Taken off from where it is held.
                entry.element = {**entry.element, "key": entry.held_key}

    # The elements a result of the step holds to its labeling here: the record's labeling of them is not asked.
    examined: set[str] = set()
    for result, entry in ((each.result, entry) for each in decided for entry in each.entries):
        element = entry.element
        if _structure(element["structure"])["follows"] != "labeling" or entry.status not in _FOLLOWED_STATUSES:
            continue
        modality = element.get("modality")
        said = element.get("about")
        about: Mapping[str, Any] = said if isinstance(said, Mapping) else {}
        groups, categories = about.get("groups"), about.get("categories")
        if not isinstance(groups, str) or not isinstance(categories, list):
            raise RoundTripError(
                "copy-labeling-unnamed",
                f"This session's {element_words(element['slot'], element['key'], modality)} is by the categories of a labeling, "
                "and does not say which (its about's groups and categories)."
            )
        held_already = entry.status == "unchanged"
        own = None if modality is not None or result is None else _own_role(result, groups)
        # By a field of the person's own, or by a column renamed since, and in the object already: held to what the
        # object's record says of it, below.
        if held_already and (own is not None or entry.held_key is not None):
            continue
        examined.add(element_name(element["slot"], element["key"], modality))
        if own is not None and result is not None:
            note = own_unfollowed_note(entry, result, groups, categories, own)
        else:
            of = None if result is None else _clusters_of(result, groups)
            note = unfollowed_note(element["key"], groups, categories, of, modality, held_already, column_of)
        if note is not None:
            entry.status = "remove" if held_already else "not-applied"
            entry.note = note
        else:
            # A table written has the names its result recorded, one the object holds those its column has there.
            recorded = None if held_already else [str(category) for category in categories]
            name = element_name("uns", element["key"], modality)
            change = table_names(name, about.get("labels"), recorded)
            if change is not None and held_already:
                tables[name] = change
            elif change is not None:
                entry.value = _renamed_table(entry.value, change)
    # Every other element the object's record lists by a labeling, by the labeling the record keeps with it.
    by_name = {
        element_name(entry.element["slot"], entry.held_key or entry.element["key"], entry.element.get("modality")): entry for entry in entries
    }
    held_followers: list[_Decided] = []
    for listed in computed_applied(adata):
        for follower in listed["follows"]:
            other = by_name.get(follower["key"])
            if follower["key"] in examined or (other is not None and other.status not in ("not-applied", "unchanged")):
                continue
            ref = element_of_name(follower["key"])
            if ref is None:
                continue
            slot, key, modality = ref
            place = _place(adata, slot, key, modality)
            if isinstance(place, str) or place.held_key(key) != key:
                continue
            note = unfollowed_note(key, follower["groups"], follower["categories"], follower.get("of"), modality, True, recorded_of)
            if note is None:
                change = table_names(follower["key"], follower.get("columns"), None)
                if change is not None:
                    tables[follower["key"]] = change
                continue
            if other is not None and other.status == "unchanged":
                other.status, other.note = "remove", note
                # Taken off from where it is held.
                other.element = {**other.element, "key": key}
            else:
                held_followers.append(_Decided({"slot": slot, "key": key, "modality": modality}, place, "remove", note))
    return Followed(removed=DecidedResult(result=None, code=None, entries=held_followers) if held_followers else None, relabeled=relabeled, tables=tables)


def computed_rows(
    decided: list[DecidedResult], adata: Any, names: Mapping[str, str], relabeled: Mapping[str, list[str]],
) -> _ComputedPlan:
    """The rows of a decided plan, the elements it writes and takes off the
    object, and what the object's record of computed results becomes: each
    earlier entry with the keys it still holds, then what this apply wrote.
    Each entry's ``follows`` keeps the labeling of every element of it the
    object holds by one (a structure whose ``follows`` is ``labeling``), as
    the element's result records it: what a later apply holds the element
    to, whether or not its step mounts the result (:func:`follow_labelings`).
    One the object keeps whose column's categories are called otherwise from
    now on is by those (``relabeled``, by element: :class:`Followed`). A
    column renamed is named by its name in the object once the apply is made
    (``names``: :func:`._groupings.column_names_after`,
    :func:`own_names_after`), as the object holds it: an ``obs`` column's key, the labeling an element follows
    (``groups``), and the key scanpy names a record by its column
    (``dendrogram_<column>``, ``<column>_sizes``), which the apply moves
    (one moved onto a key another entry lists takes that key off it)."""
    earlier = computed_applied(adata)
    rows: list[dict[str, Any]] = []
    writes: list[_ComputedWrite] = []
    removes: list[_ComputedWrite] = []
    wrote: dict[ValuesName, dict[str, Any]] = {}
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
            assert result is not None and each.code is not None
            writes.append(_ComputedWrite(slot=slot, key=key, modality=modality, value=entry.value))
            applied = wrote.setdefault((result["id"], each.code), {"method": result["method"], "recipe": result["recipe"], "keys": [], "tables": [], "follows": []})
            applied["keys"].append(name)
            if _structure(element["structure"])["encoding"] == "dataframe":
                applied["tables"].append(name)
            if _structure(element["structure"])["follows"] == "labeling":
                about = entry.labeling or element["about"]
                # A table names its categories in columns of its own, which its result says (`labels`).
                labels = element["about"].get("labels")
                of = _clusters_of(result, about["groups"])
                applied["follows"].append({
                    "key": name, "groups": about["groups"], "categories": [str(category) for category in about["categories"]],
                    **({} if labels is None else {"columns": [str(column) for column in labels]}),
                    **({} if of is None else {"of": of}),
                })

    from ._groupings import GroupingNames, moved_grouping_key

    @cache
    def names_in(modality: str | None) -> Mapping[str, str]:
        """The new names of columns, as the records of the object's own ``uns``, or of a modality's, name them."""
        return GroupingNames(columns=names).within(modality).columns

    def renamed_key(name: str) -> str:
        """A key as the object holds it once the apply's renames are made."""
        ref = element_of_name(name)
        if ref is None:
            return name
        slot, key, modality = ref
        columns = names_in(modality)
        to = columns.get(key) if slot == "obs" else moved_grouping_key(key, columns) if slot == "uns" else None
        return name if to is None else element_name(slot, to, modality)

    def renamed_follower(follower: dict[str, Any]) -> dict[str, Any]:
        """A labeling an element follows, as the object names it once the apply is made."""
        ref = element_of_name(follower["key"])
        to = None if ref is None else names_in(ref[2]).get(follower["groups"])
        return follower if to is None else {**follower, "groups": to}

    renames = any(
        any(renamed_key(name) != name for name in applied["keys"])
        or any(renamed_follower(follower) is not follower for follower in applied["follows"])
        for applied in earlier
    )
    if not wrote and not removes and not relabeled and not renames:
        return _ComputedPlan(rows=rows, writes=writes, removes=removes, record=None)
    # The record: each earlier result with the keys it still holds, then what this apply wrote.
    taken = {name for applied in wrote.values() for name in applied["keys"]}
    taken |= {element_name(remove.slot, remove.key, remove.modality) for remove in removes}
    entries: list[dict[str, Any]] = []
    for applied in earlier:
        kept = [name for name in applied["keys"] if name not in taken]
        tables = [name for name in applied["tables"] if name not in taken]
        follows = [
            {**follower, "categories": relabeled.get(follower["key"], follower["categories"])}
            for follower in applied["follows"] if follower["key"] not in taken
        ]
        again = wrote.pop((applied["id"], applied["code"]), None)
        if again is not None:
            entries.append({"id": applied["id"], "code": applied["code"], "method": again["method"], "recipe": again["recipe"],
                            "keys": [*kept, *again["keys"]], "tables": [*tables, *again["tables"]], "follows": [*follows, *again["follows"]]})
        elif kept:
            entries.append({**applied, "keys": kept, "tables": tables, "follows": follows})
    entries.extend({"id": result_id, "code": code, **applied} for (result_id, code), applied in wrote.items())
    # A key moved onto another the record lists replaces it there, as the apply writes it.
    moved_onto = {renamed_key(name) for applied in entries for name in applied["keys"] if renamed_key(name) != name}
    renamed_entries = []
    for applied in entries:
        kept = [name for name in applied["keys"] if renamed_key(name) != name or name not in moved_onto]
        if not kept:
            continue
        renamed_entries.append({
            **applied, "keys": [renamed_key(name) for name in kept],
            "tables": [renamed_key(name) for name in applied["tables"] if name in kept],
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
    ``varm``), a matrix (``layers``), made here, and an ``uns`` value (a record, a cell's row, cells' names)
    under its key; a modality's into the modality."""
    for write in writes:
        place = _place(adata, write.slot, write.key, write.modality)
        assert isinstance(place, _Place)
        if place.attribute in ("obs", "var"):
            write_column(place, write.key, write.value)
        else:
            place.holder[write.key] = write.value() if callable(write.value) else write.value


def rename_tables(adata: Any, tables: Mapping[str, TableNames]) -> None:
    """Name the categories of each table of ``tables`` (by its element's
    name) as its column does now (a value under the key that is no data
    frame, as a person may have made of one, is theirs)."""
    for name, change in tables.items():
        ref = element_of_name(name)
        assert ref is not None
        place = _place(adata, *ref)
        assert isinstance(place, _Place)
        if isinstance(place.holder[ref[1]], pd.DataFrame):
            place.holder[ref[1]] = _renamed_table(place.holder[ref[1]], change)


def remove_computed(adata: Any, removes: list[_ComputedWrite]) -> None:
    """Take the elements a plan removes off the object: each an ``uns``
    record (the only slot a structure that follows its labeling is in), of a
    modality from the modality's."""
    for remove in removes:
        place = _place(adata, remove.slot, remove.key, remove.modality)
        assert isinstance(place, _Place) and place.attribute == "uns"
        del place.holder[remove.key]
