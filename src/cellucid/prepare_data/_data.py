"""
What ``prepare(data=...)`` takes from an AnnData or a MuData.

Extraction fills the same components a caller passes by hand -- ``embeddings``,
``obs``, ``var``, ``gene_expression``, ``connectivities``, ``vector_fields``,
the identity and the launch defaults -- and :func:`cellucid.prepare` checks and
writes them exactly as it checks and writes explicit ones, so an explicit
argument overrides one component and the output is byte for byte what the
same components passed by hand produce. cellucid-r's ``cellucid_prepare(data
= ...)`` follows the same rule.

Nothing here imports anndata or mudata: an object is recognized by its class,
so a MuData is handled without ``mudata`` installed (it could not exist
without it).
"""

from __future__ import annotations

import logging
from collections.abc import Collection, Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass
from typing import Any, Literal, get_args

import numpy as np
import pandas as pd
from scipy import sparse

from .._console import ConsoleWhenUnhandled
from ..data_mapping import (
    DEFAULT_GRAPH_KEY,
    default_graph,
    is_numeric_frame,
    unique_names_note,
    vector_field_keys,
)
from ._totals import NAMED_OVER, OVER_SOURCE_PANEL

#: The ``uns`` key of Scanpy's record of ``obsp['connectivities']``
#: (``sc.pp.neighbors``), under which ``prepare()`` writes the record of the
#: graph it writes as ``obsp['connectivities']``.
NEIGHBORS_RECORD = "neighbors"

#: The parts of a neighbors record ``prepare()`` reads: the graph's key,
#: rewritten to the one it writes; the distances' key, left out with the
#: distances (``prepare()`` writes one graph); and how the graph was made.
_RECORD_PARTS = ("connectivities_key", "distances_key", "params")

#: The launch defaults ``uns['cellucid']['defaults']`` may hold, by the
#: ``prepare()`` argument each one fills. ``knn`` and ``expression`` are not
#: here: ``prepare()`` writes ``obsp['connectivities']`` and ``X`` alone, and
#: the viewer's own rule finds them.
_DEFAULT_ARGUMENTS = {
    "latentKey": "latent_key",
    "obsKeys": "obs_keys",
    "geneIdColumn": "var_gene_id_column",
    "vectorFieldDefault": "vector_field_default",
    "normalizeEmbeddings": "normalize_embeddings",
    "centroidMinPoints": "centroid_min_points",
    "modality": "modality",
}


#: Why ``prepare()`` says a note of ``data`` (:class:`Note`): a part it
#: does not write as ``data`` holds it, or what it changes of it. Each code's
#: meaning, and which writers give it, is ``prepare_note_reasons.json``, the
#: list this package shares with cellucid-r (a copy in its ``inst/``): a case
#: both packages meet has one code.
NoteReason = Literal[
    "no-encoding",
    "not-coordinates",
    "matrix-chosen",
    "one-matrix",
    "one-graph",
    "record-of-unwritten-graph",
    "no-stored-value",
    "not-a-record-part",
    "colors-not-text",
    "colors-not-categorical",
    "too-few-colors",
    "color-not-hex",
    "names-made-unique",
    "names-changed-when-read",
    "no-embedding",
]
_NOTE_REASONS = frozenset(get_args(NoteReason))


@dataclass(frozen=True)
class Note:
    """What ``prepare()`` says of ``data``: a part it does not write as
    ``data`` holds it, or what it changes of it, and why.

    ``component``: the ``prepare()`` argument the part belongs to (an explicit
    argument of that name replaces the component, and a note of what
    ``data`` holds of it goes with it); ``elements``: where each part is in
    ``data`` (``uns['small']``, ``obsm['labels']``; the names themselves, for
    names made unique); ``reason``: why (:data:`NoteReason`); ``text``: the
    sentence said. :func:`say_note` logs it as a record holding these four
    fields, cellucid-r's condition of class ``cellucid_note`` holds the same.
    """

    component: str
    reason: NoteReason
    elements: tuple[str, ...]
    text: str

    def __post_init__(self) -> None:
        # The type checker holds every code written here to NoteReason; this
        # holds a code made at run time to it too, as cellucid-r's .note() does.
        if self.reason not in _NOTE_REASONS:
            raise ValueError(f"{self.reason!r} is no note reason (NoteReason).")


#: The logger every note ``prepare()`` says is a record of: public, named on
#: the reference page, so a script reads what was left out of ``data``, and
#: why, from the records, and sets its level to silence them.
NOTES_LOGGER = "cellucid.prepare"
_NOTES = logging.getLogger(NOTES_LOGGER)
# With no logging set up, the notes are seen as R's messages are, on standard
# error, and a name the console cannot encode is escaped, never lost.
_NOTES.addHandler(ConsoleWhenUnhandled())


def say_note(note: Note) -> None:
    """Say ``note``: one record of :data:`NOTES_LOGGER`, its message the
    sentence and its attributes the note's fields (``component``,
    ``reason``, ``elements``, ``text``), as cellucid-r's ``cellucid_note``
    condition carries them. Every note ``prepare()`` says goes through here.

    It is logged at ``WARNING``: with no logging set up, the logger's
    handler, ``_console.ConsoleWhenUnhandled``, writes the sentence alone to
    standard error, as R says a message, so a note is seen without any setup;
    a handler of the caller's takes the records instead.
    """
    _NOTES.warning(note.text, extra=asdict(note))


def names_made_unique_note(component: str, renamed: Sequence[tuple[str, str]], what: str) -> Note:
    """The note of ``what`` (``"Cell names"``, ``"Gene names"``) made unique
    (``renamed``: the ``(from, to)`` pairs :func:`..data_mapping.make_unique_names`
    gives), naming each name held more than once."""
    repeated = tuple(dict.fromkeys(name for name, _ in renamed))
    text = unique_names_note(filled_from_index=0, renamed=renamed, source=None)
    return Note(component, "names-made-unique", repeated, f"{what}: {text}")


def storable_columns_noted(frame: Any, what: str, component: str) -> tuple[Any, Note | None]:
    """``frame`` with the columns Cellucid stores (:func:`._inputs.storable_columns`),
    and the note naming the others (``what``: how ``frame`` is named)."""
    from ._inputs import storable_columns

    stored, text = storable_columns(frame, what)
    if text is None:
        return stored, None
    left = tuple(f"{what}[{str(column)!r}]" for column in frame.columns if column not in stored.columns)
    return stored, Note(component, "no-encoding", left, text)


def _class_names(value: object) -> set[tuple[str, str]]:
    return {(cls.__module__.split(".", 1)[0], cls.__name__) for cls in type(value).__mro__}




def is_anndata(value: object) -> bool:
    """Whether ``value`` is an ``anndata.AnnData``."""
    return ("anndata", "AnnData") in _class_names(value)


def native(value: Any) -> Any:
    """A value read from ``uns`` as plain Python: arrays become lists, NumPy scalars numbers."""
    if isinstance(value, Mapping):
        return {str(key): native(item) for key, item in value.items()}
    if isinstance(value, np.ndarray):
        return [native(item) for item in value.tolist()]
    if isinstance(value, list | tuple):
        return [native(item) for item in value]
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, bytes):
        return value.decode()
    if isinstance(value, np.str_):
        return str(value)
    return value


def cellucid_record(uns: Mapping[str, Any], *, what: str) -> dict[str, Any]:
    """The ``prepare()`` arguments ``uns['cellucid']`` fills: identity, citation, source,
    defaults, and the column of the cells' totals over all genes."""
    record = uns.get("cellucid") if isinstance(uns, Mapping) else None
    if record is None:
        return {}
    if not isinstance(record, Mapping):
        raise TypeError(f"{what}.uns['cellucid'] must be a mapping, got {type(record).__name__}.")
    # Only the keys read below are converted: the record of a Cellucid-ready
    # dataset (one prepare() wrote) also holds its outlier quantiles (one value per cell and categorical column),
    # which prepare() recomputes and would otherwise turn into Python lists.
    record = {
        str(key): native(item)
        for key, item in record.items()
        if str(key) in ("id", "name", "description", "citation", "source", "defaults", "totalCounts")
    }
    filled: dict[str, Any] = {}
    for key, argument in (("id", "dataset_id"), ("name", "dataset_name"), ("description", "dataset_description")):
        if key in record:
            filled[argument] = record[key]
    for key, text_key, (text_argument, url_argument) in (
        ("citation", "text", ("citation_text", "citation_url")),
        ("source", "name", ("source_name", "source_url")),
    ):
        linked = record.get(key)
        if isinstance(linked, Mapping):
            if text_key in linked:
                filled[text_argument] = linked[text_key]
            if "url" in linked:
                filled[url_argument] = linked["url"]
    defaults = record.get("defaults")
    if isinstance(defaults, Mapping):
        slots: dict[str, Any] = {}
        for slot in ("1d", "2d", "3d"):
            spec = defaults.get(f"embedding{slot}")
            if isinstance(spec, str):
                slots[slot] = spec
            elif isinstance(spec, Mapping) and isinstance(spec.get("key"), str):
                columns = spec.get("columns")
                slots[slot] = spec["key"] if columns is None else (spec["key"], list(columns))
        if slots:
            filled["embedding_defaults"] = slots
        for key, argument in _DEFAULT_ARGUMENTS.items():
            if defaults.get(key) is not None:
                filled[argument] = defaults[key]
    # The caller's column of the cells' totals (over all genes, or over the
    # source's gene panel) stays named (``total_counts=``, with what it
    # covers, ``total_counts_over=``); totals over the stored genes are summed
    # again from the genes then stored (``._totals``).
    totals = record.get("totalCounts")
    if isinstance(totals, Mapping):
        entries = {None: totals} if "field" in totals else totals
        named = {
            modality: entry
            for modality, entry in entries.items()
            if isinstance(entry, Mapping) and entry.get("over") in NAMED_OVER
        }
        if named:
            filled["total_counts"] = (
                named[None]["field"] if None in named else {str(modality): entry["field"] for modality, entry in named.items()}
            )
            panel = [modality for modality, entry in named.items() if entry["over"] == OVER_SOURCE_PANEL]
            if panel:
                filled["total_counts_over"] = (
                    OVER_SOURCE_PANEL if None in named else {str(modality): OVER_SOURCE_PANEL for modality in panel}
                )
    return filled


def _recorded_graph(key: str, record: Any) -> str | None:
    """The ``obsp`` key of the graph the ``uns[key]`` entry is Scanpy's
    neighbors record of: its ``connectivities_key``; ``connectivities`` for
    ``uns['neighbors']`` naming none (Scanpy's rule, and what a file of a
    Scanpy that stored no key holds); None for an entry that is no record."""
    if not isinstance(record, Mapping):
        return None
    named = native(record.get("connectivities_key"))
    if isinstance(named, str):
        return named
    return DEFAULT_GRAPH_KEY if key == NEIGHBORS_RECORD and "connectivities_key" not in record else None


def graph_record(uns: Mapping[str, Any], graph: str | None, *, where: str) -> tuple[Mapping[str, Any] | None, Note | None]:
    """Scanpy's neighbors record of the graph ``obsp[graph]`` in ``uns``, and a note.

    The record is the entry whose ``connectivities_key`` names ``graph``:
    ``uns['neighbors']`` (``sc.pp.neighbors``) or a keyed one
    (``key_added=``), ``uns['neighbors']`` first when both name it. None when
    no entry names ``graph`` (or there is no graph): nothing then says how
    the graph was made, and ``prepare()`` writes no record. The note names
    the records of graphs not written (``where``: how ``uns`` is named).
    """
    records = {str(key): _recorded_graph(str(key), value) for key, value in uns.items()}
    records = {key: named for key, named in records.items() if named is not None}
    chosen = None
    if graph is not None:
        naming = [key for key, named in records.items() if named == graph]
        chosen = NEIGHBORS_RECORD if NEIGHBORS_RECORD in naming else (naming[0] if naming else None)
    others = [key for key in records if key != chosen]
    note = None
    if others:
        named = ", ".join(f"{where}[{key!r}] (of obsp[{records[key]!r}])" for key in others)
        note = Note(
            "neighbors",
            "record-of-unwritten-graph",
            tuple(f"{where}[{key!r}]" for key in others),
            f"{named} not written: the neighbors record of a graph prepare() does not write (it writes one graph, and its record).",
        )
    return (None if chosen is None else uns[chosen]), note


def _uns_values(value: Any, label: str, unwritable: list[str]) -> Any:
    """``value`` as the store writes an ``uns`` entry: mappings, arrays of
    numbers, booleans or text, and single texts, numbers and booleans, each
    as it is (a one-element array stays an array). What no AnnData encoding
    the store writes holds (None, an object) is left out and its ``label``
    added to ``unwritable``."""
    if isinstance(value, Mapping):
        written = {}
        for key, item in value.items():
            converted = _uns_values(item, f"{label}[{str(key)!r}]", unwritable)
            if converted is not None:
                written[str(key)] = converted
        return written
    if isinstance(value, list | tuple | np.ndarray):
        try:
            array = np.asarray(value)
        except ValueError:  # ragged: no array holds it
            array = np.asarray([], dtype=np.void)
        if array.dtype.kind in "biuf":
            return np.ascontiguousarray(array)
        # numpy turns a list of texts and numbers into texts: only texts are an array of text.
        items = array.ravel().tolist() if isinstance(value, np.ndarray) else list(value)
        if array.dtype.kind in "UO" and all(isinstance(item, str | np.str_) for item in items):
            return array.astype(str).astype(object)
    elif isinstance(value, bytes | np.bytes_):
        return bytes(value).decode()
    elif isinstance(value, np.generic | str | bool | int | float) and not isinstance(value, np.void):
        item = native(value)
        if isinstance(item, str | bool | int | float):
            return item
    unwritable.append(label)
    return None


def neighbors_record(record: object, *, label: str, explicit: bool) -> tuple[dict[str, Any], list[Note]]:
    """The neighbors record ``prepare()`` writes as ``uns['neighbors']`` for
    the graph it writes as ``obsp['connectivities']``, and its notes.

    ``record`` is Scanpy's (``sc.pp.neighbors``' ``uns['neighbors']``) as
    its source holds it. ``connectivities_key`` names the graph as written;
    ``params`` (``use_rep``, ``n_neighbors``, ``method``, ``metric`` and the
    rest) are written as the source has them, and a record without them is
    written without them: nothing is added that the source did not say.
    ``distances_key`` is left out, as the distances are (one graph is
    written). An entry no AnnData encoding holds (None, an object) and parts
    of no Scanpy record are left out and named in a note each; given
    ``explicit``-ly (``neighbors=``), such an entry is refused instead.
    """
    if not isinstance(record, Mapping):
        raise TypeError(f"{label} must be a mapping, Scanpy's neighbors record (uns['neighbors']); got {type(record).__name__}.")
    written: dict[str, Any] = {"connectivities_key": DEFAULT_GRAPH_KEY}
    unwritable: list[str] = []
    if "params" in record:
        params = record["params"]
        if not isinstance(params, Mapping):
            raise TypeError(f"{label}['params'] must be a mapping, got {type(params).__name__}.")
        written["params"] = _uns_values(params, f"{label}['params']", unwritable)
    other = [str(key) for key in record if str(key) not in _RECORD_PARTS]
    if explicit and (unwritable or other):
        what = unwritable[0] if unwritable else f"{label}[{other[0]!r}]"
        raise ValueError(
            f"{what} cannot be written: a neighbors record holds connectivities_key, distances_key and params, "
            "and params hold texts, numbers, booleans, arrays of them and mappings."
        )
    notes: list[Note] = []
    if unwritable:
        notes.append(Note(
            "neighbors", "no-stored-value", tuple(unwritable),
            f"{unwritable} not written: no value an AnnData stores.",
        ))
    if other:
        parts = tuple(f"{label}[{key!r}]" for key in other)
        notes.append(Note(
            "neighbors", "not-a-record-part", parts,
            f"{list(parts)} not written: no part of Scanpy's neighbors record the file holds.",
        ))
    return written, notes


def is_cell_array(value: object) -> bool:
    """A per-cell numeric array an ``obsm`` key can hold: 1-D or 2-D numbers (not a table)."""
    if isinstance(value, pd.DataFrame):
        return False
    if sparse.issparse(value):
        matrix: Any = value
        return bool(matrix.ndim == 2 and np.dtype(matrix.dtype).kind in "iuf")
    dtype = getattr(value, "dtype", None)
    shape = getattr(value, "shape", None)
    return dtype is not None and shape is not None and np.dtype(dtype).kind in "iuf" and len(shape) in (1, 2)


def _width(value: Any) -> int:
    shape = value.shape
    return 1 if len(shape) == 1 else int(shape[1])


def readable_obsm(obsm: Mapping[str, Any]) -> dict[str, Any]:
    """The entries of an object's ``obsm`` ``prepare()`` reads (:func:`split_obsm`):
    numeric arrays and data frames of numbers."""
    return {key: value for key, value in obsm.items() if is_cell_array(value) or is_numeric_frame(value)}


def split_obsm(obsm: Mapping[str, Any]) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    """An object's ``obsm`` as ``prepare()`` takes it: embeddings, and vector fields.

    Every numeric array is kept, under its own key. One named
    ``<field>_<basis>`` (scVelo's name) as wide as the embedding ``X_<basis>``
    is the vector field ``<field>`` on that embedding; ``prepare()`` writes it
    back under the same key. A data frame of numbers
    (:func:`cellucid.data_mapping.is_numeric_frame`)
    is kept too, under its key, and is never a vector field. Other tables and
    non-numeric arrays are not embeddings and are left out.
    """
    arrays = readable_obsm(obsm)
    fields: dict[str, dict[str, Any]] = {}
    vector_keys: set[str] = set()
    plain = {key: value for key, value in arrays.items() if is_cell_array(value)}
    for key, parsed in vector_field_keys(plain).items():
        embedding = plain.get(parsed.embedding_key)
        if embedding is not None and _width(embedding) == _width(plain[key]):
            fields.setdefault(parsed.field, {})[parsed.embedding_key] = arrays[key]
            vector_keys.add(key)
    embeddings = {key: value for key, value in arrays.items() if key not in vector_keys}
    return embeddings, fields


#: The component holding ``X``'s ``var`` when the matrix chosen is not ``X``
#: (``raw``): the genes of a ``gene_expression=`` given explicitly.
X_VAR_COMPONENT = "_x_var"


def _x_holds_scaled_values(x: Any) -> bool:
    """Whether ``X`` holds scaled values as the default expression rule reads
    it (``expressionRuleInputs``): a dense float matrix whose first row holds a
    negative value -- ``sc.pp.scale`` centers every gene, so about half of any
    cell's values are negative, while counts and normalized values never are.
    A sparse matrix is not scaled. One row read."""
    if sparse.issparse(x) or hasattr(x, "format") or getattr(x, "ndim", None) != 2:
        return False
    if np.dtype(x.dtype).kind != "f" or x.shape[0] == 0 or x.shape[1] == 0:
        return False
    return bool((np.asarray(x[0:1]) < 0).any())


def default_expression_of(adata: Any, *, where: str = "adata") -> tuple[str | None, Any, Any, str | None]:
    """The matrix the viewer opens ``adata`` with (:func:`..data_mapping.default_expression`):
    its name (``"X"``, ``"raw"``, ``"layer:<name>"``, None), the matrix, its
    genes' ``var``, and a note saying why it is not ``X`` (None when it is)."""
    from ..data_mapping import default_expression

    has_x = adata.X is not None
    raw = adata.raw
    chosen = default_expression(
        has_x=has_x,
        has_raw=raw is not None,
        layers=[str(name) for name in adata.layers],
        raw_has_more_genes=has_x and raw is not None and raw.n_vars > adata.n_vars,
        x_scaled=has_x and raw is not None and _x_holds_scaled_values(adata.X),
    )
    keep_x = (
        "to write X instead: gene_expression=adata.X, var=adata.var" if where == "adata"
        else f"to write X instead, set {where}.raw = None"
    )
    if chosen.expression == "raw":
        why = {
            "raw-more-genes": f"raw holds more genes than X ({raw.n_vars:,} against {adata.n_vars:,})",
            "x-scaled": "X holds scaled values (negative ones, from sc.pp.scale)",
            None: "there is no X",
        }[chosen.reason]
        note = (
            f"{'' if where == 'adata' else where + ': '}raw.X written as X, with raw.var as its genes: {why}, and "
            f"Scanpy and the viewer read genes from raw then{'' if not has_x else f' ({keep_x})'}."
        )
        return "raw", raw.X, raw.var, note
    if chosen.expression is not None and chosen.expression.startswith("layer:"):
        name = chosen.expression[len("layer:"):]
        another = (
            "gene_expression=adata.layers[name]" if where == "adata" else f"{where}.X = {where}.layers[name]"
        )
        note = (
            f"{'' if where == 'adata' else where + ': '}layers[{name!r}] written as X: there is no X or raw, and "
            f"the viewer opens this layer (to write another: {another})."
        )
        return chosen.expression, adata.layers[name], adata.var, note
    if chosen.expression == "X":
        return "X", adata.X, adata.var, None
    return None, None, None, None


def matrix_chosen_note(expression: str | None, text: str, *, where: str = "adata") -> Note:
    """The note of :func:`default_expression_of` choosing ``raw`` or a layer
    (``expression``: ``"raw"``, ``"layer:<name>"``) of ``where`` as the matrix
    written as ``X`` (``where``: how the object is named, as there)."""
    name = "raw" if expression == "raw" else f"layers[{str(expression).removeprefix('layer:')!r}]"
    return Note("gene_expression", "matrix-chosen", (name if where == "adata" else f"{where}.{name}",), text)


def _parts(where: str) -> str:
    """How a part of the object ``where`` names is written: ``obsp['x']`` of
    ``adata``, the object prepared, else under its name (``mdata.obsp['x']``,
    ``mdata.mod['rna'].obsp['x']``)."""
    return "" if where == "adata" else f"{where}."


def entries_not_read(
    obsm: Mapping[str, Any], *, read: Collection[str], where: str = "adata", why: str = "holds no numeric coordinates"
) -> list[Note]:
    """The notes naming the entries of ``where``'s ``obsm`` not among those
    ``read`` (their keys), each with ``why`` it was not read."""
    return [
        Note("embeddings", "not-coordinates", (f"{_parts(where)}obsm[{key!r}]",), f"{_parts(where)}obsm[{key!r}] {why} and was not read.")
        for key in obsm
        if key not in read
    ]


def matrices_not_read(adata: Any, expression: str | None, *, where: str = "adata") -> list[Note]:
    """The notes naming the layers and ``raw`` of ``adata`` (an AnnData, or
    the modality ``where`` names) not read: ``prepare()`` writes one matrix of
    it, ``expression`` (:func:`default_expression_of`)."""
    notes = []
    parts = _parts(where)
    left = [name for name in adata.layers if expression != f"layer:{name}"]
    if left:
        notes.append(Note(
            "gene_expression", "one-matrix", tuple(f"{parts}layers[{name!r}]" for name in left),
            f"layers not read: {left} (prepare() writes one matrix; to write a layer: gene_expression=adata.layers[name])."
            if where == "adata" else
            f"{parts}layers not read: {left} (prepare() writes one matrix of a modality; to write a layer: "
            f"{where}.X = {where}.layers[name]).",
        ))
    if adata.raw is not None and expression != "raw":
        notes.append(Note(
            "gene_expression", "one-matrix", (f"{parts}raw",),
            "raw not read (prepare() writes one matrix; to write raw: gene_expression=adata.raw.X, var=adata.raw.var)."
            if where == "adata" else
            f"{parts}raw not read (prepare() writes one matrix of a modality, the one the viewer opens it with).",
        ))
    return notes


def graphs_not_read(keys: Iterable[str], read: str | None, *, why: str, where: str = "adata") -> Note | None:
    """The note naming the graphs of ``where``'s ``obsp`` (``keys``) but the
    one ``read`` (None for none), with ``why``; None when there is none."""
    other = [key for key in keys if key != read]
    if not other:
        return None
    parts = _parts(where)
    return Note("connectivities", "one-graph", tuple(f"{parts}obsp[{key!r}]" for key in other), f"{parts}obsp {other} not read ({why}).")


def anndata_components(adata: Any, notes: list[Note] | None = None) -> dict[str, Any]:
    """Every component ``prepare()`` takes, as ``adata`` holds it.

    The expression matrix and its genes are the ones the viewer opens the
    AnnData with (:func:`default_expression_of`): ``raw`` when it holds more
    genes than ``X`` or ``X`` is scaled, else ``X``; without ``X``, ``raw``
    or a layer; ``obsm`` gives the embeddings, tables and vector fields
    (:func:`split_obsm`); ``obsp['connectivities']`` the neighbor graph,
    with Scanpy's record of it (:func:`graph_record`);
    ``uns['cellucid']`` the identity and launch defaults. What is not written
    goes in ``notes`` (:class:`Note`), by the component it would have been
    part of (shown when that component comes from ``adata``), as cellucid-r
    names what it does not write: obs and var columns of no AnnData encoding
    Cellucid writes, obsm entries that are neither numeric arrays nor data
    frames of numbers, layers, ``raw`` and other obsp graphs.
    """
    from ._inputs import ObsColors, held_obs_colors, storable_columns

    notes = [] if notes is None else notes
    embeddings, fields = split_obsm(adata.obsm)
    obs, note = storable_columns_noted(adata.obs, "obs", "obs")
    if note is not None:
        notes.append(note)
    notes.extend(entries_not_read(adata.obsm, read=readable_obsm(adata.obsm)))
    components: dict[str, Any] = {
        "embeddings": embeddings,
        "obs": obs,
        # Scanpy's colors of its columns, uns['<column>_colors'].
        "obs_colors": ObsColors(colors=held_obs_colors(adata.uns, list(obs.columns)), explicit=False),
    }
    if fields:
        components["vector_fields"] = fields
    # The matrix the viewer opens this AnnData with (default_expression), so
    # the file prepared from it opens on the same genes and values.
    expression, matrix, genes, chosen_note = default_expression_of(adata)
    if matrix is not None:
        components["gene_expression"] = matrix
        var, note = storable_columns_noted(genes, "raw.var" if expression == "raw" else "var", "var")
        components["var"] = var
        if note is not None:
            notes.append(note)
    if chosen_note is not None:
        notes.append(matrix_chosen_note(expression, chosen_note))
    if expression not in (None, "X") and adata.X is not None:
        # X's genes, for a gene_expression= given in place of the matrix chosen
        # (a layer of X's genes, X itself): an explicit matrix goes with var.
        components[X_VAR_COMPONENT], _ = storable_columns(adata.var, "var")
    notes.extend(matrices_not_read(adata, expression))
    # The graph the viewer's default rule opens with (default_graph):
    # connectivities, else Seurat's <assay>_snn (an AnnData converted from a
    # Seurat object), written as obsp['connectivities'].
    graph = default_graph(adata.obsp.keys())
    note = graphs_not_read(
        adata.obsp.keys(), graph,
        why=f"prepare() writes one graph, obsp[{graph!r}], as obsp['connectivities'], the viewer's neighbor graph"
        if graph is not None else
        "no undirected neighbor graph: prepare() writes obsp['connectivities'] or a Seurat '<assay>_snn' graph",
    )
    if note is not None:
        notes.append(note)
    if graph is not None:
        components["connectivities"] = adata.obsp[graph]
    components.update(graph_record_components(adata.uns, graph, where="uns", notes=notes))
    components.update(cellucid_record(adata.uns, what="data"))
    return components


def graph_record_components(
    uns: Mapping[str, Any], graph: str | None, *, where: str, notes: list[Note] | None
) -> dict[str, Any]:
    """The ``neighbors`` component of the graph ``obsp[graph]`` an object
    gives (:func:`graph_record`), as :func:`neighbors_record` writes it;
    empty when no record names the graph. Its notes go in ``notes``."""
    record, note = graph_record(uns, graph, where=where)
    if note is not None and notes is not None:
        notes.append(note)
    if record is None:
        return {}
    written, left = neighbors_record(record, label=f"{where}[{NEIGHBORS_RECORD!r}]", explicit=False)
    if notes is not None:
        notes.extend(left)
    return {"neighbors": written}
