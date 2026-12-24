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

import contextlib
import logging
from collections.abc import Collection, Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass
from typing import Any, Literal, get_args

import numpy as np
import pandas as pd
from scipy import sparse

from .._console import ConsoleWhenUnhandled
from .._contracts import ArgumentError
from .._source_arrays import columns_shape, is_lazy_sparse
from ..data_mapping import (
    DEFAULT_GRAPH_KEY,
    default_graph,
    is_numeric_frame,
    unique_names_note,
    vector_field_keys,
)

#: The ``uns`` key of Scanpy's record of ``obsp['connectivities']``
#: (``sc.pp.neighbors``), under which ``prepare()`` writes the record of the
#: graph it writes as ``obsp['connectivities']``.
NEIGHBORS_RECORD = "neighbors"

#: The parts of a neighbors record ``prepare()`` reads: the graph's key,
#: rewritten to the one it writes; the distances' key, left out with the
#: distances (``prepare()`` writes one graph); and how the graph was made.
_RECORD_PARTS = ("connectivities_key", "distances_key", "params")

#: Why ``prepare()``, or a server presenting an object, says a note of ``data``
#: (:class:`Note`): a part it does not write as ``data`` holds it, or what it changes of it. Each code's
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
    "not-a-store-key",
    "values-not-stored",
    "not-an-image",
    "fullres-image",
    "image-without-coordinates",
    "not-in-the-file",
    "totals-of-other-values",
    "of-a-modality",
]
_NOTE_REASONS = frozenset(get_args(NoteReason))


@dataclass(frozen=True)
class Note:
    """What ``prepare()``, or a server presenting an object, says of ``data``:
    a part it does not write as ``data`` holds it, or what it changes of it, and why.

    ``component``: the ``prepare()`` argument the part belongs to (an explicit
    argument of that name replaces the component, and a note of what
    ``data`` holds of it goes with it), or the part itself where no argument
    gives it (``uns``, ``varm``, ``varp``); ``elements``: where each part is in
    ``data`` (``uns['small']``, ``obsm['labels']``; the names themselves, for
    cell or gene names made unique); ``reason``: why (:data:`NoteReason`); ``text``: the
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


#: The logger every note ``prepare()``, or a server presenting an object,
#: says is a record of: public, named on the reference page, so a script reads
#: what was left out of ``data``, and why, from the records, and sets its
#: level to silence them.
NOTES_LOGGER = "cellucid.prepare"
_NOTES = logging.getLogger(NOTES_LOGGER)
# With no logging set up, the notes are seen as R's messages are, on standard
# error, and a name the console cannot encode is escaped, never lost.
_NOTES.addHandler(ConsoleWhenUnhandled())


def say_note(note: Note) -> None:
    """Say ``note``: one record of :data:`NOTES_LOGGER`, its message the
    sentence and its attributes the note's fields (``component``,
    ``reason``, ``elements``, ``text``), as cellucid-r's ``cellucid_note``
    condition carries them. Every note ``prepare()`` says goes through here,
    and every one of an object shown (:mod:`cellucid._served_store`), in the
    same words: cellucid-r's view of an object says ``cellucid_prepare()``'s too.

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


def storable_columns_noted(
    frame: Any, what: str, component: str, *, shown: Collection[Any] | None = None
) -> tuple[Any, Note | None]:
    """``frame`` with the columns Cellucid stores (:func:`._inputs.storable_columns`),
    and the note naming the others (``what``: how ``frame`` is named; ``shown``:
    the columns asked for, the only ones a note then names)."""
    from ._inputs import storable_columns

    stored, left = storable_columns(frame)
    return stored, _columns_note(
        left, what, component, "no-encoding", shown,
        "no AnnData encoding Cellucid writes", "convert them to text or numbers to keep them",
    )


def _columns_note(
    left: Sequence[Any], what: str, component: str, reason: NoteReason, shown: Collection[Any] | None, why: str, remedy: str
) -> Note | None:
    """The note of the columns ``left`` out of the data frame named ``what``; None when there is none to name."""
    named = [column for column in left if shown is None or column in shown]
    if not named:
        return None
    names = [str(column) if isinstance(column, str) else column for column in named]
    elements = tuple(f"{what}[{name!r}]" for name in names)
    return Note(component, reason, elements, f"{what}: not stored, {why}: {names} ({remedy}).")


def held_frame(
    frame: Any, what: str, component: str, *, shown: Collection[Any] | None = None
) -> tuple[pd.DataFrame, list[Note]]:
    """A data frame of an object in memory as a server presents it: the
    columns ``prepare()`` stores, each as it stores it
    (:func:`._inputs.stored_column`), and the notes of the ones left out -- the
    ones it leaves out (:func:`storable_columns_noted`), and the ones no store
    can name (:func:`._inputs.unnameable`, a name held twice, anndata's own
    ``_index``), which it refuses. ``what``, ``component`` and ``shown`` as there.
    Rows named by dates or anything else no text are refused as it refuses them.
    The frame given is not changed, and a column stored as it is is not copied.
    """
    from ._inputs import _row_names, names_rows, stored_as_it_is, stored_column, unnameable

    if not isinstance(frame, pd.DataFrame):
        raise ArgumentError("argument-frame", f"{what} must be a pandas DataFrame, got {type(frame).__name__}.")
    if not names_rows(frame.index):
        _row_names(frame, what)
    repeated = frame.columns.duplicated(keep=False)
    nameable = [
        not (unnameable(column) or column == "_index" or twice)
        for column, twice in zip(frame.columns, repeated, strict=True)
    ]
    unnamed = [column for column, kept in zip(frame.columns, nameable, strict=True) if not kept]
    notes = [_columns_note(
        list(dict.fromkeys(unnamed)), what, component, "not-a-store-key", shown,
        "no name a store can hold", "a name is text without '/', held once; rename them to keep them",
    )]
    stored, note = storable_columns_noted(frame.loc[:, nameable] if unnamed else frame, what, component, shown=shown)
    notes.append(note)
    held = stored.copy(deep=False)
    held.columns = pd.Index(list(held.columns), dtype=object)  # of one level, whatever was left out
    for column in stored.columns:
        if not stored_as_it_is(stored[column].dtype):
            held[column] = stored_column(stored[column], f"{what} column {column!r}")
    index = held.index
    if not isinstance(index.dtype, np.dtype):
        index = pd.Index(index.to_numpy(dtype=object), dtype=object, name=index.name)
    if index.name is not None and (unnameable(index.name) or index.name in held.columns):
        # anndata stores the index under its name, beside the columns.
        index = index.rename(None)
    held.index = index
    return held, [note for note in notes if note is not None]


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


def uns_values(value: Any, label: str, unwritable: list[str]) -> Any:
    """``value`` as the store writes an ``uns`` entry: mappings, arrays of
    numbers, booleans or text, and single texts, numbers and booleans, each
    as it is (a one-element array stays an array). What no AnnData encoding
    the store writes holds (None, an object, a date, a set), and what no store
    can name, is left out and its ``label`` added to ``unwritable``."""
    from ._inputs import unnameable

    if isinstance(value, Mapping):
        written = {}
        for key, item in value.items():
            if unnameable(str(key)):
                unwritable.append(f"{label}[{str(key)!r}]")
                continue
            converted = uns_values(item, f"{label}[{str(key)!r}]", unwritable)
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
        with contextlib.suppress(UnicodeDecodeError):
            return bytes(value).decode()
    elif isinstance(value, np.generic | str | bool | int | float) and not isinstance(value, np.void):
        item = native(value)
        # A whole number past 64 bits has no stored type.
        if isinstance(item, str | float) or isinstance(item, int) and -(2**63) <= item < 2**64:
            return item
    unwritable.append(label)
    return None


def no_stored_value_note(component: str, left: Sequence[str]) -> Note:
    """The note of the values ``left`` out of a record, or of ``uns``, that no AnnData stores."""
    return Note(component, "no-stored-value", tuple(left), f"{list(left)} not written: no value an AnnData stores.")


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
        raise ArgumentError("argument-neighbors-record", f"{label} must be a mapping, Scanpy's neighbors record (uns['neighbors']); got {type(record).__name__}.")
    written: dict[str, Any] = {"connectivities_key": DEFAULT_GRAPH_KEY}
    unwritable: list[str] = []
    if "params" in record:
        params = record["params"]
        if not isinstance(params, Mapping):
            raise ArgumentError("argument-neighbors-params", f"{label}['params'] must be a mapping, got {type(params).__name__}.")
        written["params"] = uns_values(params, f"{label}['params']", unwritable)
    other = [str(key) for key in record if str(key) not in _RECORD_PARTS]
    if explicit and (unwritable or other):
        what = unwritable[0] if unwritable else f"{label}[{other[0]!r}]"
        raise ArgumentError(
            "argument-neighbors-unwritten",
            f"{what} cannot be written: a neighbors record holds connectivities_key, distances_key and params, "
            "and params hold texts, numbers, booleans, arrays of them and mappings."
        )
    notes: list[Note] = []
    if unwritable:
        notes.append(no_stored_value_note("neighbors", unwritable))
    if other:
        parts = tuple(f"{label}[{key!r}]" for key in other)
        notes.append(Note(
            "neighbors", "not-a-record-part", parts,
            f"{list(parts)} not written: no part of Scanpy's neighbors record the file holds.",
        ))
    return written, notes


def is_cell_array(value: object) -> bool:
    """A per-cell numeric array an ``obsm`` key can hold: 1-D or 2-D numbers (:func:`columns_shape`), not a table."""
    if isinstance(value, pd.DataFrame):
        return False
    if sparse.issparse(value):
        matrix: Any = value
        return bool(matrix.ndim == 2 and np.dtype(matrix.dtype).kind in "iuf")
    dtype = getattr(value, "dtype", None)
    shape = getattr(value, "shape", None)
    return dtype is not None and shape is not None and np.dtype(dtype).kind in "iuf" and len(columns_shape(shape)) in (1, 2)


#: Rows of a per-cell array looked at a time for one with a value in every column.
_PLACED_SLAB_ROWS = 1 << 16


def places_a_cell(value: Any) -> bool:
    """Whether some cell has a value in every column of a per-cell array or
    table of numbers: what ``obsm`` of a store holds
    (``_require_placed_float32``, of one given). The pseudotimes of a thousand
    subsamples, each without some of the cells, have none."""
    values = np.asarray(value.toarray() if sparse.issparse(value) else value)
    if values.dtype.kind != "f" or values.size == 0:
        return True
    slabs = (values[start : start + _PLACED_SLAB_ROWS] for start in range(0, len(values), _PLACED_SLAB_ROWS))
    return any(bool(np.isfinite(slab.reshape(len(slab), -1)).all(axis=1).any()) for slab in slabs)


def _width(value: Any) -> int:
    shape = value.shape
    return 1 if len(shape) == 1 else int(shape[1])


def readable_obsm(obsm: Mapping[str, Any]) -> dict[str, Any]:
    """The entries of an object's ``obsm`` ``prepare()`` reads (:func:`split_obsm`):
    numeric arrays that place a cell and data frames of numbers."""
    return {key: value for key, value in obsm.items() if (is_cell_array(value) or is_numeric_frame(value)) and places_a_cell(value)}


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


#: The component naming the ``obsm`` keys the object's record says are tables (:func:`computed_tables`).
COMPUTED_TABLES_COMPONENT = "_computed_tables"


def computed_tables(uns: Any) -> frozenset[str]:
    """The ``obsm`` keys an object's record of computed results says are
    tables (``uns['cellucid']['computed']``, each result's ``tables``): a data
    frame under one keeps its columns' names whatever they say, where the
    names of any other may only say its columns' places
    (:func:`._inputs.resolve_embeddings`). A modality's own are not among
    them: ``uns`` is the root's, and so are the keys."""
    from ..anndata_session._computed import COMPUTED_KEY, element_of_name
    from ..anndata_session._records import recorded_entries

    listed = [entry.get("tables") for entry in recorded_entries(uns, COMPUTED_KEY)]
    elements = [element_of_name(name) for names in listed if isinstance(names, list) for name in names if isinstance(name, str)]
    return frozenset(element[1] for element in elements if element is not None and element[0] == "obsm" and element[2] is None)


#: The component holding the names ``uns`` keeps for the columns of the
#: arrays read (:func:`held_names`), written with the arrays they name.
COLUMN_NAMES_COMPONENT = "_column_names"


def held_names(obsm: Mapping[str, Any], uns: Mapping[str, Any]) -> dict[str, tuple[str, list[str]]]:
    """The ``uns`` list that names the columns of each array of ``obsm`` that
    has one, by the array's key: the list's key and the names
    (:func:`cellucid.anndata_session._obsm_fields.held_column_names`)."""
    from ..anndata_session._obsm_fields import held_column_names

    held = {key: held_column_names(str(key), value, uns) for key, value in obsm.items()}
    return {key: named for key, named in held.items() if named is not None}


def written_names(held: Mapping[str, tuple[str, list[str]]], obsm: Mapping[str, np.ndarray]) -> dict[str, np.ndarray]:
    """The ``uns`` entries naming the columns of the arrays written: those of
    ``held`` whose array is written as wide as it is named (an array given in
    its place may be another)."""
    return {
        listed: np.asarray(names, dtype=object)
        for key, (listed, names) in held.items()
        if key in obsm and obsm[key].shape[1] == len(names)
    }


#: The component holding ``X``'s ``var`` when the matrix chosen is not ``X``
#: (``raw``): the genes of a ``gene_expression=`` given explicitly.
X_VAR_COMPONENT = "_x_var"


def _x_holds_scaled_values(x: Any) -> bool:
    """Whether ``X`` holds scaled values as the default expression rule reads
    it (``expressionRuleInputs``): a dense float matrix whose first row holds a
    negative value -- ``sc.pp.scale`` centers every gene, so about half of any
    cell's values are negative, while counts and normalized values never are.
    A sparse matrix is not scaled. One row read."""
    if sparse.issparse(x) or is_lazy_sparse(x) or hasattr(x, "format") or getattr(x, "ndim", None) != 2:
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
    ``read`` (their keys), each with ``why`` it was not read (an array or a
    table that places no cell says that)."""

    def said(value: Any) -> str:
        numeric = is_cell_array(value) or is_numeric_frame(value)
        return "has no cell with a value in every column" if numeric and not places_a_cell(value) else why

    return [
        Note("embeddings", "not-coordinates", (f"{_parts(where)}obsm[{key!r}]",), f"{_parts(where)}obsm[{key!r}] {said(value)} and was not read.")
        for key, value in obsm.items()
        if key not in read
    ]


def matrices_not_read(adata: Any, expression: str | None, *, where: str = "adata", layers: Collection[str] = ()) -> list[Note]:
    """The notes naming the layers and ``raw`` of ``adata`` (an AnnData, or
    the modality ``where`` names) not read: ``prepare()`` writes one matrix of
    it, ``expression`` (:func:`default_expression_of`), and the ``layers``
    asked for."""
    notes = []
    parts = _parts(where)
    left = [str(name) for name in adata.layers if expression != f"layer:{name}" and name not in layers]
    if left:
        notes.append(Note(
            "gene_expression", "one-matrix", tuple(f"{parts}layers[{name!r}]" for name in left),
            f"layers not read: {left} (prepare() writes X; to write a layer beside it: layers={left[:1]}, in its place: "
            "gene_expression=adata.layers[name])."
            if where == "adata" else
            f"{parts}layers not read: {left} (prepare() writes the X of a modality; to write a layer beside it, name it in "
            f"layers, in its place: {where}.X = {where}.layers[name]).",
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


def anndata_components(adata: Any, notes: list[Note] | None = None, layers: Sequence[str] = ()) -> dict[str, Any]:
    """Every component ``prepare()`` takes, as ``adata`` holds it; of its
    ``layers``, those named.

    The expression matrix and its genes are the ones the viewer opens the
    AnnData with (:func:`default_expression_of`): ``raw`` when it holds more
    genes than ``X`` or ``X`` is scaled, else ``X``; without ``X``, ``raw``
    or a layer; ``obsm`` gives the embeddings, tables and vector fields
    (:func:`split_obsm`), and the proteins a curated CITE-seq file keeps in
    ``uns`` are a table beside them; ``obsp['connectivities']`` the neighbor graph,
    with Scanpy's record of it (:func:`graph_record`); ``uns['spatial']`` the
    images of tissue sections (:mod:`._tissue`);
    ``uns['cellucid']`` the identity and launch defaults. What is not written
    goes in ``notes`` (:class:`Note`), by the component it would have been
    part of (shown when that component comes from ``adata``), as cellucid-r
    names what it does not write: obs and var columns of no AnnData encoding
    Cellucid writes, obsm entries that are neither numeric arrays nor data
    frames of numbers, or place no cell, layers, ``raw`` and other obsp graphs.
    """
    from ._inputs import ObsColors, held_obs_colors, storable_columns
    from ._layers import held_layers
    from ._record import held_record, record_components
    from ._tissue import held_tissue

    notes = [] if notes is None else notes
    from ..anndata_session._feature_tables import PROTEIN_TABLE, proteins_of_uns

    embeddings, fields = split_obsm(adata.obsm)
    proteins = proteins_of_uns(adata)
    if proteins is not None and PROTEIN_TABLE not in embeddings:
        embeddings[PROTEIN_TABLE] = proteins
    obs, note = storable_columns_noted(adata.obs, "obs", "obs")
    if note is not None:
        notes.append(note)
    notes.extend(entries_not_read(adata.obsm, read=readable_obsm(adata.obsm)))
    components: dict[str, Any] = {
        "embeddings": embeddings,
        COMPUTED_TABLES_COMPONENT: computed_tables(adata.uns),
        "obs": obs,
        # Scanpy's colors of its columns, uns['<column>_colors'].
        "obs_colors": ObsColors(colors=held_obs_colors(adata.uns, list(obs.columns)), explicit=False),
    }
    if fields:
        components["vector_fields"] = fields
    components[COLUMN_NAMES_COMPONENT] = held_names(embeddings, adata.uns)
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
        components[X_VAR_COMPONENT], _ = storable_columns(adata.var)
    if layers:
        components["layers"] = held_layers(adata, layers)
    notes.extend(matrices_not_read(adata, expression, layers=layers))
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
    components.update(held_tissue(adata.uns, where="uns"))
    components.update(record_components(held_record(adata.uns, where="data"), at="uns['cellucid']"))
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
