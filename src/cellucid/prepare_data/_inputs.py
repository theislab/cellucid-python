"""
Checking what :func:`cellucid.prepare` was given and turning it into elements.

Everything here runs before anything is written -- but a MuData modality's
matrix, which is checked as it is converted, one modality at a time, while
the output is written beside its target under a temporary name (a failure
then removes it, and nothing reaches the target path). The rules are cellucid-r's
(``R/inputs.R``, ``R/anndata-elements.R``), so the two writers accept the same
inputs and produce the same AnnData.
"""

from __future__ import annotations

import re
import unicodedata
import warnings
from collections.abc import Collection, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Any, cast
from urllib.parse import urlparse

import numpy as np
import pandas as pd
from scipy import sparse

from .._cell_names import axis_names, first_difference, require_same_cells
from .._contracts import (
    ArgumentError,
    _display_text_defect,
    _require_display_text,
    _require_prose_text,
    seen_text,
)
from .._launch_defaults import named_genes
from .._non_finite import describe_non_finite
from .._plural import plural
from .._scanpy_colors import colors_key, text_colors
from .._scratch import Scratch
from .._source_arrays import columns_shape, is_lazy_sparse, sparse_source
from ..data_mapping import (
    EMBEDDING_KEY_PREFIX,
    make_unique_names,
    parse_vector_field_key,
    shown_name,
    unique_names_note,
)
from ._cell_totals import TOTALED_CELLS, dense_cell_totals
from ._data import Note, NoteReason, names_made_unique_note, say_note
from ._gene_major import (
    FLOAT32_MAX,
    GeneMajor,
    GeneMajorLayout,
    stored_dtype,
    value_range,
    within_float32,
)
from ._store import ZARR_METADATA_NAMES

# Characters that cannot appear in a file name on every platform, plus the
# path separators and control characters.
_FORBIDDEN_KEY_CHARACTERS = re.compile(r'[/\\<>:"|?*\x00-\x1f]')
_WINDOWS_DEVICE_NAMES = frozenset(
    {"CON", "PRN", "AUX", "NUL", *(f"COM{i}" for i in range(1, 10)), *(f"LPT{i}" for i in range(1, 10))}
)
# The longest name, in UTF-8 bytes, every platform takes as a file name: Linux
# file systems count 255 bytes, macOS 255 UTF-8 characters, Windows 255 UTF-16
# units, and a name's UTF-8 bytes are never fewer than either of those.
MAX_ELEMENT_NAME_BYTES = 255


def _plural(count: int, singular: str, plural: str) -> str:
    return singular if count == 1 else plural


# =============================================================================
# Element keys
# =============================================================================


def unnameable(key: object) -> bool:
    """Whether no store, on disk or served, can hold an element under this
    name: it is not text, is empty, reads as a path (Zarr takes ``\\`` for
    ``/``) or is one of Zarr's own documents. A file written holds its names
    to more (:func:`require_element_key`), so that it opens on every platform."""
    return (
        not isinstance(key, str)
        or not key
        or "/" in key
        or "\\" in key
        or key in (".", "..")
        or key in ZARR_METADATA_NAMES
    )


def require_element_key(key: object, what: str) -> str:
    """One name that becomes a path in the store: an obs or var column, an obsm key.

    In a Zarr store each one is a folder on disk, or an entry name in a
    ``.zarr.zip`` someone may unpack, so it obeys the rules a portable path
    component obeys on every platform. The same rule holds for an ``.h5ad``,
    so the dataset can be converted to Zarr wherever it is copied.
    """
    if not isinstance(key, str) or not key:
        # A frame made of an array numbers its columns; the line that names them.
        frame = what.removesuffix(" column")
        fix = f" Name them first, for example with {frame}.columns = {frame}.columns.astype(str)." if not isinstance(key, str) and frame.isidentifier() else ""
        raise ArgumentError("argument-key-name", f"{what} names must be non-empty strings; got {key!r}.{fix}")
    problem = None
    if _FORBIDDEN_KEY_CHARACTERS.search(key):
        problem = (
            "contains a character that cannot appear in a file name on every "
            'platform (/ \\ < > : " | ? * or a control character)'
        )
    elif key in (".", "..") or key in ZARR_METADATA_NAMES:
        problem = "is reserved by the Zarr store layout"
    elif key.endswith((" ", ".")):
        problem = "ends with a space or a dot, which Windows removes from file names"
    elif key.split(".", 1)[0].upper() in _WINDOWS_DEVICE_NAMES:
        problem = "is a reserved device name on Windows"
    elif len(key.encode("utf-8")) > MAX_ELEMENT_NAME_BYTES:
        problem = (
            f"is {len(key.encode('utf-8')):,} {plural(len(key.encode('utf-8')), 'byte')} long in UTF-8, longer than the "
            f"{MAX_ELEMENT_NAME_BYTES} a file name may be"
        )
    if problem is not None:
        raise ArgumentError(
            "argument-key-path",
            f"{what} {key!r} {problem}. It becomes a path in the store, so rename it."
        )
    return key


def portable_names(names: Sequence[str]) -> list[str]:
    """Names the data gave, side by side in one group, each a name a store
    holds once (the web app's ``portableNames``): a name that is one, and is
    no other's, stays as it is wherever it stands; in the others each
    forbidden character and each space or dot at the end is ``_``, ``_``
    begins a reserved one or none at all, the end is cut to
    :data:`MAX_ELEMENT_NAME_BYTES`, and one that is taken ends ``_2``,
    ``_3``, … (``NK/T`` beside ``NK_T`` is ``NK_T_2``)."""
    taken: set[str] = set()

    def ends(text: str) -> str:
        return re.sub(r"[ .]+\Z", lambda found: "_" * len(found[0]), text)

    def take(name: str) -> bool:
        folded = unicodedata.normalize("NFC", name).lower()
        if folded in taken:
            return False
        taken.add(folded)
        return True

    def kept(name: str) -> bool:
        try:
            require_element_key(name, "A name")
        except ArgumentError:
            return False
        return take(name)

    def made(name: str) -> str:
        base = ends(_FORBIDDEN_KEY_CHARACTERS.sub("_", name))
        if base in ("", ".", "..") or base in ZARR_METADATA_NAMES or base.split(".", 1)[0].upper() in _WINDOWS_DEVICE_NAMES:
            base = f"_{base}"
        number, tail = 1, ""
        while True:
            stem = base
            while stem and len((stem + tail).encode("utf-8")) > MAX_ELEMENT_NAME_BYTES:
                stem = stem[:-1]
            if take(candidate := f"{ends(stem)}{tail}"):
                return candidate
            number += 1
            tail = f"_{number}"

    held = [kept(name) for name in names]
    return [name if stays else made(name) for name, stays in zip(names, held, strict=True)]


def require_column_name(name: object, what: str) -> str:
    """The name of a column, which the viewer lists as a field: a name a store
    holds (:func:`require_element_key`), every character of it seen where it
    is read, so that the name read there is the one that finds the column."""
    key = require_element_key(name, what)
    defect = _display_text_defect(key)
    if defect is not None:
        raise ArgumentError(
            "argument-text-character",
            f"{what} {key!r} {defect}, which is not seen where the name is shown. Rename it."
        )
    return key


@contextmanager
def _renames_named(columns: Sequence[str], what: str) -> Iterator[None]:
    """A refusal of one column's name gives the line that renames every column
    of the frame whose name breaks a rule: what is not seen taken out, then
    what a store cannot hold (:func:`portable_names`)."""
    try:
        yield
    except ArgumentError as error:
        if error.code not in ("argument-key-path", "argument-key-case", "argument-text-character"):
            raise
        renames = {name: to for name, to in zip(columns, portable_names([seen_text(str(name)) for name in columns]), strict=True) if name != to}
        raise ArgumentError(
            error.code,
            f"{error} Every such column at once ({what} is adata.{what} of an AnnData): {what}.rename(columns={renames!r}, inplace=True)."
        ) from None


def folded_key(key: str) -> str:
    """What two names side by side in one group must differ by: the name without its letter case and Unicode form.

    On macOS and Windows ``Sex`` and ``sex`` are the same folder, and one
    would overwrite the other; ``é`` written as one code point or as ``e``
    and an accent is one name to a file system that normalizes (macOS) and to
    a ZIP reader that does.
    """
    return unicodedata.normalize("NFC", key).casefold()


def require_distinct_element_keys(keys: Sequence[str], what: str) -> None:
    """Names side by side in one group must differ by more than letter case and Unicode form (:func:`folded_key`)."""
    seen: dict[str, str] = {}
    for key in keys:
        folded = folded_key(key)
        if folded in seen:
            first = seen[folded]
            if first == key:
                raise ArgumentError("argument-key-twice", f"{what} name {key!r} is used twice.")
            raise ArgumentError(
                "argument-key-case",
                f"{what} names {first!r} and {key!r} differ only in letter case or Unicode "
                "form. They become folders of one Zarr group, which macOS and Windows take "
                "for one folder, so rename one of them."
            )
        seen[folded] = key


def _require_frame(frame: object, what: str, *, rows: int, rows_of: str) -> pd.DataFrame:
    if not isinstance(frame, pd.DataFrame):
        raise ArgumentError("argument-frame", f"{what} must be a pandas DataFrame, got {type(frame).__name__}.")
    if len(frame) != rows:
        raise ArgumentError("argument-frame-rows", f"{what} has {len(frame):,} {_plural(len(frame), 'row', 'rows')}, but {rows_of} has {rows:,}.")
    columns = list(frame.columns)
    with _renames_named(columns, what):
        for column in columns:
            require_column_name(column, f"{what} column")
    if "_index" in columns:
        raise ArgumentError(
            "argument-frame-index-column",
            f"{what} column '_index' is reserved: AnnData stores the row names under "
            "that name. Rename the column."
        )
    with _renames_named(columns, what):
        require_distinct_element_keys(columns, f"{what} column")
    return frame


# =============================================================================
# Numbers
# =============================================================================


def _require_real(array: np.ndarray, label: str) -> None:
    if array.dtype.kind not in {"b", "i", "u", "f"}:
        raise ArgumentError("argument-not-numbers", f"{label} must hold real numbers, got dtype {array.dtype}.")


#: Rows of a per-cell array checked at a time when some are not placed, so
#: the check's temporaries stay a slab, never a copy of the whole array.
_PLACED_CHECK_ROWS = 1 << 20


def _require_placed_float32(values: np.ndarray, label: str) -> None:
    """Each cell (row) placed -- finite in every column and within the float32
    range -- or not placed: a row holding NaN or an infinity is a cell the
    array has no value for (an embedding computed on some of the cells, a
    modality that did not measure the cell), stored as given and not drawn
    by the viewer in that embedding. At least one cell is placed.

    Decided from the smallest and largest value alone where every one is
    finite (a NaN makes both NaN, an infinity is one of them), so nothing is
    allocated beside the values; otherwise the rows are checked a slab at a
    time.
    """
    if values.size == 0 or values.dtype.kind == "b":
        return
    low, high = float(values.min()), float(values.max())
    if np.isfinite(low) and np.isfinite(high) and max(-low, high) <= FLOAT32_MAX:
        return
    placed = 0
    beyond = False
    for start in range(0, values.shape[0], _PLACED_CHECK_ROWS):
        rows = values[start : start + _PLACED_CHECK_ROWS]
        finite = np.isfinite(rows).all(axis=1)
        placed += int(finite.sum())
        kept = rows[finite]
        beyond = beyond or (kept.size > 0 and max(-float(kept.min()), float(kept.max())) > FLOAT32_MAX)
    if placed == 0:
        raise ArgumentError(
            "argument-no-cell-placed",
            f"{label}: no cell has a value in every column (NaN or infinite). A cell whose row "
            "holds NaN is a cell the array has no value for; at least one cell needs finite values. "
            "Leave the array out, or fill its missing values."
        )
    if beyond:
        # Counted over the placed cells only: their values are the defect.
        only_placed = np.where(np.isfinite(values).all(axis=1)[:, None], values, 0)
        raise ArgumentError(
            "argument-not-finite",
            f"{label} must hold numbers within the float32 range. "
            + describe_non_finite(only_placed, label)
        )


def cell_matrix(values: object, label: str) -> np.ndarray:
    """One per-cell array of real numbers as float32, two-dimensional.

    A plain ``(n_cells,)`` vector is one column, and an axis of one entry after
    the second is dropped (:func:`columns_shape`). Sparse input is densified.
    A row holding NaN or an infinity is a cell the array does not place
    (:func:`_require_placed_float32`); it is kept as given.
    """
    if values is None:
        raise ArgumentError("argument-no-values", f"{label} has no values.")
    if sparse.issparse(values):
        values = cast(Any, values).toarray()
    array = np.asarray(values)
    _require_real(array, label)
    array = array.reshape(columns_shape(array.shape))
    if array.ndim == 1:
        array = array.reshape(-1, 1)
    if array.ndim != 2:
        raise ArgumentError("argument-matrix-shape", f"{label} must be a 2-D array or a vector, got shape {array.shape}.")
    _require_placed_float32(array, label)
    with np.errstate(over="ignore", invalid="ignore"):
        return np.ascontiguousarray(array, dtype=np.float32)


# =============================================================================
# The cells
# =============================================================================


@dataclass(frozen=True)
class Cells:
    """A dataset's cell count and the component it was taken from, named in
    a refusal as the subject of "has" (``obs``, ``embedding 'X_umap'``)."""

    count: int
    source: str


#: What a refusal adds when a component's rows are not the cells.
_ROWS_HINT = {
    "gene_expression": " gene_expression is cells x genes; transpose a genes x cells matrix first.",
}


def cells_of(counts: Sequence[Cells | None]) -> Cells:
    """The dataset's cells: the first count given (the embeddings', obs's,
    gene_expression's, then the data's), every other one the same.

    A dataset needs no embedding, so the cells come from whichever component
    names them; one that disagrees is refused, naming both.
    """
    given = [count for count in counts if count is not None]
    if not given:
        raise ArgumentError("argument-cells-missing", "prepare() needs the cells: data=, obs=, gene_expression= or embeddings=.")
    first = given[0]
    for other in given[1:]:
        if other.count != first.count:
            raise ArgumentError(
                "argument-cells-count",
                f"{other.source} has {other.count:,} {plural(other.count, 'row')}, but {first.source} "
                f"has {first.count:,}.{_ROWS_HINT.get(other.source, '')}"
            )
    if first.count < 1:
        raise ArgumentError("argument-cells-none", f"A dataset needs at least one cell, and {first.source} has none.")
    return first


def frame_cells(frame: object, what: str) -> Cells | None:
    """The cells a data frame component (``obs``) names: one a row; None when not given."""
    if frame is None:
        return None
    if not isinstance(frame, pd.DataFrame):
        raise ArgumentError("argument-frame", f"{what} must be a pandas DataFrame, got {type(frame).__name__}.")
    return Cells(len(frame), what)


# =============================================================================
# obsm: the embeddings and the vector fields
# =============================================================================


def positional_column_names(names: Sequence[Any] | None) -> bool:
    """Whether column names say only each column's place: one text followed
    by 1..k or by 0..k-1 (``PC1, PC2``; ``UMAP_1, UMAP_2``; ``DC0, DC1``;
    ``0, 1``), or none at all. Other names are a table's (a fate table:
    ``Alpha, Beta``). The web app's reader of R objects
    (``positionalColumnNames``) and cellucid-r (``.positional_column_names``)
    hold the same rule; the shared ``reduced-dim-names.json`` holds its
    cases."""
    if names is None or len(names) == 0:
        return True
    texts = [str(name) for name in names]
    prefix = re.sub(r"[0-9]+\Z", "", texts[0])
    return any(all(text == f"{prefix}{at + first}" for at, text in enumerate(texts)) for first in (1, 0))


def _table_columns(frame: pd.DataFrame, key: str, *, held: bool) -> tuple[str, ...] | None:
    """A table's column names when ``frame`` (an embedding given as a data
    frame) is a table: the object holds one under its key (``held``), or its
    names say more than each column's place; None for an embedding like an
    array. Each name becomes an element of the store, checked as one."""
    columns = [str(column) for column in frame.columns]
    if not held and positional_column_names(columns):
        return None
    for column in columns:
        require_column_name(column, f"Embedding {key!r} column")
        if column == "_index":
            raise ArgumentError("argument-frame-index-column", f"Embedding {key!r} has a column named '_index', the name of a data frame's index.")
    require_distinct_element_keys(columns, f"Embedding {key!r} column")
    return tuple(columns)


def resolve_embeddings(embeddings: object, held: Collection[str] = ()) -> tuple[dict[str, np.ndarray], Cells | None, dict[str, tuple[str, ...]]]:
    """Every embedding becomes ``obsm[key]``, whole: every column, as given.

    The viewer picks the columns it plots and normalizes them itself. None or
    ``{}`` is no embedding: the viewer opens the dataset with nothing drawn
    and computes one on request. A data frame of numbers is a **table** when
    the object it is of holds one under its key (``held``: its record of
    computed results says so, :func:`._data.computed_tables`) or its column
    names are a table's, not only each column's place
    (:func:`positional_column_names`): it is written as an ``obsm`` data
    frame of those columns, each a field of the cells (``<key>[<name>]``),
    and is never an embedding the file opens on, its latent space or the
    embedding of a vector field. Returns the arrays by
    key (a table's as the array of its columns), their cell count (None with
    no embedding), and each table's column names by key.
    """
    if embeddings is None:
        return {}, None, {}
    if isinstance(embeddings, str | bytes) or not isinstance(embeddings, Mapping):
        raise ArgumentError(
            "argument-embeddings",
            "embeddings must map each obsm key to an array, for example "
            "embeddings={'X_umap': adata.obsm['X_umap']}."
        )
    if not embeddings:
        return {}, None, {}
    keys = list(embeddings)
    for key in keys:
        require_element_key(key, "Embedding")
    require_distinct_element_keys(keys, "Embedding")
    matrices: dict[str, np.ndarray] = {}
    tables: dict[str, tuple[str, ...]] = {}
    n_cells: int | None = None
    first = ""
    for key in keys:
        given = embeddings[key]
        matrix = cell_matrix(given, f"Embedding {key!r}")
        if matrix.shape[1] < 1:
            raise ArgumentError("argument-embedding-columns", f"Embedding {key!r} has no columns.")
        if n_cells is None:
            n_cells, first = int(matrix.shape[0]), key
        elif matrix.shape[0] != n_cells:
            raise ArgumentError(
                "argument-embedding-rows",
                f"All embeddings must have one row per cell: {first!r} has {n_cells:,} {plural(n_cells, 'row')} "
                f"and {key!r} has {matrix.shape[0]:,}."
            )
        matrices[key] = matrix
        columns = _table_columns(given, key, held=key in held) if isinstance(given, pd.DataFrame) else None
        if columns is not None:
            tables[key] = columns
    assert n_cells is not None
    return matrices, Cells(n_cells, f"embedding {first!r}"), tables


def resolve_vector_fields(
    vector_fields: object,
    matrices: Mapping[str, np.ndarray],
    n_cells: int,
) -> tuple[dict[str, np.ndarray], list[str]]:
    """Each vector field becomes ``obsm['<field>_<basis>']``, scVelo's name for it.

    A field bound to the embedding ``X_<basis>`` is stored as
    ``obsm['<field>_<basis>']`` (``velocity`` on ``X_umap`` is
    ``velocity_umap``, on ``X_branches`` ``velocity_branches``), which the
    viewer draws as the field ``<field>`` over that embedding: the vector-field
    key rule (:func:`cellucid.data_mapping.parse_vector_field_key`). Each array
    has one column per column of its embedding. Returns the arrays by obsm key,
    and the field names.
    """
    if vector_fields is None:
        return {}, []
    if isinstance(vector_fields, str | bytes) or not isinstance(vector_fields, Mapping):
        raise ArgumentError(
            "argument-vector-fields",
            "vector_fields must map each field to a mapping of embeddings to arrays, "
            "for example vector_fields={'velocity': {'X_umap': velocity_umap}}."
        )
    arrays: dict[str, np.ndarray] = {}
    named: dict[str, tuple[str, str]] = {}
    for field, bindings in vector_fields.items():
        if not isinstance(field, str) or not field:
            raise ArgumentError("argument-vector-field-name", f"Vector field names must be non-empty strings; got {field!r}.")
        if isinstance(bindings, str | bytes) or not isinstance(bindings, Mapping) or not bindings:
            raise ArgumentError(
                "argument-vector-field-embeddings",
                f"Vector field {field!r} must map embeddings to arrays, for example "
                f"{{{field!r}: {{'X_umap': vectors}}}}."
            )
        for embedding, values in bindings.items():
            label = f"Vector field {field!r} on embedding {embedding!r}"
            if embedding not in matrices:
                raise ArgumentError(
                    "argument-embedding-unknown",
                    f"{label}: {embedding!r} is not one of the embeddings: {list(matrices)}."
                )
            if not embedding.startswith(EMBEDDING_KEY_PREFIX) or embedding == EMBEDDING_KEY_PREFIX:
                raise ArgumentError(
                    "argument-vector-field-basis",
                    f"{label}: the viewer binds a vector field to the embedding 'X_<basis>' "
                    f"it is named for ('velocity_umap' to 'X_umap'), so the embedding needs "
                    f"an 'X_<basis>' key. Rename {embedding!r}, for example to "
                    f"'X_{embedding}'."
                )
            array = cell_matrix(values, label)
            width = int(matrices[embedding].shape[1])
            if array.shape[1] != width:
                raise ArgumentError(
                    "argument-vector-field-width",
                    f"{label} has {array.shape[1]} {plural(array.shape[1], 'column')}, and {embedding!r} has {width}: "
                    "a vector field has one component per embedding column."
                )
            if array.shape[0] != n_cells:
                raise ArgumentError(
                    "argument-vector-field-rows",
                    f"{label} must have one row per cell ({n_cells:,}), got {array.shape[0]:,}."
                )
            basis = embedding[len(EMBEDDING_KEY_PREFIX) :]
            key = f"{field}_{basis}"
            if key in arrays:
                other_field, other_embedding = named[key]
                raise ArgumentError(
                    "argument-vector-field-key-twice",
                    f"{label} and vector field {other_field!r} on {other_embedding!r} would "
                    f"both be stored as obsm[{key!r}]. Rename one field."
                )
            require_element_key(key, "Vector field obsm key")
            arrays[key] = array
            named[key] = (field, embedding)
    collisions = {key.casefold() for key in arrays} & {key.casefold() for key in matrices}
    if collisions:
        raise ArgumentError(
            "argument-vector-field-key-embedding",
            f"A vector field would be stored as obsm[{sorted(collisions)[0]!r}], which is also "
            "the key of an embedding. Rename the field or the embedding."
        )
    obsm_keys = {*matrices, *arrays}
    for key, (field, embedding) in named.items():
        parsed = parse_vector_field_key(key, obsm_keys)
        if parsed is None or parsed.field != field or parsed.embedding_key != embedding:
            reads_as = (
                "an embedding: a key that starts with 'X_' is never a vector field"
                if parsed is None
                else f"the field {parsed.field!r} on {parsed.embedding_key!r}"
            )
            raise ArgumentError(
                "argument-vector-field-key-read",
                f"Vector field {field!r} on embedding {embedding!r} would be stored as "
                f"obsm[{key!r}], which the viewer reads as {reads_as}. Rename the field."
            )
    return arrays, list(vector_fields)


# =============================================================================
# obs and var columns
# =============================================================================


def _is_missing(value: object) -> bool:
    if value is None or value is pd.NA:
        return True
    return isinstance(value, float) and value != value


def _string_column(values: np.ndarray, label: str) -> Any:
    """Text: a categorical when a value repeats or is missing, else a string array.

    This is anndata's own ``strings_to_categoricals`` rule. Categories are in
    code-point order; a missing value is code -1.
    """
    # Vectorized: pandas finds the candidates, and the few it flags are held
    # to this module's own rule (None, pandas NA, a float NaN); one pass per
    # value in Python would be far slower
    # (measured: 09_cellucid_ready_anndata_specification.md).
    missing = np.asarray(pd.isna(values), dtype=bool)
    flagged = np.flatnonzero(missing)
    if flagged.size:
        missing[flagged] = [_is_missing(values[index]) for index in flagged]
    present = values[~missing]
    if present.size and pd.api.types.infer_dtype(present, skipna=False) != "string":
        value = next(item for item in present if not isinstance(item, str))
        raise ArgumentError(
            "argument-column-mixed",
            f"{label} mixes text with {type(value).__name__} values, which has no AnnData "
            "encoding. Convert it first, for example with .astype(str)."
        )
    distinct = set(present.tolist())
    if missing.any() or len(distinct) < len(present):
        labels = values.copy() if missing.any() else values
        if missing.any():
            labels[missing] = None
        return pd.Categorical(labels, categories=sorted(distinct), ordered=False)
    return np.asarray(values, dtype=object)


def _frame_column(series: pd.Series, label: str) -> Any:
    """How one data-frame column is written: :func:`stored_column`, with no infinity in it."""
    values = stored_column(series, label)
    if isinstance(values, np.ndarray) and values.dtype.kind == "f":
        infinite = np.flatnonzero(np.isinf(values))
        if infinite.size:
            raise ArgumentError(
                "argument-column-infinite",
                f"{label} holds {infinite.size:,} infinite "
                f"{_plural(int(infinite.size), 'value', 'values')} (first at row {int(infinite[0]):,}). "
                "A color scale has no position for an infinity; replace it with NaN, which is "
                "stored as a missing value."
            )
    return values


def stored_column(series: pd.Series, label: str) -> Any:
    """How one data-frame column is stored, by anndata's own encodings: text as
    a categorical or a string array (:func:`_string_column`), a nullable
    column as the plain one it is when no value is missing. What ``prepare()``
    writes and what a server presents (:func:`._data.held_frame`)."""
    dtype = series.dtype
    if isinstance(dtype, pd.CategoricalDtype):
        categorical = pd.Categorical(series)
        kind = categorical.categories.dtype.kind
        if kind == "O" and not all(isinstance(value, str) for value in categorical.categories):
            raise ArgumentError(
                "argument-column-categories",
                f"{label} has categories that are not all text. Convert them first, for "
                "example with .cat.rename_categories(str)."
            )
        if kind not in {"O", "i", "u", "f", "b"}:
            raise ArgumentError("argument-column-categories", f"{label} has {categorical.categories.dtype} categories, which anndata cannot store.")
        if not isinstance(categorical.categories.dtype, np.dtype):
            plain = object if kind == "O" else cast(Any, categorical.categories.dtype).numpy_dtype
            return categorical.rename_categories(categorical.categories.to_numpy(dtype=plain))
        return categorical
    if isinstance(dtype, pd.BooleanDtype | pd.core.arrays.integer.IntegerDtype):
        array = series.array
        if not series.isna().any():
            return series.to_numpy(dtype=dtype.numpy_dtype)
        return array
    if isinstance(dtype, pd.core.arrays.floating.FloatingDtype):
        series = series.astype(dtype.numpy_dtype)
        dtype = series.dtype
    if isinstance(dtype, pd.StringDtype) or (isinstance(dtype, np.dtype) and dtype.kind == "O"):
        return _string_column(series.to_numpy(dtype=object), label)
    if _plain_numbers(dtype):
        return series.to_numpy()
    raise ArgumentError(
        "argument-column-type",
        f"{label} is a {dtype} column, which has no AnnData encoding Cellucid writes. Convert "
        "it first, for example with .astype(str) or .astype(float)."
    )


def _plain_numbers(dtype: Any) -> bool:
    """A numpy type of numbers or booleans a store holds (Zarr and the browser read none wider than 8 bytes)."""
    return isinstance(dtype, np.dtype) and dtype.kind in "biuf" and dtype.itemsize <= 8


def stored_as_it_is(dtype: Any) -> bool:
    """Whether :func:`stored_column` gives a column of this type back as it is."""
    return _plain_numbers(dtype) or isinstance(dtype, pd.CategoricalDtype) and isinstance(dtype.categories.dtype, np.dtype)


def _has_encoding(series: pd.Series) -> bool:
    """Whether :func:`stored_column` stores this column (an AnnData encoding
    Cellucid writes), decided from its type alone (and the values of an object
    column: text only)."""
    dtype = series.dtype
    if isinstance(dtype, pd.CategoricalDtype):
        kind = dtype.categories.dtype.kind
        return all(isinstance(value, str) for value in dtype.categories) if kind == "O" else kind in "iufb"
    if isinstance(
        dtype,
        pd.BooleanDtype | pd.core.arrays.integer.IntegerDtype | pd.core.arrays.floating.FloatingDtype | pd.StringDtype,
    ):
        return True
    if _plain_numbers(dtype):
        return True
    if isinstance(dtype, np.dtype) and dtype.kind == "O":
        return pd.api.types.infer_dtype(series, skipna=True) in ("string", "empty")
    return False


def storable_columns(frame: Any) -> tuple[Any, list[Any]]:
    """An object's data frame with the columns Cellucid stores, and the names
    of every other one (a date, a time span, text mixed with numbers): a
    column of an object given as ``data=``, or shown, is left out with a note
    (:func:`._data.storable_columns_noted`), as cellucid-r's
    ``.storable_columns()`` leaves it out; one given as ``obs=`` or ``var=`` is
    refused, saying how to convert it (:func:`_frame_column`)."""
    if not isinstance(frame, pd.DataFrame):
        return frame, []
    # By place: a name may be held twice, which is refused where the names are.
    storable = [_has_encoding(frame.iloc[:, at]) for at in range(frame.shape[1])]
    if all(storable):
        return frame, []
    return frame.loc[:, storable], [column for column, kept in zip(frame.columns, storable, strict=True) if not kept]


def _frame_columns(frame: pd.DataFrame, what: str) -> dict[str, Any]:
    return {
        str(column): _frame_column(frame[column], f"{what} column {column!r}")
        for column in frame.columns
    }


def names_rows(index: pd.Index) -> bool:
    """Whether a server presents this index as it is: text, or plain numbers (a table's own count of its rows)."""
    if isinstance(index, pd.MultiIndex):
        return False
    return _plain_numbers(index.dtype) or pd.api.types.infer_dtype(index, skipna=False) in ("string", "empty")


def _row_names(frame: pd.DataFrame, what: str) -> list[str] | None:
    """The frame's own row names, or None for pandas' default ``0 .. n-1`` index."""
    index = frame.index
    if isinstance(index, pd.RangeIndex) and index.start == 0 and index.step == 1:
        return None
    names: list[str] = index.tolist()
    for position, name in enumerate(names):
        if not isinstance(name, str) or not name:
            raise ArgumentError(
                "argument-row-names",
                f"{what} row names must be non-empty text; row {position:,} is {name!r}. "
                f"Convert them first, for example with {what}.index = {what}.index.astype(str)."
            )
    return names


def with_cell_names(obs: object, named: Mapping[str, object], n_cells: int) -> object:
    """``obs`` under the cell names every input agrees on, as cellucid-r's
    ``.resolve_cell_names()`` settles them.

    ``named`` are the other inputs with a row per cell, by what a refusal
    calls each. A data frame names its rows by its index. Where several inputs
    name them, they are the same names in the same order: another order means
    the rows are of different cells, and the file would give a cell another's
    values. Where ``obs`` names none, the first that does names the cells."""
    given = {source: names for source, value in {"obs": obs, **named}.items() if (names := axis_names(value)) is not None and len(names) == n_cells}
    if not given:
        return obs
    first, reference = next(iter(given.items()))
    require_same_cells(given)
    if first == "obs":
        return obs
    frame = pd.DataFrame(index=pd.RangeIndex(n_cells)) if obs is None else cast(pd.DataFrame, obs)
    return frame.set_axis(reference.map(str), axis=0)


def resolve_obs(obs: object, cells: Cells) -> tuple[np.ndarray, dict[str, Any]]:
    """The obs index (the cell names) and the stored obs columns.

    The cells are named by ``obs.index``, or ``"0"`` to ``"n - 1"`` (as
    anndata names them) when obs is absent or has pandas' default index.
    Repeated names are made unique as anndata's ``obs_names_make_unique``
    makes them, and a ``names-made-unique`` note says what changed.
    """
    n_cells = cells.count
    if obs is None:
        return np.asarray([str(i) for i in range(n_cells)], dtype=object), {}
    frame = _require_frame(obs, "obs", rows=n_cells, rows_of=cells.source)
    names = _row_names(frame, "obs")
    if names is None:
        names = [str(i) for i in range(n_cells)]
    unique = make_unique_names(names)
    if unique.renamed:
        say_note(names_made_unique_note("obs", unique.renamed, "Cell names"))
    return np.asarray(unique.names, dtype=object), _frame_columns(frame, "obs")


@dataclass(frozen=True)
class ObsColors:
    """The ``obs_colors`` component: Scanpy's colors of obs columns
    (``uns['<column>_colors']``), by column -- a MuData modality's own
    column as ``<modality>:<column>``, the name the viewer shows it by.

    ``explicit``: given as ``obs_colors=`` (each entry is checked, and one
    that cannot be written is refused) rather than held by ``data`` (an entry
    that cannot be written is left out, and a message says why).
    """

    colors: Mapping[str, Any]
    explicit: bool


def held_obs_colors(uns: Mapping[str, Any], columns: Sequence[Any], called: Sequence[Any] | None = None) -> dict[Any, Any]:
    """The colors ``uns`` holds for ``columns`` as it holds them, keyed by the
    name ``obs_colors=`` calls each by (``called``; the column's own when
    None): what ``data`` gives the ``obs_colors`` component."""
    names = columns if called is None else called
    return {name: uns[colors_key(str(column))] for column, name in zip(columns, names, strict=True) if colors_key(str(column)) in uns}


def require_obs_colors(value: object) -> ObsColors:
    """``obs_colors=`` as given: ``{column: [color, ...]}``, one color (text)
    a category; which columns and how many colors is checked when obs is."""
    if not isinstance(value, Mapping):
        raise ArgumentError(
            "argument-obs-colors",
            f"obs_colors must be a mapping of obs column to its colors, {{'cell_type': ['#1f77b4', ...]}}, "
            f"got {type(value).__name__}."
        )
    for key, colors in value.items():
        if not isinstance(key, str):
            raise ArgumentError("argument-obs-colors", f"obs_colors is keyed by obs column names (text), got {type(key).__name__} {key!r}.")
        if isinstance(colors, str) or text_colors(colors) is None:
            raise ArgumentError(
                "argument-obs-colors-list",
                f"obs_colors[{key!r}] must be a list of text colors, one a category in the column's "
                f"order (Scanpy's uns['{key}_colors']), got {type(colors).__name__}."
            )
    return ObsColors(colors=dict(value), explicit=True)


#: A color as the viewer reads one from a file (``utils/hex-color.js``):
#: ``#rgb``, ``#rrggbb`` or ``#rrggbbaa``, either case.
_HEX_COLOR = re.compile(r"#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})")


def written_obs_colors(
    component: ObsColors | None,
    root: Mapping[str, Any],
    modalities: Mapping[str, Mapping[str, Any]] | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, dict[str, np.ndarray]], list[Note]]:
    """The ``uns`` colors written: for the root's obs columns ``root`` and,
    in a MuData, each modality's own obs columns, ``{'<column>_colors':
    colors}`` for each column written as a categorical whose colors are
    Scanpy's form with at least one a category (Scanpy's own condition for
    using them), as held (a longer list is kept as it is: Scanpy colors with
    its first ones). Anything else of ``data``'s is left out, with a note
    saying why (the third value); of ``obs_colors=``, refused."""
    modalities = modalities or {}
    at_root: dict[str, np.ndarray] = {}
    of_modality: dict[str, dict[str, np.ndarray]] = {name: {} for name in modalities}
    left: list[Note] = []
    if component is None:
        return at_root, of_modality, left

    def refuse_or_say(
        key: str, column: str, where: str, code: NoteReason, reason: str
    ) -> None:
        if component.explicit:
            raise ArgumentError("argument-obs-colors-form", f"obs_colors[{key!r}]: {reason}")
        element = f"{where}uns['{column}_colors']"
        left.append(Note("obs_colors", code, (element,), f"{element} not written: {reason}"))

    for key, value in component.colors.items():
        name, separator, inner = key.partition(":")
        if separator and name in modalities and inner in modalities[name]:
            columns, column, where, out = modalities[name], inner, f"mdata.mod[{name!r}].", of_modality[name]
        elif key in root:
            columns, column, where, out = root, key, "", at_root
        else:
            if component.explicit:
                written = [*root, *(shown_name(column, name) for name, own in modalities.items() for column in own)]
                raise ArgumentError("argument-obs-colors-column", f"obs_colors names {key!r}, which is no obs column written: {written}.")
            continue
        values = columns[column]
        colors = text_colors(value)
        if colors is None:
            refuse_or_say(key, column, where, "colors-not-text", "the colors are not a list of text (Scanpy's form).")
            continue
        if not isinstance(values, pd.Categorical):
            refuse_or_say(
                key, column, where, "colors-not-categorical",
                f"{column!r} is not written as a categorical, and colors go with categories.",
            )
            continue
        count = len(values.categories)
        if len(colors) < count:
            refuse_or_say(key, column, where, "too-few-colors", (
                f"{len(colors):,} {plural(len(colors), 'color')} for the {count:,} "
                f"{plural(count, 'category', 'categories')} of {column!r}; Scanpy's form is one a category, in category order."
            ))
            continue
        # The viewer opens a column in its colors only when each category's
        # is hex (palettes.js scanpyCategoryPalette, as Scanpy writes them).
        unread = next((color for color in colors[:count] if not _HEX_COLOR.fullmatch(color)), None)
        if unread is not None:
            refuse_or_say(key, column, where, "color-not-hex", (
                f"{unread!r} is not a hex color (#rrggbb, #rgb or #rrggbbaa), and the viewer opens a column in "
                "its colors only when each category's is one, as Scanpy writes them (matplotlib.colors.to_hex "
                "converts a named color)."
            ))
            continue
        out[colors_key(column)] = np.asarray(colors, dtype=object)
    return at_root, of_modality, left


# =============================================================================
# X and var
# =============================================================================


def expression_dtype(values: np.ndarray) -> np.dtype:
    """The type an expression matrix's values are stored in: float32, or
    float64 for integer counts above 2^24 (what ``prepare()`` writes, and what
    a server presents for an object; :func:`stored_expression`)."""
    return stored_dtype(values)


def require_expression_values(values: np.ndarray, label: str) -> None:
    """Expression values ``prepare()`` stores: real, within the float32 range,
    or NaN: a value that is missing (a gene not measured in a cell), which the
    viewer draws neutral gray. An infinity is refused."""
    _require_real(values, label)
    if not within_float32(value_range(values)):
        raise ArgumentError(
            "argument-not-finite",
            f"{label} must hold numbers within the float32 range, or NaN where a value is missing. "
            + describe_non_finite(values, label, missing=True)
        )


def _is_backed_sparse(value: object) -> bool:
    """An AnnData opened with ``backed="r"``: its ``X`` is anndata's on-disk sparse dataset."""
    return type(value).__module__.startswith("anndata") and getattr(value, "format", None) in ("csr", "csc")


def _is_lazy(value: object) -> bool:
    """A dask array (anndata's lazily read ``X``): a dense one is computed
    where it is stored, a sparse one read block by block (:func:`resolve_expression`)."""
    return hasattr(value, "compute") and hasattr(value, "dask") and not sparse.issparse(value)


def resolve_expression(gene_expression: object, label: str = "gene_expression") -> Any:
    """X (or a layer, by its ``label``), cells by genes, checked: a sparse matrix as given (scipy, any format,
    a backed AnnData's on-disk matrix, or a dask array of sparse blocks), or a
    dense array.

    A dask array of sparse blocks (anndata's lazily read X) stays lazy: the
    layout decodes it block by block into a scratch folder, never whole in
    memory (:func:`cellucid._source_arrays.sparse_source`). A dense dask array
    is computed (a dense X is written from memory). A sparse matrix's values
    are checked as they are laid out (:func:`stored_expression`), by the rule
    of :func:`require_expression_values`; a dense one's here. Its rows are the cells
    (:func:`cells_of`).
    """
    if gene_expression is None:
        raise ArgumentError("argument-no-values", f"{label} has no values.")
    if _is_lazy(gene_expression) and not is_lazy_sparse(gene_expression):
        gene_expression = cast(Any, gene_expression).compute()
    if sparse.issparse(gene_expression) or _is_backed_sparse(gene_expression) or is_lazy_sparse(gene_expression):
        matrix: Any = gene_expression
        _require_real(np.empty(0, dtype=matrix.dtype), label)
        if len(matrix.shape) != 2:
            raise ArgumentError("argument-expression-shape", f"{label} must be a 2-D cells x genes matrix, got shape {matrix.shape}.")
    else:
        matrix = np.asarray(gene_expression)
        _require_real(matrix, label)
        if matrix.ndim != 2:
            raise ArgumentError("argument-expression-shape", f"{label} must be a 2-D cells x genes matrix, got shape {matrix.shape}.")
        require_expression_values(matrix, label)
    return matrix


def stored_expression(
    expression: Any,
    *,
    genes: np.ndarray | None,
    order: np.ndarray | None,
    new_row: np.ndarray | None,
    levels: np.ndarray | None,
    label: str = "gene_expression",
) -> tuple[GeneMajor | np.ndarray, dict[str, Any]]:
    """X as it is stored, from :func:`resolve_expression`'s matrix, and what is
    said of it: what its first cells, as given, add up to (:mod:`._cell_totals`).

    ``genes`` are the columns stored (:func:`resolve_genes`; None: every one),
    ``order``/``new_row`` the file's row order (``CellPriority.rows_moved``;
    None: rows as given), ``levels`` the prefix levels counted (None: none).
    A sparse matrix is laid out gene-major by the one layout pass
    (:class:`._gene_major.GeneMajorLayout`): canonical, its values float32, or
    float64 for integer counts above 2^24 -- decided on the genes stored, so a
    large count in a gene left out does not widen the genes kept -- with its
    prefix counts. A dense one keeps its layout, in that type. A compressed
    matrix read from a file is decoded once into a scratch folder, removed
    when the layout is done.
    """
    if isinstance(expression, np.ndarray):
        selected = expression if genes is None else expression[:, genes]
        dtype = stored_dtype(selected)
        placed = selected if order is None else selected[order]
        return placed.astype(dtype, copy=False), dense_cell_totals(selected[:TOTALED_CELLS].astype(dtype))
    scratch = Scratch()
    try:
        layout = GeneMajorLayout(
            sparse_source(expression, scratch),
            order=order,
            new_row=new_row,
            label=label,
            genes=genes,
            levels=levels,
        )
        return layout.run(), layout.cell_totals()
    finally:
        scratch.close()


#: The var column of what each gene was called before its names were made unique.
ORIGINAL_NAME_COLUMN = "cellucid_original_name"


def _original_names(names: Sequence[str], unique: Sequence[str], frame: pd.DataFrame) -> Sequence[str]:
    """What each gene is called by ``data``: ``names``, the var index; of an
    object ``prepare()`` wrote, the names it kept beside it
    (:data:`ORIGINAL_NAME_COLUMN`), while each index name is still that name,
    or that name before a number. A program that named the genes anew left a
    column that says nothing of them: it is dropped, with a warning."""
    if ORIGINAL_NAME_COLUMN not in frame.columns:
        return names
    kept: list[str] = frame[ORIGINAL_NAME_COLUMN].tolist()
    if all(
        isinstance(own, str) and own and re.fullmatch(rf"{re.escape(own)}(?:-[1-9][0-9]*)*", name)
        for own, name in zip(kept, unique, strict=True)
    ):
        return kept
    warnings.warn(
        f"var[{ORIGINAL_NAME_COLUMN!r}] is not written: the genes were named anew since it was, and it holds what "
        "each was called before prepare() made repeated names unique.",
        UserWarning,
        stacklevel=4,
    )
    return names


def resolve_genes(
    n_genes: int,
    var: object,
    var_gene_id_column: str | None,
    gene_identifiers: Sequence[str] | None,
    columns: pd.Index | None = None,
) -> tuple[np.ndarray | None, np.ndarray, dict[str, Any]]:
    """The genes of a matrix of ``n_genes`` columns: the columns stored
    (``gene_identifiers``' positions, in their order; None for every one),
    and the var index and columns. ``columns`` are the matrix's own gene names
    (a data frame's, or those of the object it is of), which name the genes where ``var`` does not and are
    ``var``'s in its order where it does. Where the index gives several genes one
    name, it is made unique and what each was called is kept beside it
    (:data:`ORIGINAL_NAME_COLUMN`): a reader that matches genes by name can
    tell a name of several genes from a gene's own."""
    if var is None:
        frame = pd.DataFrame(index=pd.RangeIndex(n_genes))
    else:
        frame = _require_frame(var, "var", rows=n_genes, rows_of="gene_expression (columns)")
    if var_gene_id_column is not None and (
        not isinstance(var_gene_id_column, str) or var_gene_id_column not in frame.columns
    ):
        raise ArgumentError(
            "argument-gene-column",
            f"var_gene_id_column names var[{var_gene_id_column!r}], which var does not have. "
            f"var holds: {[str(column) for column in frame.columns]}."
        )

    if columns is not None:
        own = axis_names(frame)
        at = None if own is None else first_difference(own, columns)
        if own is not None and at is not None:
            raise ArgumentError(
                "argument-gene-names-disagree",
                f"The row names of var and the genes of gene_expression disagree at gene {at:,} ({str(own[at])!r} and "
                f"{str(columns[at])!r}). var must describe the columns of gene_expression in their order."
            )
        if own is None:
            frame = frame.set_axis(columns.map(str), axis=0)
    names = _row_names(frame, "var")
    if names is None:
        if var_gene_id_column is None:
            raise ArgumentError(
                "argument-gene-names-missing",
                "The genes have no names: give var an index of gene identifiers, or pass "
                "var_gene_id_column naming the var column that holds them."
            )
        names = named_genes(frame, var_gene_id_column).names
    unique = make_unique_names(names)
    if unique.renamed:
        say_note(names_made_unique_note("var", unique.renamed, "Gene names"))
    originals = np.asarray(_original_names(unique.filled, unique.names, frame), dtype=object)
    frame = frame.drop(columns=[ORIGINAL_NAME_COLUMN], errors="ignore").set_axis(pd.Index(unique.names, dtype=object), axis=0)

    if gene_identifiers is not None:
        if isinstance(gene_identifiers, str | bytes) or not isinstance(gene_identifiers, Sequence):
            raise ArgumentError("argument-gene-identifiers", "gene_identifiers must be a sequence of gene names.")
        wanted = list(gene_identifiers)
        if not all(isinstance(name, str) and name for name in wanted):
            raise ArgumentError("argument-gene-identifiers", "gene_identifiers must hold non-empty strings.")
        if len(set(wanted)) != len(wanted):
            raise ArgumentError("argument-gene-identifiers-twice", "gene_identifiers must not contain duplicate identifiers.")
        shown = (
            unique.names
            if var_gene_id_column is None
            else named_genes(frame, var_gene_id_column).names
        )
        position = {name: index for index, name in enumerate(shown)}
        absent = [name for name in wanted if name not in position]
        if absent:
            more = f" and {len(absent) - 5:,} more" if len(absent) > 5 else ""
            raise ArgumentError(
                "argument-gene-identifiers-unknown",
                f"gene_identifiers contains identifiers not found in var: {absent[:5]}{more}. "
                "Identifiers are matched against the gene names the viewer shows "
                "(var_gene_id_column, or the var index), after repeated names were made unique."
            )
        positions = np.asarray([position[name] for name in wanted], dtype=np.int64)
        frame = frame.iloc[positions]
        originals = originals[positions]

    if var_gene_id_column is not None:
        # The column is stored as it is; the viewer fills its empty values
        # from the index and makes repeated names unique when it reads it, and
        # this says ahead of time what that will change.
        shown_names = named_genes(frame, var_gene_id_column)
        note = unique_names_note(
            filled_from_index=shown_names.filled_from_index,
            renamed=shown_names.renamed,
            source=var_gene_id_column,
        )
        if note is not None:
            say_note(Note(
                "var_gene_id_column", "names-changed-when-read", (f"var[{var_gene_id_column!r}]",),
                f"Gene names from var column {var_gene_id_column!r}: {note}",
            ))
    index = np.asarray(frame.index.tolist(), dtype=object)
    if (originals != index).any():
        frame = frame.assign(**{ORIGINAL_NAME_COLUMN: originals})
    return (None if gene_identifiers is None else positions), index, _frame_columns(frame, "var")


# =============================================================================
# obsp: the neighbor graph
# =============================================================================


def resolve_connectivities(connectivities: object, n_cells: int) -> sparse.csr_matrix:
    """``obsp['connectivities']``: a symmetric CSR float32 cells x cells matrix.

    Weights are finite and non-negative, and the matrix is exactly symmetric;
    a stored zero is not an edge and is dropped, and so is the diagonal: a
    self-loop is no edge anyone can draw (Seurat's ``FindNeighbors`` counts
    each cell among its own neighbors, so its ``<assay>_snn`` has 1 on the
    diagonal). The web app and cellucid-r apply the same rule. A directed
    graph (Seurat's ``<assay>_nn``, Scanpy's ``distances``) is refused: the
    viewer draws an undirected neighbor graph.
    """
    label = "connectivities"
    if sparse.issparse(connectivities):
        graph = sparse.csr_matrix(cast(Any, connectivities))
    else:
        array = np.asarray(connectivities)
        if array.ndim != 2:
            raise ArgumentError("argument-connectivities-shape", f"{label} must be a cells x cells matrix, got shape {array.shape}.")
        _require_real(array, label)
        graph = sparse.csr_matrix(array)
    _require_real(graph.data, label)
    if graph.shape != (n_cells, n_cells):
        raise ArgumentError(
            "argument-connectivities-shape",
            f"{label} must be {n_cells:,} x {n_cells:,} (one row and one column per cell), "
            f"got {graph.shape[0]:,} x {graph.shape[1]:,}."
        )
    graph = graph.astype(np.float64)
    graph.sum_duplicates()
    if not (np.isfinite(graph.data).all() and within_float32(value_range(graph.data))):
        raise ArgumentError(
            "argument-not-finite",
            "Connectivity weights must all be finite, within the float32 range. "
            + describe_non_finite(graph.data, label, positions=False)
        )
    if (graph.data < 0).any():
        raise ArgumentError("argument-connectivities-negative", "Connectivity weights must all be non-negative.")
    graph.setdiag(0)
    graph.eliminate_zeros()
    if (graph != graph.T).nnz:
        raise ArgumentError(
            "argument-connectivities-symmetric",
            "Connectivity matrix must be exactly symmetric: a directed neighbor graph (Seurat's "
            "'<assay>_nn', Scanpy's 'distances') is not one the viewer draws; pass a symmetric one "
            "(obsp['connectivities'], or Seurat's '<assay>_snn')."
        )
    graph = graph.astype(np.float32)
    graph.sort_indices()
    return graph


# =============================================================================
# uns['cellucid']
# =============================================================================


def _require_url(value: object, label: str) -> str:
    text = _require_display_text(value, label=label, allow_empty=False)
    parsed = urlparse(text)
    if parsed.scheme not in ("http", "https") or not parsed.netloc:
        raise ArgumentError("argument-url", f"{label} must be an absolute http(s) address; got {text!r}.")
    return text


def linked_text(
    text: object,
    url: object,
    *,
    text_label: str,
    url_label: str,
    text_key: str,
) -> dict[str, str] | None:
    """``{text_key: text, "url": url}``, or None when neither is given; a url needs its text."""
    if text is None:
        if url is not None:
            raise ArgumentError("argument-url-text", f"{text_label} is required whenever {url_label} is supplied.")
        return None
    linked = {text_key: _require_prose_text(text, label=text_label, allow_empty=False)}
    if url is not None:
        linked["url"] = _require_url(url, url_label)
    return linked
