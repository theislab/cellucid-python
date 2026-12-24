"""What Python's readers make of a file of the AnnData round-trip matrix.

The web repository's case table (``fixtures/anndata_round_trip.json``) names
the readers each written file is held to. Three of them are Python's, and
this module is each one, for this package's driver
(``test_anndata_round_trip.py``) and for the web app's cross-language driver,
which imports it from this checkout and calls:

- :func:`dump_path`: the canonical dump of a file or folder read with anndata
  (``.h5ad``, an AnnData Zarr folder or ``.zarr.zip``) or mudata (``.h5mu``, a
  MuData Zarr folder or ZIP), told apart by what it holds, not by its name;
- :func:`zarr_reads`: zarr-python opens the store and reads every array, with
  and without its consolidated metadata where it has some: the failures;
- :func:`scanpy_reads`: each element's scanpy calls (``consumers.scanpy`` of
  the structure table, ``computed_structures.json``) run on what anndata
  reads;
- :func:`draw_groupings`: scanpy's records that name a column's categories,
  read and drawn by scanpy on an object whose categories were renamed.

The dump is one row per element, ``{path, encoding, dtype, shape, digest}``,
sorted by path, made by the rules the web app's dump states (the header of
the web repository's ``tests/helpers/anndata-dump.mjs``) and cellucid-r's
(``tests/testthat/helper-round-trip-dump.R``) follows: the three readers'
dumps of one file are compared row for row, so a reader that misreads an
element shows. As cellucid-r's, the declarations (an element's encoding, the
type and shape of its arrays) are the file's own, read with h5py or
zarr-python, and the values are what anndata or mudata gives for the
element; a value read differently from what the file declares, or not read
at all, is a row whose digest is ``unreadable: <why>``, which equals no other
dump's.
"""

from __future__ import annotations

import hashlib
import re
import zipfile
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy.sparse as sp

_ANNDATA_SLOTS = ("X", "obs", "var", "layers", "obsm", "varm", "obsp", "varp", "uns")
_RAW_SLOTS = ("X", "var", "varm")
_MUDATA_SLOTS = ("obs", "obsm", "obsp", "obsmap", "uns")
_HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"


# =============================================================================
# Opening a file of the matrix
# =============================================================================


class _Node:
    """One node of a store as the file declares it, h5py's or zarr-python's alike: a group (its attributes and
    children) or an array (its attributes, type and shape)."""

    def __init__(self, raw: Any) -> None:
        self.raw = raw
        self.is_group = not hasattr(raw, "dtype")

    @property
    def attrs(self) -> dict[str, Any]:
        return {key: _attribute(value) for key, value in self.raw.attrs.items()}

    def names(self) -> list[str]:
        return list(self.raw.keys()) if self.is_group else []

    def get(self, key: str) -> _Node | None:
        if not self.is_group or key not in self.raw:
            return None
        return _Node(self.raw[key])

    @property
    def dtype(self) -> np.dtype[Any]:
        dtype: np.dtype[Any] = np.dtype(self.raw.dtype)
        return dtype

    @property
    def shape(self) -> list[int]:
        return [int(size) for size in self.raw.shape]


def _attribute(value: Any) -> Any:
    """An attribute as JSON would hold it: h5py's arrays of text (a frame's ``column-order``) as lists of text."""
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.ndarray):
        return [_attribute(item) for item in value.tolist()]
    if isinstance(value, np.generic):
        return value.item()
    return value


def _zip_root(where: Path) -> tuple[Any, str]:
    """A ``.zip`` of a Zarr store, opened read-only, and the path of its root group in it: the archive's top, or its one
    folder (an archive made of a folder ``x.zarr`` holds ``x.zarr/...``)."""
    import zarr

    names = zipfile.ZipFile(where).namelist()
    markers = (".zgroup", ".zmetadata", "zarr.json")
    root = "" if any(name in markers for name in names) else names[0].split("/")[0]
    return zarr.storage.ZipStore(where, mode="r"), root


def _is_hdf5(where: Path) -> bool:
    import h5py

    return where.is_file() and h5py.is_hdf5(where)


class _Opened:
    """A file of the matrix opened twice: its declarations (h5py or zarr-python) and its values (anndata or mudata)."""

    def __init__(self, where: str | Path) -> None:
        import zarr

        self.where = Path(where)
        self._close: list[Callable[[], None]] = []
        if _is_hdf5(self.where):
            import h5py

            handle = h5py.File(self.where, "r")
            self._close.append(handle.close)
            self.root = _Node(handle)
            self.kind = "hdf5"
            self._store: Any = None
        else:
            if self.where.is_dir():
                store, at = zarr.storage.LocalStore(self.where, read_only=True), ""
            elif zipfile.is_zipfile(self.where):
                store, at = _zip_root(self.where)
                self._close.append(store.close)
            else:
                raise ValueError(f"{self.where} is neither an HDF5 file nor a Zarr store (a folder or a .zip of one).")
            self.root = _Node(zarr.open_group(store, mode="r", path=at or None))
            self.kind = "zarr"
            # Where mudata finds the store's root: the store, or the folder of it an archive holds.
            self._store = store if not at else zarr.storage.StorePath(store, at)
        self.mudata = self.root.attrs.get("encoding-type") == "MuData" or self.root.get("mod") is not None

    def read(self) -> Any:
        """The AnnData or MuData the file holds, as anndata or mudata reads it."""
        import anndata as ad

        if self.mudata:
            import mudata as md

            return md.read_h5mu(self.where) if self.kind == "hdf5" else md.read_zarr(self._store)
        return ad.read_h5ad(self.where) if self.kind == "hdf5" else ad.read_zarr(self.root.raw)

    def close(self) -> None:
        for close in reversed(self._close):
            close()


def read_path(where: str | Path) -> Any:
    """The AnnData or MuData a file or folder of the matrix holds (``.h5ad``, ``.h5mu``, a Zarr folder or ``.zip``),
    read by anndata or mudata, told apart by its content."""
    opened = _Opened(where)
    try:
        return opened.read()
    finally:
        opened.close()


# =============================================================================
# The canonical dump
# =============================================================================


def _sha256(data: bytes) -> bytes:
    return hashlib.sha256(data).digest()


def _dtype_name(dtype: np.dtype[Any]) -> str:
    """numpy's name of an array's values as a dump names it: ``str`` for text, ``bool``, float16 read widened as
    ``float32``; a record array's ``record[<field>:<dtype>,...]``."""
    if dtype.names is not None:
        fields: Any = dtype.fields or {}
        return "record[" + ",".join(f"{name}:{_dtype_name(fields[name][0])}" for name in dtype.names) + "]"
    if dtype.kind in "OSUT":
        return "str"
    if dtype.kind == "b":
        return "bool"
    if dtype == np.float16:
        return "float32"
    return dtype.name


def _text(item: Any) -> str:
    if item is None or item is pd.NA:
        return ""
    if isinstance(item, bytes):
        return item.decode("utf-8")
    return str(item)


def _number_bytes(values: Any, dtype: str) -> bytes:
    """Numbers as the canonical bytes of ``dtype``: little-endian, row-major, each NaN the one quiet NaN; booleans one
    byte each."""
    array = np.asarray(values)
    if dtype == "bool":
        return array.astype(bool).astype(np.uint8).tobytes(order="C")
    typed = np.array(array, dtype=np.dtype(dtype).newbyteorder("<"), order="C", copy=True)
    if typed.dtype.kind == "f":
        typed[np.isnan(typed)] = np.nan
    return typed.tobytes(order="C")


def _array_digest(values: Any, dtype: str) -> bytes:
    if dtype == "str":
        items = values.ravel().tolist() if isinstance(values, np.ndarray) else list(values)
        return _sha256("\0".join(_text(item) for item in items).encode("utf-8"))
    return _sha256(_number_bytes(values, dtype))


def _parts(*digests: bytes) -> bytes:
    return _sha256(b"".join(digests))


def _row(encoding: str, dtype: str | None, shape: list[int] | None, digest: bytes | str) -> dict[str, Any]:
    return {"encoding": encoding, "dtype": dtype, "shape": shape, "digest": digest.hex() if isinstance(digest, bytes) else digest}


class _Unreadable(Exception):
    """An element whose value anndata gives otherwise than the file declares it, or not at all."""


def _plain(value: Any) -> np.ndarray:
    """A value anndata gives for an array element as a numpy array (a pandas array or index's values)."""
    if isinstance(value, pd.Series | pd.Index):
        value = value.array
    if isinstance(value, pd.api.extensions.ExtensionArray):
        return np.asarray(value.to_numpy())
    if sp.issparse(value):
        raise _Unreadable(f"read as a {value.format} matrix, where the file holds a dense array")
    return np.asarray(value)


def _sparse_row(node: _Node, value: Any, encoding: str) -> dict[str, Any]:
    """CSR with each row's columns ascending, whatever the stored format: ``indptr`` int64, ``indices`` int64, ``data``
    in its type; an entry stored twice kept twice, in its stored order."""
    if not sp.issparse(value):
        raise _Unreadable(f"read as {type(value).__name__}, where the file holds a {encoding}")
    data_node = node.get("data")
    dtype = _dtype_name(data_node.dtype) if data_node is not None else _dtype_name(value.data.dtype)
    shape = [int(size) for size in node.attrs.get("shape", value.shape)]
    rows = value.shape[0]
    lines = np.repeat(np.arange(len(value.indptr) - 1), np.diff(value.indptr))
    other = np.asarray(value.indices, dtype=np.int64)
    row_of, column_of = (lines, other) if value.format == "csr" else (other, lines)
    order = np.lexsort((column_of, row_of))
    counts = np.zeros(rows + 1, dtype=np.int64)
    np.add.at(counts, np.asarray(row_of, dtype=np.int64) + 1, 1)
    digest = _parts(
        _sha256(np.cumsum(counts).astype("<i8").tobytes()),
        _sha256(np.asarray(column_of, dtype=np.int64)[order].astype("<i8").tobytes()),
        _sha256(_number_bytes(np.asarray(value.data)[order], dtype)),
    )
    return _row(encoding, dtype, shape, digest)


def _categorical(value: Any) -> pd.Categorical:
    if isinstance(value, pd.Series | pd.Index):
        value = value.array
    if not isinstance(value, pd.Categorical):
        raise _Unreadable(f"read as {type(value).__name__}, where the file holds a categorical")
    return value


def _categorical_row(node: _Node, value: Any) -> dict[str, Any]:
    column = _categorical(value)
    categories_node = node.get("categories")
    dtype = _dtype_name(categories_node.dtype) if categories_node is not None else "str"
    digest = _parts(
        _array_digest(np.asarray(column.categories), dtype),
        _sha256(np.asarray(column.codes, dtype="<i4").tobytes()),
        _sha256(bytes([1 if column.ordered else 0])),
    )
    return _row("categorical", dtype, [len(column)], digest)


def _nullable_row(node: _Node, value: Any, encoding: str) -> dict[str, Any]:
    """The values (a masked item as 0, or as the empty text) then the mask."""
    if isinstance(value, pd.Series | pd.Index):
        value = value.array
    if not isinstance(value, pd.api.extensions.ExtensionArray):
        raise _Unreadable(f"read as {type(value).__name__}, where the file holds a {encoding}")
    mask = np.asarray(value.isna(), dtype=bool)
    if encoding == "nullable-string-array":
        dtype = "str"
        values: Any = ["" if missing else item for item, missing in zip(value.tolist(), mask, strict=True)]
    else:
        values_node = node.get("values")
        dtype = "bool" if encoding == "nullable-boolean" else _dtype_name(values_node.dtype) if values_node is not None else "int64"
        values = value.to_numpy(dtype="bool" if dtype == "bool" else dtype, na_value=False if dtype == "bool" else 0)
    return _row(encoding, dtype, [len(value)], _parts(_array_digest(values, dtype), _sha256(_number_bytes(mask, "bool"))))


def _frame_parts(node: _Node) -> tuple[str, list[str]]:
    attrs = node.attrs
    index = str(attrs["_index"]) if isinstance(attrs.get("_index"), str) else "_index"
    order = attrs.get("column-order")
    return index, [str(column) for column in order] if isinstance(order, list) else []


def _dataframe_row(node: _Node, value: Any) -> dict[str, Any]:
    if not isinstance(value, pd.DataFrame):
        raise _Unreadable(f"read as {type(value).__name__}, where the file holds a dataframe")
    _, order = _frame_parts(node)
    digests = [_array_digest([_text(name) for name in value.index], "str")]
    for column in order:
        child = node.get(column)
        if child is None or column not in value.columns:
            raise _Unreadable(f"its column {column} is not read")
        digests += [_sha256(column.encode("utf-8")), bytes.fromhex(element_row(child, value[column])["digest"])]
    return _row("dataframe", None, [len(value.index), len(order)], _parts(*digests))


def _dict_line(key: str, child: dict[str, Any]) -> str:
    shape = "" if child["shape"] is None else ",".join(str(size) for size in child["shape"])
    return "\0".join([key, child["encoding"], child["dtype"] or "", shape, child["digest"]])


def _dict_row(node: _Node, value: Any) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise _Unreadable(f"read as {type(value).__name__}, where the file holds a mapping")
    lines = []
    for key in sorted(node.names()):
        child = node.get(key)
        assert child is not None
        lines.append(_dict_line(key, element_row(child, value[key]) if key in value else _unread(child, f"{key} is not read")))
    return _row("dict", None, None, _sha256("\n".join(lines).encode("utf-8")))


def _record_array_row(node: _Node, value: Any, encoding: str) -> dict[str, Any]:
    """A record array (numpy's structured array, as scanpy keeps a Marker genes result's ``names``): each field's digest
    in field order, a field's values row-major."""
    array = np.asarray(value)
    fields: Any = node.dtype.fields or {}
    if array.dtype.names is None or list(array.dtype.names) != list(node.dtype.names or ()):
        raise _Unreadable(f"read with fields {array.dtype.names}, where the file holds {node.dtype.names}")
    named, digests = [], []
    for name in node.dtype.names or ():
        dtype = _dtype_name(fields[name][0])
        named.append(f"{name}:{dtype}")
        digests.append(_array_digest(np.asarray(array[name]).ravel(), dtype))
    return _row(encoding, "record[" + ",".join(named) + "]", node.shape, _parts(*digests))


def _array_row(node: _Node, value: Any, encoding: str) -> dict[str, Any]:
    if node.dtype.names is not None:
        return _record_array_row(node, value, encoding)
    dtype = _dtype_name(node.dtype)
    if value is None:
        raise _Unreadable("read as nothing")
    items = np.asarray([value], dtype=object) if isinstance(value, str | bytes) else _plain(value)
    if dtype != "str" and items.dtype.kind in "OSUT":
        raise _Unreadable(f"read as text, where the file holds {dtype}")
    return _row(encoding, dtype, node.shape, _array_digest(items, dtype))


def _unread(node: _Node, why: str) -> dict[str, Any]:
    """The row of an element anndata does not give as the file declares it: its declarations, an unreadable digest."""
    encoding = str(node.attrs.get("encoding-type") or ("dict" if node.is_group else "array"))
    if node.is_group:
        dtype, shape = None, None
    else:
        dtype, shape = _dtype_name(node.dtype), node.shape
    return _row(encoding, dtype, shape, f"unreadable: {why}")


def element_row(node: _Node, value: Any) -> dict[str, Any]:
    """The row of one element (its path left to the caller): the file's declarations of ``node``, the digest of
    ``value``, what anndata or mudata gives for it."""
    try:
        if not node.is_group:
            default = "string-array" if _dtype_name(node.dtype) == "str" else "array"
            encoding = str(node.attrs.get("encoding-type") or default)
            if encoding == "null":
                return _row("null", None, [], _sha256(b""))
            return _array_row(node, value, encoding)
        encoding = str(node.attrs.get("encoding-type") or "dict")
        if encoding in ("csr_matrix", "csc_matrix"):
            return _sparse_row(node, value, encoding)
        if encoding == "categorical":
            return _categorical_row(node, value)
        if encoding.startswith("nullable-"):
            return _nullable_row(node, value, encoding)
        if encoding == "dataframe":
            return _dataframe_row(node, value)
        return _dict_row(node, value)
    except _Unreadable as error:
        return _unread(node, str(error))
    except Exception as error:  # noqa: BLE001 - a value no rule reads is the element's row, not the whole dump's end
        return _unread(node, f"{type(error).__name__}: {error}")


def _frame_value(frame: Any, column: str) -> Any:
    return frame[column] if column in frame.columns else _Missing


class _Missing:
    """The value of an element the object read holds none of."""


def _annotated_rows(
    node: _Node, data: Any, prefix: str, slots: tuple[str, ...],
    skip: Callable[[str, str], bool] = lambda slot, column: False,
    bookkeeping: Callable[[str, str, _Node], bool] = lambda slot, key, node: False,
) -> Iterator[dict[str, Any]]:
    """The rows of one AnnData-like group (the root, a modality, raw, a MuData's own axes) under ``prefix``: each
    element of its slots, ``data`` the object anndata or mudata read of it."""

    def row(path: str, child: _Node, value: Any) -> dict[str, Any]:
        made = _unread(child, "not read") if value is _Missing else element_row(child, value)
        return {"path": f"{prefix}{path}", **made}

    for slot in slots:
        child = node.get(slot)
        if child is None:
            continue
        if slot == "X":
            yield row("X", child, getattr(data, "X", _Missing))
        elif slot in ("obs", "var"):
            index, order = _frame_parts(child)
            frame = getattr(data, slot)
            names = child.get(index)
            if names is not None:
                yield row(f"{slot}_names", names, frame.index)
            for column in order:
                at = child.get(column)
                if at is not None and not skip(slot, column):
                    yield row(f"{slot}/{column}", at, _frame_value(frame, column))
        else:
            held = getattr(data, slot, None)
            for key in child.names():
                at = child.get(key)
                assert at is not None
                if bookkeeping(slot, key, at):
                    continue
                yield row(f"{slot}/{key}", at, held[key] if held is not None and key in held else _Missing)


def _dump_opened(opened: _Opened, data: Any) -> list[dict[str, Any]]:
    root = opened.root
    rows: list[dict[str, Any]] = []
    if opened.mudata:
        mods = root.get("mod")
        names = mods.names() if mods is not None else []

        def placed(slot: str, column: str) -> bool:
            # A modality's column placed on the MuData's cells is the modality's row, not the MuData's.
            return slot == "obs" and any(column.startswith(f"{name}:") for name in names)

        def measured(slot: str, key: str, node: _Node) -> bool:
            # mudata's mask of the cells a modality measured (obsm['<modality>'], booleans) is no element of the
            # MuData's own: the web app shows it as the modality's column `<modality>:measured`.
            return slot == "obsm" and key in names and not node.is_group and node.dtype.kind == "b"

        rows += _annotated_rows(root, data, "", _MUDATA_SLOTS, placed, measured)
        for name in names:
            modality = mods.get(name) if mods is not None else None
            assert modality is not None
            rows += _annotated_rows(modality, data.mod[name], f"{name}:", _ANNDATA_SLOTS)
    else:
        rows += _annotated_rows(root, data, "", _ANNDATA_SLOTS)
        raw = root.get("raw")
        if raw is not None and raw.is_group:
            rows += _annotated_rows(raw, data.raw if data.raw is not None else _NoRaw(), "raw/", _RAW_SLOTS)
    return sorted(rows, key=lambda each: each["path"])


class _NoRaw:
    """The raw of an object anndata read none of: every element not read."""

    X = _Missing
    var = pd.DataFrame()
    varm: dict[str, Any] = {}


def dump_path(where: str | Path) -> list[dict[str, Any]]:
    """The canonical dump of the AnnData or MuData at ``where`` (``.h5ad``, ``.h5mu``, a Zarr folder or ``.zip``):
    ``[{path, encoding, dtype, shape, digest}]`` sorted by path, the values as anndata or mudata reads them."""
    opened = _Opened(where)
    try:
        return _dump_opened(opened, opened.read())
    finally:
        opened.close()


# =============================================================================
# zarr-python's reading
# =============================================================================


def _consolidated(group: Any) -> bool:
    """Whether a Zarr store's root holds consolidated metadata (``.zmetadata``, or ``consolidated_metadata`` in its
    ``zarr.json``)."""
    return getattr(getattr(group, "metadata", None), "consolidated_metadata", None) is not None


def zarr_reads(where: str | Path) -> list[str]:
    """zarr-python opens the Zarr store at ``where`` (a folder or a ``.zip``) and reads every array of it, with its
    consolidated metadata and without, where it has some; the members each reading sees must be the same. Answers
    each failure, as a sentence; none when every array reads."""
    import zarr

    where = Path(where)
    if _is_hdf5(where) or not (where.is_dir() or zipfile.is_zipfile(where)):
        return [f"{where.name} is not a Zarr store"]
    failures: list[str] = []
    store, at = (zarr.storage.LocalStore(where, read_only=True), "") if where.is_dir() else _zip_root(where)
    try:
        listed = zarr.open_group(store, mode="r", path=at or None, use_consolidated=False)
        readings = [("as listed", listed)]
        if _consolidated(zarr.open_group(store, mode="r", path=at or None)):
            readings.append(("by its consolidated metadata", zarr.open_group(store, mode="r", path=at or None, use_consolidated=True)))
        seen: dict[str, set[str]] = {}
        for how, group in readings:
            members = dict(group.members(max_depth=None))
            seen[how] = set(members)
            for name, member in sorted(members.items()):
                if isinstance(member, zarr.Array):
                    try:
                        member[...]
                    except Exception as error:  # noqa: BLE001 - every array's failure is reported, not the first
                        failures.append(f"{name} ({how}): {type(error).__name__}: {error}")
        if len(seen) == 2:
            for name in sorted(seen["as listed"] ^ seen["by its consolidated metadata"]):
                held = "the store holds it" if name in seen["as listed"] else "the store holds none"
                failures.append(f"{name}: its consolidated metadata {'lists' if name in seen['by its consolidated metadata'] else 'misses'} it, and {held}")
    except Exception as error:  # noqa: BLE001 - a store zarr-python cannot open is the one failure
        failures.append(f"{type(error).__name__}: {error}")
    finally:
        store.close()
    return failures


# =============================================================================
# scanpy's consumers
# =============================================================================


def _split(path: str) -> tuple[str | None, str, str]:
    """An element's path (``rna:obsp/connectivities``) as its modality, slot and key."""
    modality, _, local = path.rpartition(":") if ":" in path.partition("/")[0] else ("", "", path)
    slot, _, key = local.partition("/")
    return modality or None, slot, key


def _neighbors_key(adata: Any, key: str) -> str:
    """The record of ``uns`` that names the graph ``obsp[key]`` (scanpy's ``connectivities_key`` or
    ``distances_key``)."""
    for name, record in adata.uns.items():
        if isinstance(record, dict) and key in (record.get("connectivities_key"), record.get("distances_key")):
            return str(name)
    raise LookupError(f"no record of uns names obsp['{key}'] as its connectivities_key or distances_key")


def _basis(adata: Any) -> str:
    """An embedding of the object to draw cells at: ``X_umap`` where it has one, else its first of two columns or
    more."""
    keys = [key for key, value in adata.obsm.items() if np.ndim(value) == 2 and np.shape(value)[1] >= 2]
    if not keys:
        raise LookupError("the object has no embedding to draw cells at")
    return "X_umap" if "X_umap" in keys else keys[0]


def _first_column(table: Any) -> Any:
    return table.columns[0] if isinstance(table, pd.DataFrame) else 0


def _on_cells_with_values(adata: Any, key: str) -> Any:
    """The cells ``obsm[key]`` holds values for (a result of some cells has NaN rows for the others), as a person
    takes them before a call that reads every row."""
    rows = np.asarray(adata.obsm[key], dtype=float)
    return adata[np.isfinite(rows).all(axis=1)].copy()


def _on_cells_of_the_graph(adata: Any, key: str) -> Any:
    """The cells of the graph ``obsp[key]``, whose record names the representation it was found in: scanpy's UMAP reads
    every row of that one, so a person takes the cells it holds first. A record that names none is read whole."""
    use_rep = adata.uns[_neighbors_key(adata, key)].get("params", {}).get("use_rep")
    return _on_cells_with_values(adata, use_rep) if use_rep in adata.obsm else adata.copy()


class _NothingToRead(Exception):
    """A call whose input the file holds none of for these cells (a labeling of no two groups of two cells or more, on
    an export of cells the labeling leaves out): the call reads nothing of the element, so it has no answer."""


def _rank_genes_groups(sc: Any, adata: Any, key: str) -> None:
    """``tl.rank_genes_groups`` on the cells of the groups of two cells or more (scanpy compares a group with the rest
    only then), the labeling's unused categories dropped, as a person subsets before the call; a labeling with fewer
    than two such groups has nothing to compare. scanpy's own ``groups=`` matches a category by its text, so it finds
    no group of a labeling whose categories are numbers: the cells are taken instead."""
    counts = adata.obs[key].value_counts()
    groups = [group for group, size in counts.items() if size >= 2]
    if len(groups) < 2:
        raise _NothingToRead
    kept = adata[adata.obs[key].isin(groups).to_numpy()].copy()
    if isinstance(kept.obs[key].dtype, pd.CategoricalDtype):
        kept.obs[key] = kept.obs[key].cat.remove_unused_categories()
    sc.tl.rank_genes_groups(kept, groupby=key)


def _rank_genes_groups_plots(sc: Any, adata: Any, key: str) -> None:
    """``pl.rank_genes_groups`` on the record under ``key``, and its violin plot, which groups the cells by the
    record's ``params.groupby``: the call reads the record and the column it names."""
    sc.pl.rank_genes_groups(adata, key=key, show=False)
    sc.pl.rank_genes_groups_violin(adata, key=key, show=False)


def _dendrogram(sc: Any, adata: Any, key: str) -> None:
    """``pl.dendrogram`` by the record's own grouping: scanpy looks it up as ``dendrogram_<groupby>`` and draws it,
    never computing one in its place."""
    record = adata.uns[key]
    groupby = [str(name) for name in np.atleast_1d(record["groupby"])]
    looked_up = "dendrogram_" + "_".join(groupby)
    if looked_up != key:
        raise LookupError(f"scanpy looks this grouping's dendrogram up as {looked_up}, not {key}")
    sc.pl.dendrogram(adata, groupby=groupby if len(groupby) > 1 else groupby[0], show=False)
    if adata.uns[key] is not record:
        raise AssertionError("scanpy computed a dendrogram of its own instead of reading this one")


def cache_umap_kernels() -> None:
    """Keep umap-learn's numba kernels in numba's cache on disk, as scanpy and pynndescent keep their own.

    umap-learn compiles its kernels (``smooth_knn_dist``, ``compute_membership_strengths``, the layout's epochs) with
    no cache, so each process that runs scanpy's neighbors or UMAP compiles them again: each pytest worker, and each
    reader process the web app's cross-language driver starts. With the cache on, a process loads them from
    ``NUMBA_CACHE_DIR`` (else beside their source), where numba keys each to its source and the CPU it was compiled
    for, so what runs is what a compile makes. Call it before a process's first neighbors or UMAP, and only then: it
    imports umap, which a process that runs neither has no need of. Calling it again changes nothing."""
    import importlib

    from numba.core.caching import NullCache
    from numba.core.dispatcher import Dispatcher

    for name in ("umap.umap_", "umap.layouts", "umap.utils", "umap.spectral", "umap.distances", "umap.sparse"):
        for kernel in vars(importlib.import_module(name)).values():
            if isinstance(kernel, Dispatcher) and isinstance(kernel._cache, NullCache):
                kernel.enable_caching()


def _umap_cached(run: Callable[[Any, str], Any]) -> Callable[[Any, str], Any]:
    """``run``, a call that runs umap-learn's kernels, with those kept in numba's cache first (``cache_umap_kernels``)."""

    def cached(adata: Any, key: str) -> Any:
        cache_umap_kernels()
        return run(adata, key)

    return cached


def _scanpy_calls(sc: Any) -> dict[str, Callable[[Any, str], Any]]:
    """Each scanpy call a consumer names, run on an AnnData for the element ``key`` of the slot it reads."""
    return {
        "get.obs_df(keys=)": lambda adata, key: sc.get.obs_df(adata, keys=[key]),
        "get.obs_df(layer=)": lambda adata, key: sc.get.obs_df(adata, keys=[str(adata.var_names[0])], layer=key),
        "pl.embedding(color=)": lambda adata, key: sc.pl.embedding(adata, basis=_basis(adata), color=key, show=False),
        "tl.rank_genes_groups(groupby=)": lambda adata, key: _rank_genes_groups(sc, adata, key),
        "get.var_df(keys=)": lambda adata, key: sc.get.var_df(adata, keys=[key]),
        "pp.pca(mask_var=)": lambda adata, key: sc.pp.pca(adata.copy(), mask_var=key),
        "get.obs_df(obsm_keys=)": lambda adata, key: sc.get.obs_df(adata, obsm_keys=[(key, _first_column(adata.obsm[key]))]),
        "pl.embedding(basis=)": lambda adata, key: sc.pl.embedding(adata, basis=key, show=False),
        "pp.neighbors(use_rep=)": _umap_cached(lambda adata, key: sc.pp.neighbors(_on_cells_with_values(adata, key), use_rep=key)),
        "get.var_df(varm_keys=)": lambda adata, key: sc.get.var_df(adata, varm_keys=[(key, _first_column(adata.varm[key]))]),
        "Neighbors(neighbors_key=)": lambda adata, key: sc.Neighbors(adata, neighbors_key=_neighbors_key(adata, key)),
        "tl.umap(neighbors_key=)": _umap_cached(lambda adata, key: sc.tl.umap(_on_cells_of_the_graph(adata, key), neighbors_key=_neighbors_key(adata, key))),
        "pl.paga": lambda adata, key: sc.pl.paga(adata, show=False),
        "pl.dendrogram(groupby=)": lambda adata, key: _dendrogram(sc, adata, key),
        "tl.dpt": lambda adata, key: sc.tl.dpt(adata.copy()),
        "pl.pca_variance_ratio": lambda adata, key: sc.pl.pca_variance_ratio(adata, show=False),
        "pl.rank_genes_groups(key=)": lambda adata, key: _rank_genes_groups_plots(sc, adata, key),
        "get.rank_genes_groups_df(key=)": lambda adata, key: sc.get.rank_genes_groups_df(adata, group=None, key=key),
    }


def _reads_key(template: str | None, key: str) -> bool:
    """Whether a call that reads the fixed key ``template`` of ``uns`` (``pca``, ``dendrogram_<groupby>``) reads the
    element ``key``: a call with no fixed key reads the element it is given."""
    if template is None:
        return True
    pattern = "".join(".+" if part.startswith("<") else re.escape(part) for part in re.split(r"(<[^>]+>)", template))
    return re.fullmatch(pattern, key) is not None


def _global_axis(mdata: Any) -> Any:
    """A MuData's own cells as an AnnData of no genes, what scanpy reads of them: its obs, obsm, obsp and uns, and
    each modality's representations placed on its cells as ``<modality>:<key>`` (NaN rows for the cells the
    modality did not measure), the names a MuData's graph record gives them (``params.use_rep``), as muon places
    them for scanpy."""
    import anndata as ad

    obsm = {key: value for key, value in mdata.obsm.items() if key not in mdata.mod}
    for name, modality in mdata.mod.items():
        rows = np.asarray(mdata.obsmap[name], dtype=np.int64).ravel()
        measured = rows > 0
        for key, value in modality.obsm.items():
            if not isinstance(value, np.ndarray) or value.ndim != 2:
                continue
            placed = np.full((mdata.n_obs, value.shape[1]), np.nan, dtype=np.float64)
            placed[measured] = value[rows[measured] - 1]
            obsm[f"{name}:{key}"] = placed
    return ad.AnnData(obs=mdata.obs.copy(), obsm=obsm, obsp=dict(mdata.obsp), uns=dict(mdata.uns))


#: The calls that read the expression matrix as well as the element: on a MuData's own cells, which hold no genes,
#: each runs on every modality, the MuData's column placed on the modality's cells by name, as a person copies a
#: MuData's labels into a modality (``rna.obs[key] = mdata.obs[key]``) before the call.
_READS_GENES = frozenset({"tl.rank_genes_groups(groupby=)"})


def _on_modalities(mdata: Any, key: str, run: Callable[[Any, str], Any]) -> str | None:
    """``run`` on each modality of ``mdata`` with the MuData's own obs column ``key`` placed on its cells: None where
    every modality's call ran, each modality's failure otherwise; nothing to read where no modality has any."""
    failures, read = [], False
    for name, modality in mdata.mod.items():
        placed = modality.copy()
        placed.obs[key] = mdata.obs[key].reindex(placed.obs_names)
        try:
            run(placed, key)
            read = True
        except _NothingToRead:
            continue
        except Exception as failure:  # noqa: BLE001 - each modality's failure is part of the answer
            read = True
            failures.append(f"on {name}: {type(failure).__name__}: {failure}")
    if not read:
        raise _NothingToRead
    return "; ".join(failures) or None


def _with_embedding(mdata: Any, modality: Any) -> Any:
    """``modality`` with an embedding to draw its cells at: its own, else the MuData's placed on its cells by name, as
    muon draws a modality's column on the MuData's embedding."""
    two_columns = [key for key, value in mdata.obsm.items() if np.ndim(value) == 2 and np.shape(value)[1] >= 2]
    if not two_columns or any(np.ndim(value) == 2 and np.shape(value)[1] >= 2 for value in modality.obsm.values()):
        return modality
    placed = modality.copy()
    for key in two_columns:
        placed.obsm[key] = np.asarray(mdata.obsm[key])[mdata.obs_names.get_indexer(placed.obs_names)]
    return placed


def scanpy_reads(where: str | Path, elements: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Each scanpy call that reads one of ``elements`` (``[{path, structure}]``, the structure's consumers; or
    ``[{path, consumers}]``, the calls the case table states for an element no structure holds, an analysis's
    result), run on the file at ``where`` as anndata or mudata reads it:
    ``[{path, call, error}]``, ``error`` None where the call ran. A call that reads a fixed key of ``uns`` other than
    the element's reads another element, and is not run for it. A call no rule here runs is an error, so a structure
    that gains a consumer is run here too."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scanpy as sc

    from cellucid.anndata_session._computed import computed_structures

    # The installed package's copy of the structure table, the web app's byte for byte.
    structures = computed_structures()["structures"]
    calls = _scanpy_calls(sc)
    data = read_path(where)
    answers: list[dict[str, Any]] = []
    for element in elements:
        path = str(element["path"])
        modality, _, key = _split(path)
        consumers: Any = element["consumers"] if "consumers" in element else structures[element["structure"]]["consumers"]["scanpy"]
        if not isinstance(consumers, list | tuple):
            continue
        mudata_own = modality is None and hasattr(data, "mod")
        if modality is not None:
            adata = _with_embedding(data, data.mod[modality])
        elif mudata_own:
            adata = _global_axis(data)
        else:
            adata = data
        for consumer in consumers:
            call = str(consumer["call"])
            if not _reads_key(consumer.get("key"), key):
                continue
            run = calls.get(call)
            error: str | None
            if run is None:
                error = f"this reader runs no scanpy call {call}"
            else:
                try:
                    if mudata_own and call in _READS_GENES and path.startswith("obs/"):
                        error = _on_modalities(data, key, run)
                    else:
                        run(adata, key)
                        error = None
                except _NothingToRead:
                    continue
                except Exception as failure:  # noqa: BLE001 - each call's failure is its answer
                    error = f"{type(failure).__name__}: {failure}"
                finally:
                    plt.close("all")
            answers.append({"path": path, "call": call, "error": error})
    return answers


def _names_in(record: Any, kind: dict[str, Any]) -> list[str]:
    """The categories a record of ``kind`` (``computed_structures.json`` ``groupings``) names, each once, in order."""
    names: list[str] = []
    for member in kind["categories"]:
        held = record
        for part in member["path"]:
            held = held.get(part)
            if held is None:
                break
        if held is None:
            continue
        if member["as"] == "fields":
            names.extend(held.dtype.names)
        elif member["as"] == "text":
            names.extend([] if str(held) == member["except"] else [str(held)])
        else:
            names.extend(str(name) for name in (held.columns if member["as"] == "columns" else held))
    return list(dict.fromkeys(names))


def draw_groupings(adata: Any) -> dict[str, list[str]]:
    """Every record of scanpy's in ``adata.uns`` that says which obs column grouped the cells, read and drawn by
    scanpy with that column as it is now: each key, to the categories the record names (none where it finds them by
    their places). A record naming a category the column does not have fails in scanpy's own call or here."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scanpy as sc

    from cellucid.anndata_session._computed import computed_structures

    drawn: dict[str, list[str]] = {}
    genes = list(adata.var_names[:2])
    for key, record in list(adata.uns.items()):
        kinds = computed_structures()["groupings"].items() if isinstance(record, dict) else []
        kind = next(((name, row) for name, row in kinds if row["names"] and all(_holds(record, path) for path in [*row["names"], *row["holds"]])), None)
        if kind is None:
            continue
        name, row = kind
        groupby = record
        for part in row["names"][0]:
            groupby = groupby[part]
        groupby = str(np.atleast_1d(groupby)[0])
        categories = [str(category) for category in adata.obs[groupby].cat.categories]
        if name == "dendrogram":
            _dendrogram(sc, adata, key)
            for plot in (sc.pl.dotplot, sc.pl.matrixplot, sc.pl.stacked_violin):
                shown = plot(adata, genes, groupby=groupby, dendrogram=True, show=False, return_fig=True)
                shown.make_figure()
                assert list(shown.categories_order) == list(record["categories_ordered"]), f"{plot.__name__} by {key}"
            sc.pl.heatmap(adata, genes, groupby=groupby, dendrogram=True, show=False)
        elif name == "rank_genes_groups":
            _rank_genes_groups_plots(sc, adata, key)
            for ranked in (sc.pl.rank_genes_groups_dotplot, sc.pl.rank_genes_groups_heatmap, sc.pl.rank_genes_groups_matrixplot):
                ranked(adata, key=key, n_genes=1, dendrogram=False, show=False)
            table = sc.get.rank_genes_groups_df(adata, group=None, key=key)
            assert set(table["group"] if "group" in table else record["names"].dtype.names) <= set(categories), key
        elif name == "paga":
            sc.pl.paga(adata, color=groupby, show=False)
            assert len(adata.uns[f"{groupby}_sizes"]) == len(categories), key
        elif name == "embedding_density":
            density = key.removesuffix("_params")
            sc.pl.embedding_density(adata, basis=density.split("_density_")[0], key=density, show=False)
        elif name == "scrublet":
            sc.pl.scrublet_score_distribution(adata, show=False)
        else:
            raise AssertionError(f"no scanpy call here draws uns['{key}'], a record of the kind {name}")
        plt.close("all")
        drawn[key] = _names_in(record, row)
        assert set(drawn[key]) <= set(categories), f"uns['{key}'] names {drawn[key]}, obs['{groupby}'] has {categories}"
    return drawn


def _holds(record: Any, path: list[str]) -> bool:
    """Whether a record has a member at ``path``."""
    for part in path:
        if not isinstance(record, dict) or part not in record:
            return False
        record = record[part]
    return True
