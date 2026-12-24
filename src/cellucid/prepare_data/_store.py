"""
Writing a Cellucid-ready AnnData: the encodings, the chunks and the codecs.

Every element is written with AnnData's own encodings (the anndata 0.8+
element specification: ``encoding-type`` and ``encoding-version`` on every
group and array), so ``anndata.read_h5ad`` and ``anndata.read_zarr`` read the
result without a warning. What this module decides is only *how* each array is
laid out, because the web app reads the file itself with HTTP range requests
and every chunk is one request and one decode:

- arrays the viewer reads by slices -- the ``data`` and ``indices`` of the
  expression matrix, read one gene's range at a time -- are cut into chunks of
  :data:`SLICED_CHUNK_ELEMENTS`, so one gene costs little beyond its own
  values;
- arrays with one row per cell -- obs columns and index, embeddings, vector
  fields, the stored outlier quantiles -- into chunks of
  :data:`CELL_CHUNK_ELEMENTS`, so a subsample (the first rows of a file in
  priority order) reads little beyond its own cells;
- arrays it reads whole -- var columns and index, ``X/indptr``, the neighbor
  graph -- into chunks of :data:`WHOLE_CHUNK_ELEMENTS`, so a whole read is a
  handful of requests;
- a two-dimensional array read by rows (an embedding) holds every column of a
  block of rows in one chunk; a dense expression matrix holds a tall strip of
  few genes, since it is read one gene at a time.

Every chunk is compressed with DEFLATE (:data:`DEFLATE_LEVEL`), which browsers
inflate natively (``DecompressionStream``): HDF5's gzip filter in an
``.h5ad``, zlib (Zarr v2) or gzip (Zarr v3) in a Zarr store, unsharded. Before
it, every array of values wider than one byte is byte-shuffled, which puts the
similar high bytes of neighboring values together -- except the expression
values themselves (a sparse ``X``'s ``data``, a dense ``X``), which repeat
whole and compress best as they are. The shuffle is HDF5's shuffle filter in
an ``.h5ad`` and numcodecs' ``Shuffle`` filter in Zarr v2 (a v2 filter is any
numcodecs codec). Zarr v3 has no shuffle codec of its own -- numcodecs'
(``numcodecs.shuffle``) is outside the v3 specification -- so a shuffled v3
array is compressed with the specification's ``blosc`` codec instead: byte
shuffle and zlib at the same level (:func:`_blosc_codec`); every other v3
array is gzip.

The codec, the shuffle and the chunk sizes are measured choices, taken with
the web app's own reader (``scripts/benchmark-anndata.mjs`` in the web
repository; measured: 09_cellucid_ready_anndata_specification.md). Zstandard
and Blosc-LZ4 are decoded in JavaScript rather than natively, and a sharded
Zarr v3 store costs every first gene of a shard one more round trip for its
index.

The whole output is written beside its target under a temporary name and moved
into place only once it is complete, so an interrupted or failed call never
leaves a half-written file at the path a viewer would open.

A Zarr store holds every chunk, and each of its arrays says so
(:data:`EVERY_CHUNK_STORED`): to Zarr a chunk that is not there is a run of the
fill value, so an upload or a copy that lost one would otherwise read as zeros.
"""

from __future__ import annotations

import asyncio
import io
import math
import os
import shutil
import threading
import warnings
import zipfile
from collections.abc import Callable, Coroutine, Iterable, Iterator, Mapping, MutableMapping
from contextlib import contextmanager, suppress
from dataclasses import dataclass, field
from pathlib import Path
from types import MappingProxyType, TracebackType
from typing import Any, Literal, Protocol

import numpy as np
import pandas as pd
from scipy import sparse

from .._owners import owner_gone, owner_tag
from .._scratch import usable_cpu_count
from .._whole_file import keep_access, moved, write_refusals
from ._gene_major import GeneMajor
from ._priority import ORIGINAL_POSITION_COLUMN, PREFIX_COUNTS_KEY

#: Elements per chunk of an array the viewer reads by slices: the data and
#: indices of the expression matrix, read one gene's range at a time (or, in
#: priority order, its first values). Each chunk is a file of a Zarr folder and
#: a request of a pass over the matrix, and an entry of a ZIP's or an HDF5
#: file's index, which opening reads; a gene's read drags the rest of the
#: chunks it touches, so a larger chunk fetches more of its neighbors
#: (measured: 09_cellucid_ready_anndata_specification.md).
SLICED_CHUNK_ELEMENTS = 2**16

#: Elements per chunk of an array the viewer reads whole.
WHOLE_CHUNK_ELEMENTS = 2**18

#: Elements per chunk of an array with one row per cell: obs columns, codes and
#: index, obsm arrays (a chunk of whole rows), MuData's masks and cell maps, the
#: stored outlier quantiles. A subsample of a file in priority order reads the
#: first rows of each, the last chunk of them in part, so a chunk smaller than
#: a whole read's keeps a subsample's read near its own cells, and reading
#: every cell costs the same; a smaller chunk still means more files in a Zarr
#: folder (measured: 09_cellucid_ready_anndata_specification.md).
CELL_CHUNK_ELEMENTS = 2**16

#: The side of a chunk of an image of a tissue section, in pixels: the web app
#: reads a large image in tiles of whole chunks, about a thousand pixels a side.
IMAGE_CHUNK_SIDE = 256

#: The deflate level of every compressed chunk, zlib's own default: a higher
#: level writes far slower for little size, a lower one writes larger
#: expression values, and the browser inflates every level equally fast
#: (measured: 09_cellucid_ready_anndata_specification.md).
DEFLATE_LEVEL = 6

#: The Zarr format ``prepare()`` writes unless asked for the other one, as
#: cellucid-r's ``cellucid_prepare()`` does: every anndata release since 0.8
#: reads it, where Zarr v3 needs anndata 0.11; the web app reads both equally
#: fast.
DEFAULT_ZARR_FORMAT: Literal[2, 3] = 2

#: The timestamp of every ``.zarr.zip`` entry, the earliest a ZIP can carry,
#: so an archive's bytes never depend on when it was written.
_ZIP_EPOCH = (1980, 1, 1, 0, 0, 0)

#: The attribute of a Zarr array whose writer stores every chunk (``True``),
#: also one that holds the fill value alone: a chunk such an array lacks is
#: missing from this copy of the store, and Cellucid's readers refuse to read it
#: as the fill value. On each array, given as it is made, so an array another
#: program adds or writes again never carries it. Every other reader ignores
#: it. An ``.h5ad`` needs none: HDF5 records which chunks it stored.
EVERY_CHUNK_STORED = "cellucid-every-chunk-stored"

#: The metadata documents of a Zarr store, which no element key may shadow.
ZARR_METADATA_NAMES = frozenset({".zarray", ".zattrs", ".zgroup", ".zmetadata", "zarr.json"})


@dataclass(frozen=True)
class OutputTarget:
    """Where the output goes and what it is."""

    path: Path
    #: ``h5ad`` and ``h5mu`` are HDF5 files (an ``.h5mu`` with MuData's
    #: 512-byte user block before the HDF5 signature), ``zarr`` a Zarr store.
    kind: Literal["h5ad", "h5mu", "zarr"]
    #: A Zarr store packed into one stored (uncompressed) ``.zarr.zip``.
    zipped: bool
    zarr_format: Literal[2, 3] | None


@dataclass(frozen=True)
class ObsmTable:
    """A table of the cells in ``obsm`` (a fate table): its columns' values
    as float32 rows, one a cell in the store's order, and their names.
    Written as anndata keeps a data frame in ``obsm``: indexed by the cells'
    names, each column a float32 array, so each is a field of the cells by
    its name (``<key>[<name>]``)."""

    values: np.ndarray
    columns: tuple[str, ...]

    @property
    def shape(self) -> tuple[int, ...]:
        return tuple(self.values.shape)


@dataclass(frozen=True)
class Elements:
    """Everything one Cellucid-ready AnnData holds, checked and converted.

    ``obs`` and ``var`` map each column name to what is stored for it: a
    :class:`pandas.Categorical`, an object array of strings, a numeric or
    boolean array, or a pandas nullable integer or boolean array.
    """

    #: Gene-major (:class:`._gene_major.GeneMajor`; in priority order it
    #: carries ``varm['cellucid_prefix_counts']``), or dense.
    x: GeneMajor | np.ndarray | None
    #: Attributes of ``X`` beside its encoding (:mod:`._cell_totals`).
    x_says: Mapping[str, Any]
    obs_index: np.ndarray
    obs: dict[str, Any]
    var_index: np.ndarray
    var: dict[str, Any]
    #: Embeddings, vector fields and tables (:class:`ObsmTable`).
    obsm: Mapping[str, np.ndarray | ObsmTable]
    obsp: dict[str, sparse.csr_matrix]
    uns: dict[str, Any]
    #: The matrices beside ``x``, each stored as it is, without prefix counts, and its attributes, as ``x_says``.
    layers: Mapping[str, tuple[GeneMajor | np.ndarray, Mapping[str, Any]]] = field(default_factory=dict)


class StoreContent(Protocol):
    """What a store holds when it is not one AnnData: a MuData (``_mudata``).

    :meth:`write` lays it out under ``root`` with :class:`_Writer` -- an HDF5
    file's root group (``kind`` ``"h5ad"``) or a Zarr group.
    """

    def write(
        self, root: Any, kind: Literal["h5ad", "zarr"], zarr_format: int | None, still_written: Callable[[], None]
    ) -> None: ...


# =============================================================================
# One array, one group
# =============================================================================


def _encoding(kind: str, version: str) -> dict[str, str]:
    return {"encoding-type": kind, "encoding-version": version}


#: The header (RFC 1952) of every gzip chunk this writer stores: deflate, no
#: flags, modification time 0, no extra flags, operating system 255
#: ("unknown"). These are the ten bytes cellucid-r writes (``.framed()`` in
#: ``zarr-store.R``) and numcodecs' ``GZip`` writes but for its time, on
#: every platform. zlib's own gzip framing (``gzip.compress(mtime=0)``) names
#: the operating system zlib was built for, so a chunk's bytes would depend
#: on the machine that wrote it.
GZIP_HEADER = bytes((0x1F, 0x8B, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xFF))


def gzip_member(data: Any, level: int) -> bytes:
    """``data`` as one gzip member: :data:`GZIP_HEADER`, the raw deflate
    stream at ``level``, then the CRC-32 and size of ``data``, little-endian."""
    import struct
    import zlib

    trailer = struct.pack("<II", zlib.crc32(data), memoryview(data).nbytes & 0xFFFFFFFF)
    return GZIP_HEADER + zlib.compress(data, level, wbits=-15) + trailer


def _reproducible_gzip(level: int) -> Any:
    """Zarr format 3's ``gzip`` codec, writing the same bytes on every run and platform.

    numcodecs' ``GZip`` stamps the time of writing into each chunk's gzip
    header, so two runs over the same input would differ in every chunk.
    This one writes every chunk as :func:`gzip_member` (a zero time, the
    same header on every platform); the metadata still names the standard
    ``gzip`` codec, and readers see no difference.
    """
    import asyncio

    from numcodecs.compat import ensure_contiguous_ndarray
    from zarr.codecs import GzipCodec
    from zarr.core.buffer.cpu import as_numpy_array_wrapper

    class _GzipCodec(GzipCodec):
        # Both ways in: zarr's older releases call the coroutine alone, its newer ones either.
        def _encode_sync(self, chunk_bytes: Any, chunk_spec: Any) -> Any:
            return as_numpy_array_wrapper(
                lambda data: gzip_member(ensure_contiguous_ndarray(data), self.level), chunk_bytes, chunk_spec.prototype
            )

        async def _encode_single(self, chunk_bytes: Any, chunk_spec: Any) -> Any:
            return await asyncio.to_thread(self._encode_sync, chunk_bytes, chunk_spec)

    return _GzipCodec(level=level)


def _blosc_codec(itemsize: int) -> Any:
    """Zarr format 3's ``blosc`` codec for a shuffled array of ``itemsize``-byte values.

    Blosc byte-shuffles each block of a chunk and deflates each byte plane of
    it as a zlib stream (``cname`` zlib, ``clevel`` :data:`DEFLATE_LEVEL`),
    which browsers inflate natively. The block size is Blosc's own choice
    (``blocksize`` 0): the whole chunk, or blocks of 1 MiB in a larger one
    (a float64 chunk of 2^18 values is two). A store written so is as small
    as one written with ``numcodecs.shuffle`` and gzip, and smaller than one
    with gzip and no shuffle
    (measured: 09_cellucid_ready_anndata_specification.md).

    zarr-python compresses with numcodecs' Blosc, which it sets to compress in
    the calling thread (``numcodecs.blosc.use_threads = False``), so a chunk
    of several blocks holds them in order and every run writes the same bytes.
    cellucid-r's ``cellucid_prepare()`` writes the same frames: the same
    header, blocks and streams, each stream deflated by the zlib R links.
    """
    from zarr.codecs import BloscCodec

    return BloscCodec(typesize=itemsize, cname="zlib", clevel=DEFLATE_LEVEL, shuffle="shuffle", blocksize=0)


def _vector_chunks(length: int, target: int) -> tuple[int]:
    return (max(1, min(length, target)),)


def _cell_chunks(length: int) -> tuple[int]:
    """A vector with one value per cell (:data:`CELL_CHUNK_ELEMENTS`)."""
    return _vector_chunks(length, CELL_CHUNK_ELEMENTS)


def _row_chunks(shape: tuple[int, int]) -> tuple[int, int]:
    """Every column of a block of rows: an array with one row per cell, read by rows."""
    rows, columns = shape
    columns = max(1, columns)
    return (max(1, min(rows, CELL_CHUNK_ELEMENTS // columns)), columns)


def _strip_chunks(shape: tuple[int, int]) -> tuple[int, int]:
    """A tall strip of few columns: a dense matrix read one column at a time."""
    rows, columns = shape
    chunk_rows = max(1, min(rows, WHOLE_CHUNK_ELEMENTS))
    return (chunk_rows, max(1, min(columns, WHOLE_CHUNK_ELEMENTS // chunk_rows)))


class _Writer:
    """Creates the groups and arrays of one store, HDF5 or Zarr.

    In an ``.h5ad`` every group and array is declared first, with its
    attributes, and the values are written afterwards (:meth:`write`): HDF5
    keeps a string attribute's value (every ``encoding-type``) in a global
    heap collection, which it places among the values written so far, or in
    a collection that strings written before it left room in. Declared before
    any value, the attributes' strings sit together right after the metadata,
    where opening reads them with the tree, instead of among ``obs``. An
    array's chunk index is placed with its first chunk, so each array is
    declared with a first chunk (:meth:`_place_index`), which its values
    replace: every index lies at the start too.
    """

    def __init__(
        self,
        root: Any,
        kind: Literal["h5ad", "zarr"],
        zarr_format: int | None,
        still_written: Callable[[], None],
    ):
        self.root = root
        self.kind = kind
        self.zarr_format = zarr_format
        #: Raises what the disk refused of an ``.h5ad`` (:class:`_FileUnderHDF5`).
        self.still_written = still_written
        #: The values of an ``.h5ad`` still to write: what opening reads, then
        #: the rest in the order declared. Each is a dataset and a function
        #: giving its values, so a converted copy exists only while written.
        self._opening_fills: list[tuple[Any, Callable[[], Any]]] = []
        self._fills: list[tuple[Any, Callable[[], Any]]] = []
        if kind == "zarr":
            if zarr_format == 2:
                from numcodecs import Zlib

                self.codec: Any = Zlib(level=DEFLATE_LEVEL)
            else:
                self.codec = _reproducible_gzip(DEFLATE_LEVEL)

    def _zarr_codecs(self, itemsize: int, *, shuffle: bool = True) -> dict[str, Any]:
        """The filters and compressors of a Zarr array of ``itemsize``-byte values.

        A multi-byte value is byte-shuffled before it is deflated (unless
        ``shuffle`` is false: the expression values, see the module
        docstring), as HDF5's shuffle filter does in an ``.h5ad``: numcodecs'
        ``Shuffle`` filter before zlib in Zarr format 2, the ``blosc`` codec
        (byte shuffle and zlib) in format 3.
        """
        if itemsize <= 1 or not shuffle:
            return {"filters": None, "compressors": self.codec}
        if self.zarr_format == 2:
            from numcodecs import Shuffle

            return {"filters": [Shuffle(elementsize=itemsize)], "compressors": self.codec}
        return {"filters": None, "compressors": _blosc_codec(itemsize)}

    def _fill(self, dataset: Any, values: Callable[[], Any], *, opening: bool) -> None:
        """Write a declared array's values: now in a Zarr store, at the end in an ``.h5ad``."""
        if self.kind == "h5ad":
            self._place_index(dataset)
            (self._opening_fills if opening else self._fills).append((dataset, values))
        else:
            dataset[...] = values()

    @staticmethod
    def _place_index(dataset: Any) -> None:
        """Give an ``.h5ad`` array its chunk index now, which HDF5 places when
        a first chunk is stored: one byte, too little a room for any chunk to
        take afterwards. HDF5 writes strings itself, and reads the chunk they
        go to, so theirs is a whole one of empty strings."""
        import zlib

        if dataset.chunks is None:
            return
        chunk = b"\0"
        if dataset.dtype.kind == "O":
            chunk = zlib.compress(bytes(math.prod(dataset.chunks) * VLEN_STRING_BYTES), DEFLATE_LEVEL)
        dataset.id.write_direct_chunk((0,) * dataset.ndim, chunk, 0)

    def group(self, parent: Any, key: str, attrs: Mapping[str, Any]) -> Any:
        group = parent.create_group(key)
        group.attrs.update(dict(attrs))
        return group

    def dict_group(self, parent: Any, key: str) -> Any:
        return self.group(parent, key, _encoding("dict", "0.1.0"))

    def array(
        self,
        parent: Any,
        key: str,
        values: np.ndarray,
        chunks: tuple[int, ...],
        *,
        dtype: Any = None,
        encoded: bool = True,
        shuffle: bool = True,
        opening: bool = False,
    ) -> None:
        """One numeric or boolean array, compressed in ``chunks``.

        ``dtype`` converts the values as they are written. ``encoded`` adds
        the ``array`` encoding attributes, which every array element carries;
        the three arrays inside a sparse matrix carry none. ``shuffle`` is
        false for the expression values alone (module docstring). ``opening``
        marks an array opening reads (:meth:`write`).
        """
        dtype = np.dtype(values.dtype if dtype is None else dtype)

        def converted() -> np.ndarray:
            return np.ascontiguousarray(values, dtype=dtype)

        if self.kind == "h5ad":
            if values.size:
                # The values are converted to the dataset's type chunk by
                # chunk as they are written (:func:`_write_chunks_in_parallel`),
                # so no whole converted copy is made.
                dataset = parent.create_dataset(
                    key,
                    shape=values.shape,
                    dtype=dtype,
                    chunks=chunks,
                    compression="gzip",
                    compression_opts=DEFLATE_LEVEL,
                    shuffle=shuffle and dtype.itemsize > 1,
                )
                self._fill(dataset, lambda: np.asarray(values), opening=opening)
            else:
                # HDF5 refuses a chunk of an empty dataset.
                dataset = parent.create_dataset(key, shape=values.shape, dtype=dtype)
        else:
            dataset = parent.create_array(
                key,
                shape=values.shape,
                dtype=dtype,
                chunks=chunks,
                fill_value=np.zeros((), dtype=dtype).item(),
                attributes={EVERY_CHUNK_STORED: True},
                **self._zarr_codecs(dtype.itemsize, shuffle=shuffle),
            )
            if values.size:
                self._fill(dataset, converted, opening=opening)
        if encoded:
            dataset.attrs.update(_encoding("array", "0.2.0"))

    def element(
        self, parent: Any, key: str, value: Any, chunks: tuple[int, ...], *, opening: bool = False
    ) -> None:
        """A string array (as anndata encodes it), or a nullable integer or boolean array.

        A nullable array is a group of two arrays, ``values`` and ``mask``,
        each laid out as every other array of the store. In an ``.h5ad`` a
        string array is declared here and written with the other values,
        exactly as anndata writes one (variable-length UTF-8 strings,
        ``string-array`` 0.2.0). A Zarr format 3 store's is written here as
        anndata writes one, through the array just created: anndata writes
        the values through the array reopened from its metadata, which
        swaps the store's reproducible gzip codec for numcodecs' own. A
        Zarr format 2 store's is written by anndata.
        """
        if isinstance(value, pd.arrays.IntegerArray | pd.arrays.BooleanArray):
            kind = "nullable-integer" if isinstance(value, pd.arrays.IntegerArray) else "nullable-boolean"
            group = self.group(parent, key, _encoding(kind, "0.1.0"))
            self.array(group, "values", value.to_numpy(dtype=value.dtype.numpy_dtype, na_value=0), chunks)
            self.array(group, "mask", np.asarray(value.isna()), chunks)
            return
        if self.kind == "h5ad":
            import h5py

            strings = np.asarray(value, dtype=object)
            # HDF5 refuses a chunk of an empty dataset, and has nothing to
            # compress in one.
            options: dict[str, Any] = (
                {"chunks": chunks, "compression": "gzip", "compression_opts": DEFLATE_LEVEL}
                if len(strings)
                else {}
            )
            dataset = parent.create_dataset(key, shape=strings.shape, dtype=h5py.string_dtype(), **options)
            dataset.attrs.update(_encoding("string-array", "0.2.0"))
            if len(strings):
                self._fill(dataset, lambda: strings, opening=opening)
            return
        if self.zarr_format == 3:
            from zarr.core.dtype import VariableLengthUTF8

            strings = np.asarray(value, dtype=object)
            dataset = parent.create_array(
                key, shape=strings.shape, dtype=VariableLengthUTF8(), chunks=chunks, compressors=self.codec,
                attributes={EVERY_CHUNK_STORED: True},
            )
            dataset.attrs.update(_encoding("string-array", "0.2.0"))
            if len(strings):
                dataset[...] = strings
            return
        from anndata.io import write_elem

        # An empty Zarr array declares the store's codec too: a reader
        # checks the codec before it sees there is no chunk to decode.
        write_elem(parent, key, value, dataset_kwargs={"chunks": chunks, "compressor": self.codec})
        parent[key].attrs[EVERY_CHUNK_STORED] = True

    def scalar(self, parent: Any, key: str, value: str | bool | int | float) -> None:
        """One text or number of ``uns``, a 0-dimensional array, which opening reads.

        In an ``.h5ad`` it is stored as anndata stores one (uncompressed: HDF5
        compresses no scalar), declared here and written with the other
        values. anndata's own writer stores a Zarr scalar with zarr-python's
        default codec (Blosc-LZ4 in Zarr v2, Zstandard in v3), not the
        store's, so a Zarr scalar is written here with the store's codec, as
        every other array.
        """
        if self.kind == "h5ad":
            import h5py

            if isinstance(value, str):
                data = np.array(value, dtype=h5py.string_dtype(encoding="utf-8"))
                encoding = _encoding("string", "0.2.0")
            else:
                data = np.array(value)
                encoding = _encoding("numeric-scalar", "0.2.0")
            dataset = parent.create_dataset(key, shape=(), dtype=data.dtype)
            dataset.attrs.update(encoding)
            self._fill(dataset, lambda: data, opening=True)
            return
        codecs: dict[str, Any]
        if isinstance(value, str):
            from zarr.core.dtype import VariableLengthUTF8

            codecs = {"filters": None, "compressors": self.codec}
            if self.zarr_format == 2:
                from numcodecs import VLenUTF8

                codecs["filters"] = [VLenUTF8()]
            dtype: Any = VariableLengthUTF8()
            fill_value: Any = ""
            encoding = _encoding("string", "0.2.0")
        else:
            data = np.asarray(value)
            dtype = data.dtype
            fill_value = np.zeros((), dtype=dtype).item()
            encoding = _encoding("numeric-scalar", "0.2.0")
            codecs = self._zarr_codecs(data.dtype.itemsize)
        dataset = parent.create_array(key, shape=(), dtype=dtype, fill_value=fill_value, attributes={EVERY_CHUNK_STORED: True}, **codecs)
        dataset[...] = np.asarray(value)
        dataset.attrs.update(encoding)

    # -- composite elements ---------------------------------------------------

    def uns(self, parent: Any, key: str, value: Any, *, opening: bool = True, per_cell: bool = False) -> None:
        """``uns`` and every mapping, list and value in it, laid out as the rest.

        A list is an array read whole, chunked and compressed as an obs
        column is; a text or number is a scalar (:meth:`scalar`). Opening
        reads all of ``uns`` except the stored outlier quantiles, an array
        per categorical obs column read only when outliers are filtered, with
        one value per cell (``per_cell``: chunked as an obs column is), and
        the images of tissue sections, of which a view reads the parts it
        shows (:data:`IMAGE_CHUNK_SIDE`).
        """
        if isinstance(value, Mapping):
            group = self.dict_group(parent, key)
            for name, item in value.items():
                self.uns(
                    group,
                    name,
                    item,
                    opening=opening and not (key == "cellucid" and name == "outlierQuantiles"),
                    per_cell=per_cell or (key == "outlierQuantiles" and name == "fields"),
                )
        elif isinstance(value, np.ndarray) and value.ndim > 1:
            chunks = tuple(max(1, min(extent, IMAGE_CHUNK_SIDE)) for extent in value.shape)
            self.array(parent, key, value, chunks, opening=False)
        elif isinstance(value, np.ndarray):
            chunks = _cell_chunks(len(value)) if per_cell else _vector_chunks(len(value), WHOLE_CHUNK_ELEMENTS)
            if value.dtype.kind == "O":
                self.element(parent, key, value, chunks, opening=opening)
            else:
                self.array(parent, key, value, chunks, opening=opening)
        else:
            self.scalar(parent, key, value)

    def column(
        self, parent: Any, key: str, value: Any, *, opening_categories: bool = False, per_cell: bool = False
    ) -> None:
        """One dataframe column; ``opening_categories``: a categorical's labels are read as the
        file opens; ``per_cell``: an obs column (:data:`CELL_CHUNK_ELEMENTS`). The original
        positions of a file in priority order are read as it opens, with the rest."""
        length = len(value)
        chunks = _cell_chunks(length) if per_cell else _vector_chunks(length, WHOLE_CHUNK_ELEMENTS)
        if isinstance(value, pd.Categorical):
            group = self.group(
                parent, key, {**_encoding("categorical", "0.2.0"), "ordered": bool(value.ordered)}
            )
            self.array(group, "codes", np.asarray(value.codes), chunks)
            categories = value.categories.to_numpy()
            category_chunks = _vector_chunks(len(categories), WHOLE_CHUNK_ELEMENTS)
            if categories.dtype.kind == "O":
                self.element(group, "categories", categories.astype(object), category_chunks, opening=opening_categories)
            else:
                self.array(group, "categories", categories, category_chunks, opening=opening_categories)
        elif isinstance(value, np.ndarray) and value.dtype.kind != "O":
            self.array(parent, key, value, chunks, opening=per_cell and key == ORIGINAL_POSITION_COLUMN)
        else:
            self.element(parent, key, value, chunks)

    def obsm_element(self, parent: Any, key: str, value: np.ndarray | ObsmTable, obs_index: np.ndarray) -> None:
        """One ``obsm`` element: an array of whole rows, or a table as a data
        frame of its columns indexed by the cells (``obs_index``, in the
        store's order), each column chunked as an obs column is."""
        if isinstance(value, ObsmTable):
            columns = {name: np.ascontiguousarray(value.values[:, at], dtype=np.float32) for at, name in enumerate(value.columns)}
            self.dataframe(parent, key, obs_index, columns, per_cell=True)
        else:
            self.array(parent, key, value, _row_chunks(value.shape))

    def dataframe(
        self,
        parent: Any,
        key: str,
        index: np.ndarray,
        columns: Mapping[str, Any],
        *,
        opening: bool = False,
        opening_categories: bool = False,
        per_cell: bool = False,
    ) -> None:
        """A dataframe; ``opening``: its index is read when the file opens (the gene
        names); ``opening_categories``: so are its categorical columns' labels (the
        web app lists every obs field's categories as it opens); ``per_cell``: one row
        per cell (obs), every column and the index chunked by :data:`CELL_CHUNK_ELEMENTS`."""
        group = self.group(
            parent,
            key,
            {
                **_encoding("dataframe", "0.2.0"),
                "_index": "_index",
                "column-order": list(columns),
            },
        )
        index_chunks = _cell_chunks(len(index)) if per_cell else _vector_chunks(len(index), WHOLE_CHUNK_ELEMENTS)
        self.element(group, "_index", index, index_chunks, opening=opening)
        for name, value in columns.items():
            self.column(group, name, value, opening_categories=opening_categories, per_cell=per_cell)

    def sparse_pointers(
        self,
        parent: Any,
        key: str,
        matrix: GeneMajor | sparse.csc_matrix | sparse.csr_matrix,
        *,
        opening: bool = False,
        says: Mapping[str, Any] = MappingProxyType({}),
    ) -> Any:
        """A sparse matrix's group, ``says`` among its attributes, and its ``indptr``; :meth:`sparse_entries` writes the rest."""
        kind = "csc_matrix" if matrix.format == "csc" else "csr_matrix"
        group = self.group(
            parent, key, {**_encoding(kind, "0.1.0"), "shape": [int(extent) for extent in matrix.shape], **says}
        )
        self.array(
            group,
            "indptr",
            matrix.indptr,
            _vector_chunks(len(matrix.indptr), WHOLE_CHUNK_ELEMENTS),
            dtype=_index_dtype(matrix),
            encoded=False,
            opening=opening,
        )
        return group

    def sparse_entries(
        self, group: Any, matrix: GeneMajor | sparse.csc_matrix | sparse.csr_matrix, *, sliced: bool
    ) -> None:
        """A sparse matrix's ``data`` and ``indices``.

        Each array's chunks lie together, in order: a whole-matrix read is a
        few long ranges. (Alternating the two arrays' chunks would put a
        gene's two ranges side by side, but make reading one array alone
        fetch the other too; measured:
        09_cellucid_ready_anndata_specification.md.) The values of the
        expression matrix (``sliced``) are not shuffled (module docstring).
        """
        chunks = _vector_chunks(matrix.nnz, SLICED_CHUNK_ELEMENTS if sliced else WHOLE_CHUNK_ELEMENTS)
        self.array(group, "data", matrix.data, chunks, encoded=False, shuffle=not sliced)
        self.array(group, "indices", matrix.indices, chunks, dtype=_position_dtype(matrix), encoded=False)

    def write(self, elements: Elements) -> None:
        """Every element, in the order an ``.h5ad`` then holds their values.

        In an ``.h5ad`` everything is declared first (class docstring), so
        the metadata and every attribute come first; then what opening
        reads -- ``uns`` (but its stored outlier quantiles), the gene names
        (the ``var`` index), the pointers of a sparse ``X`` and the labels of
        every categorical ``obs`` column -- so it sits together right after
        them; then the other values in the order declared, the bulk of ``X``
        last, and after it each layer's. (A Zarr store keeps each chunk in
        its own file or entry, in any order, and is written as declared.)
        """
        root = self.root
        root.attrs.update(_encoding("anndata", "0.1.0"))
        self.uns(root, "uns", elements.uns)
        self.dataframe(root, "var", elements.var_index, elements.var, opening=True)
        x = elements.x
        x_group = (
            None
            if x is None or isinstance(x, np.ndarray)
            else self.sparse_pointers(root, "X", x, opening=True, says=elements.x_says)
        )
        self.dataframe(root, "obs", elements.obs_index, elements.obs, opening_categories=True, per_cell=True)
        obsm = self.dict_group(root, "obsm")
        for key, values in elements.obsm.items():
            self.obsm_element(obsm, key, values, elements.obs_index)
        obsp = self.dict_group(root, "obsp")
        for key, matrix in elements.obsp.items():
            self.sparse_entries(self.sparse_pointers(obsp, key, matrix), matrix, sliced=False)
        varm = self.dict_group(root, "varm")
        if isinstance(x, GeneMajor) and x.prefix_counts is not None:
            # One column per level, each read whole when a subsample opens.
            counts = x.prefix_counts
            self.array(varm, PREFIX_COUNTS_KEY, counts, (max(1, min(counts.shape[0], WHOLE_CHUNK_ELEMENTS)), 1))
        self.dict_group(root, "varp")
        layers = self.dict_group(root, "layers")
        if isinstance(x, np.ndarray):
            self.array(root, "X", x, _strip_chunks(x.shape), shuffle=False)
            root["X"].attrs.update(elements.x_says)
        elif x is not None:
            self.sparse_entries(x_group, x, sliced=True)
        for name, (layer, says) in elements.layers.items():
            if isinstance(layer, np.ndarray):
                self.array(layers, name, layer, _strip_chunks(layer.shape), shuffle=False)
                layers[name].attrs.update(says)
            else:
                self.sparse_entries(self.sparse_pointers(layers, name, layer, says=says), layer, sliced=True)
        self.flush()

    def flush(self) -> None:
        """Write the values of an ``.h5ad`` declared so far: what opening reads, then the rest.

        Each array is flushed as soon as it is written: HDF5 keeps chunks
        smaller than its chunk cache until their dataset is flushed or
        closed, and places them only then; the metadata declared so far is
        flushed first, for the same reason. (A Zarr store has nothing left
        to write.)
        """
        if self.kind == "h5ad":
            self.root.file.flush()
        for dataset, produce in [*self._opening_fills, *self._fills]:
            values = produce()
            if not _write_chunks_in_parallel(dataset, values, self.still_written):
                dataset[...] = values
            dataset.flush()
            self.still_written()
        self._opening_fills.clear()
        self._fills.clear()


def _chunk_bytes(values: np.ndarray, start: tuple[int, ...], chunks: tuple[int, ...], dtype: np.dtype, shuffle: bool) -> bytes:
    """One HDF5 chunk as its gzip (and shuffle) filters store it.

    The chunk's values in C order, at the dataset's type, padded with zeros
    (the fill value) to the whole chunk at the array's edge, as HDF5 stores an
    edge chunk; byte-shuffled as HDF5's shuffle filter does (every value's
    first byte, then every second byte, ...); deflated as HDF5's deflate
    filter does (a zlib stream at :data:`DEFLATE_LEVEL`).
    """
    import zlib

    selection = tuple(slice(first, first + size) for first, size in zip(start, chunks, strict=True))
    block = np.asarray(values[selection], dtype=dtype)
    if block.shape != chunks:
        padded = np.zeros(chunks, dtype=dtype)
        padded[tuple(slice(0, size) for size in block.shape)] = block
        block = padded
    raw = np.ascontiguousarray(block).view(np.uint8)
    if shuffle and dtype.itemsize > 1:
        raw = np.ascontiguousarray(raw.reshape(-1, dtype.itemsize).T)
    return zlib.compress(raw.tobytes(), DEFLATE_LEVEL)


def _write_chunks_in_parallel(dataset: Any, values: Any, still_written: Callable[[], None]) -> bool:
    """Write a numeric ``.h5ad`` array's chunks, compressed on every CPU this process may use.

    HDF5 compresses the chunks of a write one after the other on the calling
    thread, where deflating the values is most of the time ``prepare()``
    takes. Each chunk is compressed here, as HDF5's own filters would
    (:func:`_chunk_bytes`), by a pool of a thread for each CPU this process
    may use (:func:`cellucid._scratch.usable_cpu_count`) -- zlib releases the
    interpreter lock while it deflates -- and stored with
    HDF5's direct chunk write, in grid order, so the file's layout is what
    HDF5 writes. Returns False for an array this does not apply to (text, a
    scalar, an unchunked or otherwise filtered array), which the caller
    writes itself.
    """
    from concurrent.futures import ThreadPoolExecutor
    from itertools import product

    if not isinstance(values, np.ndarray) or values.dtype.kind not in "biuf":
        return False
    chunks = dataset.chunks
    if chunks is None or dataset.compression != "gzip" or dataset.compression_opts != DEFLATE_LEVEL:
        return False
    if dataset.scaleoffset is not None or dataset.fletcher32 or values.shape != dataset.shape:
        return False
    dtype = np.dtype(dataset.dtype)
    shuffle = bool(dataset.shuffle)
    grid = [range(0, length, size) for length, size in zip(dataset.shape, chunks, strict=True)]
    starts = product(*grid)
    workers = usable_cpu_count()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        # A window of chunks in flight, written in order as each completes:
        # memory holds a few chunks per thread, never the compressed array.
        pending: list[tuple[tuple[int, ...], Any]] = []
        for start in starts:
            pending.append((start, pool.submit(_chunk_bytes, values, start, chunks, dtype, shuffle)))
            if len(pending) >= 4 * workers:
                first, future = pending.pop(0)
                dataset.id.write_direct_chunk(first, future.result(), 0)
                still_written()
        for first, future in pending:
            dataset.id.write_direct_chunk(first, future.result(), 0)
    return True


def _index_dtype(matrix: GeneMajor | sparse.csc_matrix | sparse.csr_matrix) -> type[np.signedinteger[Any]]:
    """``indptr``: int32 unless the matrix holds 2^31 stored values or more."""
    return np.int64 if matrix.nnz >= 2**31 else np.int32


def _position_dtype(matrix: GeneMajor | sparse.csc_matrix | sparse.csr_matrix) -> type[np.signedinteger[Any]]:
    """``indices``: int32 unless the axis they index (a CSC matrix's rows) has 2^31 entries.

    Decided by the axis, not by the stored-value count: a matrix of more than
    2^31 values over a few million cells keeps 4-byte row positions, half the
    bytes of the second-largest array on disk and over the network, where
    scipy would widen them with ``indptr``. Every reader takes each array's
    own type (anndata, the web app's reader).
    """
    axis = matrix.shape[0] if matrix.format == "csc" else matrix.shape[1]
    return np.int64 if axis > np.iinfo(np.int32).max else np.int32


# =============================================================================
# The store, and its placement
# =============================================================================


def _write_root(
    root: Any,
    kind: Literal["h5ad", "zarr"],
    zarr_format: int | None,
    content: Elements | StoreContent,
    still_written: Callable[[], None],
) -> None:
    if isinstance(content, Elements):
        _Writer(root, kind, zarr_format, still_written).write(content)
    else:
        content.write(root, kind, zarr_format, still_written)


#: The user block an ``.h5mu`` starts with: mudata reads its first bytes
#: (``MuData``) to recognize the file, and the HDF5 signature follows it.
H5MU_USERBLOCK_BYTES = 512


def _h5mu_header() -> bytes:
    """The text of an ``.h5mu``'s user block, as mudata writes it, naming this writer."""
    from importlib.metadata import version

    return f"MuData (format-version=0.1.0;creator=cellucid;creator-version={version('cellucid')})".encode()


#: The bytes HDF5 stores a variable-length string in within a chunk: its length and its place in a heap.
VLEN_STRING_BYTES = 16


class _FileUnderHDF5(io.FileIO):
    """The file HDF5 writes an ``.h5ad`` through, which keeps what the disk
    refuses (:attr:`refused`) and tells HDF5 every write was made.

    HDF5 cannot close a file it could not write: it keeps the file's objects
    and writes to them again at a garbage collection or at the end of the
    process, which ends the process with a segmentation fault, a notebook and
    all it holds with it. So the refusal is ours to raise
    (:meth:`still_written`), between two of HDF5's calls, and HDF5 closes a
    file that is thrown away. HDF5 may read back what was not written before
    that, and fail on it with words of its own: the refusal is the reason
    whatever the block raises.
    """

    def __init__(self, path: Path) -> None:
        super().__init__(path, "w+b")
        self.refused: OSError | None = None

    def still_written(self) -> None:
        if self.refused is not None:
            raise self.refused

    def __exit__(self, kind: type[BaseException] | None, error: BaseException | None, trace: TracebackType | None) -> None:
        super().__exit__(kind, error, trace)
        if error is None or isinstance(error, Exception):
            self.still_written()

    def write(self, data: Any) -> int:
        rest = memoryview(data).cast("B")
        size = len(rest)
        while len(rest) and self.refused is None:
            try:
                # A system writes at most 2 GiB in one call.
                rest = rest[super().write(rest) :]
            except OSError as error:
                self.refused = error
        return size

    def truncate(self, size: int | None = None) -> int:
        if self.refused is None:
            try:
                return super().truncate(size)
            except OSError as error:
                self.refused = error
        return size or 0


def _write_h5ad(path: Path, content: Elements | StoreContent, *, mudata: bool = False) -> None:
    """An ``.h5ad`` that opens with one read of its start.

    Every group and array is declared before any value is written
    (:class:`_Writer`), so the metadata -- object headers, attributes, chunk
    indexes -- lies together at the start of the file, the attributes'
    strings after it; scattered between the arrays, as HDF5 places what is
    declared as it is written, opening a file would wait one round trip per
    level of its tree. Then come the values opening reads: ``uns`` (but its outlier
    quantiles), the gene names, the pointers of ``X`` and the labels of every
    categorical ``obs`` column -- where the web app's first request of the
    file (``HEAD_BYTES``, 512 KiB) reaches them
    (measured: 09_cellucid_ready_anndata_specification.md).
    File format 1.10 (``libver``) stores a single chunk's address in its
    dataset's header and the chunks of a fixed-size array in one fixed array
    index, so no chunk needs an index read of its own; HDF5 1.10 and later
    (h5py, anndata, rhdf5, hdf5r, h5wasm) read it. (HDF5's paged file space
    gathers the metadata too, but scatters each array's chunks over pages
    shared with the others, which multiplies the requests of a whole-matrix
    read.)

    An ``.h5mu`` (``mudata``) is the same HDF5 file after a user block of
    :data:`H5MU_USERBLOCK_BYTES` holding :func:`_h5mu_header`.
    """
    import h5py

    with _FileUnderHDF5(path) as written, h5py.File(
        written, "w", libver=("v110", "v110"), userblock_size=H5MU_USERBLOCK_BYTES if mudata else 0
    ) as file:
        _write_root(file, "h5ad", None, content, written.still_written)
    if mudata:
        header = _h5mu_header()
        with path.open("r+b") as file:
            file.write(header + b"\0" * (H5MU_USERBLOCK_BYTES - len(header)))


def _write_zarr(store: Any, content: Elements | StoreContent, zarr_format: Literal[2, 3]) -> None:
    """Write ``content`` as a Zarr store into ``store``: a folder's path, or a
    zarr store (:class:`_SpooledEntries` behind a ``.zarr.zip``)."""
    import anndata
    import zarr

    root = zarr.open_group(store, mode="w", zarr_format=zarr_format)
    # Every array unsharded: one chunk is one file, read with one request.
    # Every chunk stored, one that holds only the fill value too (as
    # cellucid-r and the served store write them), which each array says
    # (EVERY_CHUNK_STORED): zarr-python leaves it out by default, and then a
    # chunk lost on the way to a reader looks like one left out. A web host
    # answers a chunk left out with 404, which the browser reports as an
    # error (the priority seed of 0 at every opening), and leaving it out
    # saves no request: a reader asks for it either way.
    with anndata.settings.override(auto_shard_zarr_v3=False), zarr.config.set({"array.write_empty_chunks": True}):
        _write_root(root, "zarr", zarr_format, content, lambda: None)
    # A browser cannot list a folder: the consolidated metadata is how it
    # learns every array and group with one request. zarr-python warns that
    # consolidated metadata is not yet in the v3 specification; the web app
    # and anndata both read it.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Consolidated metadata is currently not part")
        zarr.consolidate_metadata(store, zarr_format=zarr_format)


def _write_zarr_folder(path: Path, content: Elements | StoreContent, zarr_format: Literal[2, 3]) -> None:
    """Write ``content`` into the folder ``path``. zarr writes chunks side by
    side and raises at the first that fails, the others still being written:
    a write that fails ends with the last of them, so the folder can be
    removed whole."""
    from zarr.core.buffer import Buffer
    from zarr.core.sync import sync
    from zarr.storage import LocalStore

    class Folder(LocalStore):
        def __init__(self, root: Path) -> None:
            super().__init__(root)
            self._ended = False
            self._under_way: set[asyncio.Future[None]] = set()

        # Runs in zarr's one event loop, as every method of a store does.
        async def _written(self, writing: Coroutine[Any, Any, None]) -> None:
            if self._ended:
                writing.close()
                raise asyncio.CancelledError
            write = asyncio.ensure_future(writing)
            self._under_way.add(write)
            try:
                await write
            finally:
                self._under_way.discard(write)

        async def set(self, key: str, value: Buffer) -> None:
            await self._written(super().set(key, value))

        async def set_if_not_exists(self, key: str, value: Buffer) -> None:
            await self._written(super().set_if_not_exists(key, value))

        async def end(self) -> None:
            self._ended = True
            await asyncio.gather(*self._under_way, return_exceptions=True)

    store = Folder(path)
    try:
        _write_zarr(store, content, zarr_format)
    except BaseException:
        sync(store.end())
        raise


class _SpooledEntries(MutableMapping[str, Any]):
    """The entries of a Zarr store bound for a ``.zarr.zip``, as zarr's
    ``MemoryStore`` holds them: the metadata documents in memory (zarr reads
    and rewrites them while it writes), every chunk appended to one spool
    file as it arrives, by its offset and length. zarr writes an array's
    chunks concurrently, in no fixed order, so the archive is written once
    the store is complete (:func:`_zip_store`), in :func:`_zip_order`; and a
    store of thousands of chunks is two files on the target's filesystem, not
    a folder of thousands of small ones (on a network filesystem each file
    costs a round trip to its metadata server)."""

    def __init__(self, spool: Path) -> None:
        self._spool = spool.open("w+b")
        self._documents: dict[str, bytes] = {}
        self._chunks: dict[str, tuple[int, int]] = {}
        self._end = 0
        # zarr may store chunks from several threads, and the spool has one
        # position: a chunk is written, and read, whole under the lock.
        self._lock = threading.Lock()

    def close(self) -> None:
        self._spool.close()

    def __getitem__(self, key: str) -> Any:
        from zarr.core.buffer import default_buffer_prototype

        return default_buffer_prototype().buffer.from_bytes(self.bytes_of(key))

    def bytes_of(self, key: str) -> bytes:
        """One entry's bytes."""
        if key in self._documents:
            return self._documents[key]
        with self._lock:
            offset, length = self._chunks[key]
            self._spool.seek(offset)
            return self._spool.read(length)

    def size_of(self, key: str) -> int:
        return len(self._documents[key]) if key in self._documents else self._chunks[key][1]

    def __setitem__(self, key: str, value: Any) -> None:
        data = value.to_bytes()
        if key.rsplit("/", 1)[-1] in ZARR_METADATA_NAMES:
            with self._lock:
                self._documents[key] = data
            return
        with self._lock:
            self._spool.seek(self._end)
            self._spool.write(data)
            self._chunks[key] = (self._end, len(data))
            self._end += len(data)

    def __delitem__(self, key: str) -> None:
        if key in self._documents:
            del self._documents[key]
        else:
            del self._chunks[key]

    def __contains__(self, key: object) -> bool:
        return key in self._documents or key in self._chunks

    def __iter__(self) -> Iterator[str]:
        return iter([*self._documents, *self._chunks])

    def __len__(self) -> int:
        return len(self._documents) + len(self._chunks)

    def clear(self) -> None:
        self._documents.clear()
        self._chunks.clear()


def _zip_order(keys: Iterable[str]) -> list[str]:
    """The keys of a store in the order a ``.zarr.zip`` holds them.

    The chunks first, then the metadata documents, the consolidated metadata
    last: a reader opening the archive reads its end -- the central directory
    -- and with it the documents that describe the store, so it opens with
    one read. The chunks of an array follow one another in their grid order.
    """

    def order(key: str) -> tuple[Any, ...]:
        parts = tuple(key.split("/"))
        if parts[-1] in ZARR_METADATA_NAMES:
            consolidated = len(parts) == 1
            return (1, consolidated, parts)
        # A chunk: its array's path, then its grid position in numbers
        # ("X/data/10" after "X/data/9"). Format 3 keys a chunk "c/<i>/<j>"
        # under its array ("c" alone for a scalar), format 2 "<i>.<j>".
        for at in range(len(parts) - 1, -1, -1):
            if parts[at] == "c" and all(part.isdigit() for part in parts[at + 1 :]):
                array, position = parts[:at], tuple(int(part) for part in parts[at + 1 :])
                break
        else:
            array, position = parts[:-1], tuple(int(part) for part in parts[-1].split("."))
        return (0, array, position)

    return sorted(keys, key=order)


def _zip_store(entries: _SpooledEntries, archive: Path) -> None:
    """Pack a complete store into one stored ZIP whose top level is the store.

    Entries are stored, not deflated: every chunk is compressed already, and a
    stored entry is read with one range request at its offset. They are in
    :func:`_zip_order`. The bytes depend on the entries alone, as cellucid-r's
    writer makes them: every timestamp is 1980-01-01 00:00 and every entry a
    0644 regular file.
    """
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_STORED, allowZip64=True) as file:
        for key in _zip_order(entries):
            entry = zipfile.ZipInfo(key, _ZIP_EPOCH)
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            entry.file_size = entries.size_of(key)
            with file.open(entry, "w") as writer:
                writer.write(entries.bytes_of(key))


def _remove(path: Path) -> None:
    if path.is_dir() and not path.is_symlink():
        shutil.rmtree(path)
    elif path.exists() or path.is_symlink():
        path.unlink()


#: What a writer keeps beside its target: the output being written
#: (``partial``; a ``.zarr.zip``'s is a folder that also holds the spool of
#: its chunks, :class:`_SpooledEntries`), and the output it replaces, moved
#: aside (``replaced``).
_BESIDE = ("partial", "replaced")


def _beside(target: Path, owner: str, kind: str) -> Path:
    """What the process ``owner`` (:func:`.._owners.owner_tag`) keeps beside
    ``target`` as ``kind`` (:data:`_BESIDE`): ``.<name>.<owner>.<kind>``. Every
    such name is made here, and :func:`_settle_staging` finds the ones
    made here and those cellucid-r makes (``R/output.R``)."""
    return target.with_name(f".{target.name}.{owner}.{kind}")


def _settle_staging(target: OutputTarget) -> None:
    """What a writer killed before it finished (its process known to have
    ended: :func:`.._owners.owner_gone`) left beside the target, settled: the
    store it had moved aside (``replaced``) is put back when nothing is at the
    target, being the only one, and everything else is removed. What cannot be
    moved or removed (another user's) is left: it is in no one's way."""
    for entry in list(target.path.parent.iterdir()):
        owner, _, kind = entry.name.removeprefix(f".{target.path.name}.").rpartition(".")
        if kind not in _BESIDE or entry.name != _beside(target.path, owner, kind).name or not owner_gone(owner):
            continue
        with suppress(OSError):
            if kind == "replaced" and not (target.path.exists() or target.path.is_symlink()):
                os.replace(entry, target.path)
            else:
                _remove(entry)


def _put_in_place(output: Path, target: Path, replaced: Path) -> None:
    """Move the finished ``output`` to ``target``.

    A file takes the place of a file in one step: whatever happens, the old or
    the new one is there. A folder cannot be moved over one that holds
    something, so the old one is moved aside (``replaced``) first, and put back
    when the new one cannot take its place -- by the next writer
    (:func:`_settle_staging`) when the process ends between the two. A file
    keeps the access of the one it replaces; a folder's many have the
    process's umask."""
    if not output.is_dir():
        with moved(target):
            keep_access(target, output)
            os.replace(output, target)
        return
    if not (target.exists() or target.is_symlink()):
        with moved(target):
            os.replace(output, target)
        return
    with moved(target):
        os.replace(target, replaced)
        try:
            os.replace(output, target)
        except BaseException:
            os.replace(replaced, target)
            raise


@contextmanager
def _staged(target: OutputTarget) -> Iterator[Path]:
    """Where to write the output beside its target, moved into place once
    complete: everything the writer makes is in the one staging it names."""
    target.path.parent.mkdir(parents=True, exist_ok=True)
    _settle_staging(target)
    staging, replaced = (_beside(target.path, owner_tag(), kind) for kind in _BESIDE)
    for leftover in (staging, replaced):
        _remove(leftover)
    output = staging
    try:
        with write_refusals(target.path, target.path.parent):
            if target.zipped:
                staging.mkdir()
                output = staging / target.path.name
            yield output
        _put_in_place(output, target.path, replaced)
    except BaseException:
        # Why the store could not be written is what is told, whatever becomes
        # of its staging: what cannot be removed now, the next writer removes.
        shutil.rmtree(staging, ignore_errors=True)
        with suppress(OSError):
            _remove(staging)
        raise
    for leftover in (replaced, staging):
        try:
            _remove(leftover)
        except OSError as error:
            warnings.warn(
                f"{target.path} is written, but {leftover}, which nothing needs any more, could not be removed ({error}): remove it yourself.",
                UserWarning, stacklevel=2,
            )


def write_store(target: OutputTarget, content: Elements | StoreContent) -> None:
    """Write ``content`` to ``target``, replacing what was there only once complete."""
    with _staged(target) as output:
        if target.kind in ("h5ad", "h5mu"):
            _write_h5ad(output, content, mudata=target.kind == "h5mu")
            return
        assert target.zarr_format is not None
        if not target.zipped:
            _write_zarr_folder(output, content, target.zarr_format)
            return
        from zarr.storage import MemoryStore

        entries = _SpooledEntries(output.with_name("chunks"))
        try:
            _write_zarr(MemoryStore(store_dict=entries), content, target.zarr_format)
            _zip_store(entries, output)
        finally:
            entries.close()
