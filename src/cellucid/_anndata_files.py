"""
The AnnData stores a Cellucid server hands to the browser, byte for byte.

The web app reads ``.h5ad`` files and Zarr stores itself, with HTTP range
requests: only the bytes a view needs cross the wire, the gene index of a
row-major matrix is built once in the browser, and many genes are read in one
batch. A server therefore never computes a payload. It names the store, says
what it is, and serves its bytes:

- an ``.h5ad`` file, or a Zarr store packed into one ``.zip``, is one file read
  with ``Range`` requests;
- a Zarr store folder is read key by key; a key that does not exist is a 404,
  which a Zarr reader takes as "absent" (an unwritten chunk is its fill value,
  unless its array says every chunk is stored: then it is missing).
  A browser cannot list a folder, so the store must carry consolidated
  metadata; when it does not, the server builds it in memory from the store's
  own metadata files and answers it in place of the missing document.

This module classifies a path by the input format registry the web app
reads too (``input_formats.json``: the same names, signatures and folder
markers, byte for byte the web app's ``tests/fixtures/input-formats.json``),
reads the little a server reports and checks
before it binds (the cell and gene counts and the names of the stored
elements -- metadata only, never an array), finds arrays stored with a codec
the browser's reader does not decode, and builds missing consolidated
metadata. (An AnnData or MuData object, and a file not in priority order, are
served by :mod:`cellucid._served_store`.)

An HDF5 file is opened here alone (:func:`open_hdf5`). HDF5 lets a file name
other files as the place of its data, which its library opens unasked, and a
downloaded file could so bring what else is on this computer into the viewer
and to an agent: a file that does is refused, as the browser's reader refuses
such an element.
"""

from __future__ import annotations

import json
import math
import os
import re
import zipfile
from collections.abc import Callable, Collection, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from functools import cache, lru_cache
from importlib import resources
from itertools import product
from pathlib import Path, PurePosixPath
from typing import TYPE_CHECKING, Any, Literal
from urllib.parse import quote, urlparse

from ._addresses import CELLUCID_WEB_URL
from ._contracts import ArgumentError
from ._file_versions import path_version
from ._plural import plural

if TYPE_CHECKING:
    import anndata

AnnDataLayout = Literal["file", "zip", "folder"]

#: The version of ``input_formats.json`` this module reads.
INPUT_FORMATS_SCHEMA = 1


@cache
def input_formats() -> dict[str, Any]:
    """The input format registry: the formats Cellucid reads, by id.

    The packaged ``input_formats.json`` is byte for byte the web app's
    ``tests/fixtures/input-formats.json`` (and cellucid-r's copy): the name
    endings of each format and layout, the container signatures and the
    folder markers. ``cellucid serve`` names a store with the same format id
    (``kind``) the browser's reader uses.
    """
    document: dict[str, Any] = json.loads(
        resources.files("cellucid").joinpath("input_formats.json").read_text("utf-8")
    )
    if document.get("schema") != INPUT_FORMATS_SCHEMA:
        raise RuntimeError(
            f"input_formats.json has schema {document.get('schema')!r}; "
            f"this package reads schema {INPUT_FORMATS_SCHEMA}."
        )
    return document


def cellucid_file_of_name(name: str) -> dict[str, Any] | None:
    """Which of Cellucid's own files a name is (the registry's ``cellucidFiles``:
    ``id``, ``label``, ``names``, ``said``), or None (``cellucidFileOfName``).

    They are not datasets: a library file goes to the web app's My datasets,
    a session file to its dataset (or :func:`cellucid.read_session`).
    """
    lower = name.lower()
    entry: dict[str, Any]
    for entry in input_formats()["cellucidFiles"]:
        if any(lower.endswith(ending) for ending in entry["names"]):
            return entry
    return None


def _format_of_name(name: str, layouts: tuple[str, ...]) -> tuple[dict[str, Any], str] | None:
    """The format and layout whose longest name ending ``name`` ends with."""
    lower = name.lower()
    best: tuple[dict[str, Any], str, str] | None = None
    for entry in input_formats()["formats"]:
        for layout in layouts:
            for ending in entry["names"].get(layout, []):
                if lower.endswith(ending) and (best is None or len(ending) > len(best[2])):
                    best = (entry, layout, ending)
    return None if best is None else (best[0], best[1])


def name_without_ending(name: str, *, folder: bool) -> str | None:
    """A dataset's name without the ending of its format (``pbmc`` of
    ``pbmc.zarr.zip``), or None where the name says no format."""
    named = _format_of_name(name, ("folder",) if folder else ("file", "zip"))
    return None if named is None else name[: -len(_name_ending(name, *named))]


def ends_as_a_dataset(name: str) -> bool:
    """Whether a name ends as a dataset's file, archive or folder does."""
    return _format_of_name(name, ("file", "zip", "folder")) is not None


def _layout_of_head(head: bytes) -> tuple[str, str] | None:
    """The layout and container a file's first bytes carry the signature of."""
    for signature in input_formats()["signatures"]:
        magic = bytes.fromhex(signature["hex"])
        for offset in signature["offsets"]:
            if head[offset : offset + len(magic)] == magic:
                return signature["layout"], signature["container"]
    return None


def _format_of_container(container: str, layout: str) -> dict[str, Any]:
    """The format a container holds when it arrives in ``layout`` and nothing else tells.

    The registry's first such format: an AnnData (``h5ad`` for HDF5, AnnData
    Zarr for Zarr).
    """
    entry: dict[str, Any]
    for entry in input_formats()["formats"]:
        if entry["container"] == container and layout in entry["names"]:
            return entry
    raise ValueError(f"No input format is a {container} container in a {layout} layout.")


_LAYOUT_NOUNS = {"file": "file", "zip": "archive"}


def openable_files_text() -> str:
    """The single files Cellucid opens, as a message names them: "an .h5ad
    file, a .loom file, ... or a .zarr.zip archive" -- the web app's
    ``openableNamesText({layouts: ['file', 'zip']})`` (``data/input-formats.js``),
    one phrase per format and layout by its usual name endings (each that
    stands alone, shortest first, joined by ``/``: ``.rda/.robj/.rdata``; ``.rds``,
    never the compressed copy's ``.rds.gz``; ``.zip`` left out beside
    ``.zarr.zip``, which ends with it), a format recognized only to be
    refused (h5Seurat) left out. cellucid-r's
    ``.openable_files_text()`` says the same."""
    formats = input_formats()["formats"]
    single = [ending for entry in formats for layout in ("file", "zip") for ending in entry["names"].get(layout, [])]

    def stands_alone(ending: str) -> bool:
        last = ending[ending.rindex("."):]
        return last == ending or last in single

    phrases = []
    for layout in ("file", "zip"):
        for entry in formats:
            names = entry["names"].get(layout)
            if "refusal" in entry or not names:
                continue
            alone = [name for name in names if stands_alone(name)]
            kept = [name for name in alone if not any(other != name and other.endswith(name) for other in alone)]
            ending = "/".join(sorted(kept, key=lambda name: (len(name), name))) if kept else names[0]
            article = "an" if re.match(r"^\.(h5|r|[aeiou])", ending, re.IGNORECASE) else "a"
            phrases.append(f"{article} {ending} {_LAYOUT_NOUNS[layout]}")
    return phrases[0] if len(phrases) == 1 else f"{', '.join(phrases[:-1])} or {phrases[-1]}"

_ZARR_V2_ROOT_KEYS = (".zgroup", ".zattrs", ".zmetadata")
_ZARR_V2_METADATA_FILES = frozenset({".zgroup", ".zattrs", ".zarray"})
_ZARR_V3_METADATA_FILE = "zarr.json"


@dataclass(frozen=True)
class AnnDataStore:
    """One dataset on disk, as the server serves it: a file or a folder.

    Attributes
    ----------
    path
        The resolved file or folder.
    kind
        The input format id (``input_formats.json``): ``"h5ad"``, ``"zarr"``,
        ``"h5mu"``, ``"mudata-zarr"``, ``"spatialdata"``, ``"loom"``, ``"tenx-h5"``,
        ``"tenx-outs"``, ``"xenium-outs"``, ``"rds"``, ``"rda"``, ``"mtx"``, ...
    layout
        ``"file"`` (one file read as it is), ``"zip"`` (a zipped Zarr store)
        or ``"folder"`` (a Zarr store folder, or a folder of files such as a
        MatrixMarket folder or a Cell Ranger ``outs/``).
    zip_root
        For a zipped Zarr store, the folder inside the archive that holds the
        store (often the store's own name), ``""`` when it is the archive root.
    zarr_format
        For a Zarr store folder, 2 or 3.
    ending
        The name ending the format names the file by (``".rds.gz"``), which
        the served route keeps; ``""`` for a folder.
    files
        For a folder of files (not a Zarr store), the paths of its files
        relative to the folder, sorted: a browser cannot list a folder, so the
        server lists them.
    """

    path: Path
    kind: str
    layout: AnnDataLayout
    zip_root: str = ""
    zarr_format: int | None = None
    ending: str = ""
    files: tuple[str, ...] | None = None


#: The formats whose store is an AnnData (anndata's own layout).
ANNDATA_KINDS = frozenset({"h5ad", "zarr"})
#: The formats whose store is a MuData: a root of shared cells and ``mod/``.
MUDATA_KINDS = frozenset({"h5mu", "mudata-zarr"})


def _container_of(store: AnnDataStore) -> str:
    """The container (``hdf5``, ``zarr``, ``rds``, ``text``) a store's format is read with."""
    return str(_format_entry(store.kind)["container"])


def _format_entry(kind: str) -> dict[str, Any]:
    entry: dict[str, Any]
    for entry in input_formats()["formats"]:
        if entry["id"] == kind:
            return entry
    raise ValueError(f"Unknown input format {kind!r}.")


def _zip_store_root(path: Path) -> str | None:
    """Return the folder inside a ``.zip`` that holds a Zarr store, or None.

    The root is the shallowest folder holding a root metadata document.
    """
    try:
        with zipfile.ZipFile(path) as archive:
            names = archive.namelist()
    except (OSError, zipfile.BadZipFile) as error:
        if isinstance(error, OSError) and error.filename is not None:
            raise  # The operating system did not open it: that says nothing of the archive.
        raise ArgumentError("file-store-damaged", f"{path.name} is not a readable ZIP archive: {error}") from error
    roots: list[PurePosixPath] = []
    for name in names:
        member = PurePosixPath(name)
        if member.name in (*_ZARR_V2_ROOT_KEYS, _ZARR_V3_METADATA_FILE):
            roots.append(member.parent)
    if not roots:
        return None
    shallowest = min(roots, key=lambda parent: (len(parent.parts), str(parent)))
    return "" if str(shallowest) == "." else str(shallowest)


def _root_encoding(attributes: Mapping[str, Any]) -> str | None:
    """A root's ``encoding-type``, lower case (mudata 0.4 writes ``MuData``)."""
    value = attributes.get("encoding-type")
    text = value.decode() if isinstance(value, bytes) else value if isinstance(value, str) else None
    return None if text is None else text.lower()


def _zarr_root_attributes(read: Callable[[str], bytes | None]) -> dict[str, Any]:
    """The root group's attributes of a Zarr store, from its metadata; none where it cannot be read.

    ``read(key)`` returns the bytes of one store key, or None.
    """
    for key in (_ZARR_V3_METADATA_FILE, ".zattrs"):
        raw = read(key)
        if raw is None:
            continue
        try:
            document = json.loads(raw.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError):
            return {}
        attributes = document.get("attributes", {}) if key == _ZARR_V3_METADATA_FILE and isinstance(document, dict) else document
        return attributes if isinstance(attributes, dict) else {}
    return {}


def _zarr_kind(read: Callable[[str], bytes | None]) -> str:
    """``mudata-zarr`` for a MuData root, ``spatialdata`` for a SpatialData one, else the AnnData Zarr format.

    A SpatialData root says so (``spatialdata_attrs``), or it keeps tables and
    is no AnnData: the web app's rule (``views/spatialdata.js``). ``read(key)``
    returns the bytes of one store key, or None.
    """
    attributes = _zarr_root_attributes(read)
    if _root_encoding(attributes) == "mudata":
        return "mudata-zarr"

    def holds(name: str) -> bool:
        return any(read(f"{name}/{document}") is not None for document in (_ZARR_V3_METADATA_FILE, ".zgroup", ".zarray"))

    if "spatialdata_attrs" in attributes or (holds("tables") and not any(map(holds, ("obs", "var", "X")))):
        return "spatialdata"
    return str(_format_of_container("zarr", "folder")["id"])


def _outside_hdf5(file: Any) -> str | None:
    """The first element of an open HDF5 file whose data is in another file,
    in the web reader's words (``formats/hdf5/nodes.js``, ``read-plan.js``),
    or None. Every link is looked at and none followed, and no value is read."""
    import h5py

    def look(name: bytes, link: Any) -> str | None:
        path = f"/{name.decode('utf-8', 'surrogateescape')}"
        if link.type == h5py.h5l.TYPE_SOFT:
            return None  # A path in this file.
        if link.type == h5py.h5l.TYPE_EXTERNAL:
            elsewhere, inner = (part.decode("utf-8", "surrogateescape") for part in file.id.links.get_val(name))
            return f"{path} is an external link to '{inner}' in the file '{elsewhere}'; this reader reads one file at a time"
        if link.type != h5py.h5l.TYPE_HARD:
            return f"{path} is a user-defined link (type {link.type}), which this reader cannot follow"
        node = h5py.h5o.open(file.id, name)
        if not isinstance(node, h5py.h5d.DatasetID):
            return None
        made = node.get_create_plist()
        if made.get_external_count() > 0:
            return f"{path} keeps its data in separate external files, which this reader does not read"
        # "." is the file itself.
        if made.get_layout() == h5py.h5d.VIRTUAL and any(made.get_virtual_filename(at) != "." for at in range(made.get_virtual_count())):
            return f"{path} is a virtual dataset (its data is mapped from other datasets), which this reader does not read"
        return None

    said: str | None = file.id.links.visit(look, info=True)
    return said


@lru_cache(maxsize=64)
def _outside_hdf5_of(path: Path, version: tuple[int, str]) -> str | None:
    """:func:`_outside_hdf5` of one version of a file, looked through once."""
    import h5py

    with h5py.File(path, "r") as file:
        try:
            return _outside_hdf5(file)
        except (KeyError, RuntimeError, ValueError) as error:
            # A link or an object of it that cannot be looked at: the file is damaged, as one that does not open is.
            raise OSError(str(error)) from error


def require_one_file(path: Path) -> None:
    """Refuse an HDF5 file that keeps an element's data in another file
    (``file-hdf5-outside``), before a library that follows it reads it."""
    said = _outside_hdf5_of(path, path_version(path))
    if said is not None:
        raise ArgumentError("file-hdf5-outside", f"{path.name} is not read: {said}. Write it again with all its data in the one file.")


def open_hdf5(path: Path, **options: Any) -> Any:
    """An HDF5 file open for reading, all of whose data is in it (:func:`require_one_file`)."""
    import h5py

    require_one_file(path)
    return h5py.File(path, "r", **options)


def _hdf5_kind(path: Path, named: dict[str, Any]) -> str:
    """An HDF5 file's format: what its root says it is, else what its name says.

    anndata and mudata mark their root (``encoding-type``); Loom, Cell Ranger
    and h5Seurat files do not, so for those the name decides (the browser
    then checks the layout itself).
    """
    try:
        with open_hdf5(path) as file:
            encoding = _root_encoding(file.attrs)
    except OSError:
        # Not readable as HDF5 here: the browser, which reads it, says why.
        encoding = None
    if encoding == "anndata":
        return "h5ad"
    if encoding == "mudata":
        return "h5mu"
    return str(named["id"]) if named["container"] == "hdf5" else "h5ad"


def folder_format_of_paths(paths: list[str]) -> str | None:
    """The format of a folder from the paths of its files, or None.

    ``paths`` start with the folder's own name (``outs/analysis/...``). The
    web app's ``folderFormatOfPaths`` twin: a folder named as a format names
    one (``atlas.zarr``) is that format; else the first format, in registry
    order, with a marker file anywhere in it (``zarr.json``), or a file whose
    name matches one of its patterns, compared without case (a MatrixMarket
    matrix: ``matrix.mtx.gz``, ``GSE158055_covid19_counts.mtx.gz``,
    ``GSE119945_gene_count.txt.gz``).
    """
    split = [path.replace("\\", "/").split("/") for path in paths]
    for parts in split:
        for part in parts[:-1]:
            named = _format_of_name(part, ("folder",))
            if named is not None:
                return str(named[0]["id"])
    registry = input_formats()
    markers_of = registry["folderMarkers"]
    patterns_of = registry["folderMarkerPatterns"]
    leaves = {parts[-1] for parts in split}
    for entry in registry["formats"]:
        markers = markers_of.get(entry["id"])
        if markers is not None and any(marker in leaves for marker in markers):
            return str(entry["id"])
        patterns = patterns_of.get(entry["id"])
        if patterns is not None and any(
            re.search(pattern, leaf, re.IGNORECASE) is not None for leaf in leaves for pattern in patterns
        ):
            return str(entry["id"])
    return None


def _folder_files(root: Path) -> list[str]:
    """Every file below ``root``, relative to it, sorted; hidden entries skipped."""
    found: list[str] = []
    for directory, folders, files in os.walk(root):
        folders[:] = sorted(folder for folder in folders if not folder.startswith("."))
        relative = Path(directory).relative_to(root)
        for name in files:
            if name.startswith("."):
                continue
            path = Path(directory) / name
            if path.is_file():
                found.append((relative / name).as_posix())
    return sorted(found)


def _folders_named() -> str:
    labels = [
        f"{'an' if entry['label'][0] in 'AEIOU' else 'a'} {entry['label']}"
        for entry in input_formats()["formats"]
        if "folder" in entry["names"]
    ]
    return ", ".join(labels[:-1]) + f" or {labels[-1]}"


def classify_anndata_path(path: str | Path) -> AnnDataStore:
    """Classify one file or folder Cellucid opens, by the input format registry.

    The rules are the input format registry's (``input_formats.json``), as
    the web app applies them: a file is taken when its name ends as a format
    names it (``.h5ad``, ``.zarr.zip``, ``.h5mu``, ``.loom``, ``.h5``,
    ``.rds[.gz]``, ``.rda``/``.RData[.gz]``, ...), and is then what its first
    bytes say (an HDF5 file named ``.zip`` is an ``.h5ad``; an HDF5 root marked
    ``mudata`` is an ``.h5mu``), its name deciding where they carry no mark. A
    folder is a Zarr store by its root metadata (an AnnData, or a MuData by
    its root's ``encoding-type``), else what its files make it: a MatrixMarket
    folder, a Cell Ranger ``outs/``.

    Raises
    ------
    FileNotFoundError
        When nothing exists at ``path``, or it is an address
        (``https://``, ``s3://``): the message holds the web app's link to it.
    ArgumentError
        When ``path`` is none of the formats Cellucid reads
        (``argument-file-format``), one it recognizes but never opens (an
        h5Seurat file, ``argument-file-refused``: the message, the registry's
        ``refusal``, says how to convert it), or one of Cellucid's own files
        (a ``.cellucid-session`` or ``.cellucid-library`` file,
        ``argument-file-own``: its ``said`` sentence, what it is and where it
        goes). The words are the ones the web app and cellucid-r use for the
        same file.
    """
    resolved = Path(path).expanduser().resolve()
    if not resolved.exists():
        address = str(path)
        if urlparse(address).scheme in ("http", "https", "s3", "gs"):
            raise FileNotFoundError(
                f"{address} is an address, and a file or folder of this computer is opened here. Download it first, "
                f"or open it in the web app: {CELLUCID_WEB_URL}/?data={quote(address, safe='')}"
            )
        raise FileNotFoundError(f"Nothing exists at {resolved}.")
    own = cellucid_file_of_name(resolved.name)
    if own is not None:
        raise ArgumentError("argument-file-own", f"{resolved.name}: {own['said']}")
    if resolved.is_file():
        return _classify_file(resolved)
    if not resolved.is_dir():
        raise ArgumentError("argument-file-kind", f"A path Cellucid opens must be a file or a folder: {resolved}")
    if (resolved / _ZARR_V3_METADATA_FILE).is_file() or (resolved / ".zgroup").is_file():
        zarr_format = 3 if (resolved / _ZARR_V3_METADATA_FILE).is_file() else 2

        def read(key: str) -> bytes | None:
            candidate = resolved / key
            return candidate.read_bytes() if candidate.is_file() else None

        return AnnDataStore(
            resolved, _zarr_kind(read), "folder", zarr_format=zarr_format
        )
    files = _folder_files(resolved)
    kind = folder_format_of_paths([f"{resolved.name}/{file}" for file in files])
    if kind is None or _format_entry(kind)["container"] == "zarr":
        raise ArgumentError(
            "argument-folder-format",
            f"{resolved} is not a folder Cellucid reads: it is not a Zarr store (no "
            f"zarr.json or .zgroup at its root), and holds no file that makes it "
            f"{_folders_named()} (such as matrix.mtx.gz with barcodes.tsv.gz and "
            "features.tsv.gz, or filtered_feature_bc_matrix.h5)."
        )
    return AnnDataStore(resolved, kind, "folder", files=tuple(files))


def _compressed_copy_of(name: str) -> dict[str, Any] | None:
    """The format a gzip-compressed copy (``x.h5ad.gz``) is a copy of, or None.

    A copy of a file read in parts, as the web app's registry tells it
    (``compressedFormatOfName``): a format read as one stream names its
    compressed endings itself (``.rds.gz``).
    """
    if not name.lower().endswith(".gz"):
        return None
    named = _format_of_name(name[:-3], ("file", "zip"))
    return named[0] if named is not None and named[0].get("access") == "ranges" else None


def _classify_file(resolved: Path) -> AnnDataStore:
    named = _format_of_name(resolved.name, ("file", "zip"))
    compressed = _compressed_copy_of(resolved.name) if named is None else None
    if compressed is not None:
        # The browser reads a served file in parts; a gzip stream has none.
        raise ArgumentError(
            "argument-file-compressed",
            f"{resolved.name} is a gzip-compressed copy of {compressed['label']}: it cannot be "
            f"read in parts. Decompress it (gunzip {resolved.name}) and serve the "
            "decompressed file. The web app opens the compressed copy itself, from a "
            "link or from this computer, reading it whole once."
        )
    if named is None:
        raise ArgumentError("argument-file-format", f"{resolved} is not a file Cellucid opens ({openable_files_text()}).")
    entry, layout = named
    ending = _name_ending(resolved.name, entry, layout)
    width = max(
        max(signature["offsets"]) + len(signature["hex"]) // 2
        for signature in input_formats()["signatures"]
    )
    with resolved.open("rb") as file:
        sniffed = _layout_of_head(file.read(width))
    if sniffed is not None and (sniffed[0] != layout or sniffed[1] != entry["container"]):
        layout = sniffed[0]
        entry = _format_of_container(sniffed[1], layout)
    if layout == "zip":
        root = _zip_store_root(resolved)
        if root is None:
            raise ArgumentError(
                "argument-file-archive-store",
                f"{resolved.name} holds no Zarr store (no .zgroup, .zmetadata or "
                "zarr.json). A zipped AnnData store is the store folder "
                "written by adata.write_zarr, zipped."
            )
        prefix = f"{root}/" if root else ""
        with zipfile.ZipFile(resolved) as archive:
            members = set(archive.namelist())

            def read(key: str) -> bytes | None:
                name = f"{prefix}{key}"
                return archive.read(name) if name in members else None

            kind = _zarr_kind(read)
        return AnnDataStore(resolved, kind, "zip", zip_root=root, ending=".zarr.zip")
    kind = _hdf5_kind(resolved, entry) if entry["container"] == "hdf5" else str(entry["id"])
    refusal = _format_entry(kind).get("refusal")
    if refusal is not None:
        # A format the registry recognizes but Cellucid never opens (h5Seurat):
        # refused here, in the registry's words, rather than served for the
        # browser to refuse.
        raise ArgumentError("argument-file-refused", f"{resolved.name}: {refusal}")
    if entry["container"] == "hdf5":
        return AnnDataStore(resolved, kind, "file", ending=_route_ending(resolved, kind, ending))
    return AnnDataStore(resolved, kind, "file", ending=ending)


def _name_ending(name: str, entry: dict[str, Any], layout: str) -> str:
    lower = name.lower()
    endings = [ending for ending in entry["names"].get(layout, []) if lower.endswith(ending)]
    return max(endings, key=len) if endings else ""


def _route_ending(path: Path, kind: str, named_ending: str) -> str:
    """The ending the served route carries: the file's own when it names ``kind``."""
    entry = _format_entry(kind)
    own = _name_ending(path.name, entry, "file")
    return own or (entry["names"].get("file") or [named_ending])[0]


# =============================================================================
# What a store holds, from metadata alone
# =============================================================================


@dataclass(frozen=True)
class AnnDataContents:
    """The names and sizes of what one AnnData store holds.

    Read from metadata only: no array is read. ``obsm`` maps each key to its
    width (columns) when it is a 2-D array or a data frame the viewer shows as
    one (:func:`_frame_width`), and to None otherwise (another table, a 1-D
    array). For a MuData store the root describes the shared cells
    (``obs``, ``obsm``, ``obsp``) and the default modality's features, and
    ``modalities`` describes each modality.
    """

    n_obs: int
    n_vars: int
    obs_columns: frozenset[str]
    var_columns: frozenset[str]
    obsm: Mapping[str, int | None]
    obsp: frozenset[str]
    layers: frozenset[str]
    has_x: bool
    raw_var_columns: frozenset[str] | None
    #: The modalities of a multimodal store (MuData), by name, each described
    #: as its own AnnData; None for a store of one feature space.
    modalities: Mapping[str, AnnDataContents] | None = None


def _text(value: Any) -> str:
    return value.decode() if isinstance(value, bytes) else str(value)


def _text_list(value: Any) -> list[str]:
    if value is None:
        return []
    if isinstance(value, str | bytes):
        return [_text(value)]
    return [_text(item) for item in value]


def _is_group(node: Any) -> bool:
    return hasattr(node, "keys") and not hasattr(node, "dtype")


def _child(node: Any, key: str) -> Any | None:
    try:
        return node.get(key)
    except (KeyError, TypeError, AttributeError):
        return None


def _dataframe(node: Any, label: str) -> tuple[int, frozenset[str]]:
    """The row count and column names of one stored dataframe.

    A current dataframe is a group whose ``_index`` attribute names its index
    array; the columns are its ``column-order`` plus any column stored but not
    listed there (as SeuratDisk writes), the same columns the browser's reader
    shows. Before anndata 0.7 a dataframe was one compound dataset whose fields
    are its columns.
    """
    if node is None:
        raise ArgumentError("file-breaks-format", f"The AnnData store has no {label} table.")
    if not _is_group(node):
        names = tuple(getattr(node.dtype, "names", None) or ())
        return int(node.shape[0]), frozenset(name for name in names if name != "index")
    index_key = _text(node.attrs.get("_index", "_index"))
    index = _child(node, index_key)
    if index is None or not hasattr(index, "shape"):
        raise ArgumentError("file-breaks-format", f"The AnnData store's {label} table has no index array {index_key!r}.")
    columns = set(_text_list(node.attrs.get("column-order")))
    columns.update(key for key in node if key not in (index_key, "__categories"))
    return int(index.shape[0]), frozenset(columns)


def _obs_fields(root: Any) -> tuple[int, frozenset[str]]:
    """The cell count and the columns of ``obs`` that are fields, as the viewer lists them: the cells' original
    positions, which a file in priority order holds beside them, are none."""
    from .prepare_data._priority import ORIGINAL_POSITION_COLUMN

    n_obs, columns = _dataframe(_child(root, "obs"), "obs")
    return n_obs, columns - {ORIGINAL_POSITION_COLUMN}


def _frame_width(key: str, frame: Any) -> int | None:
    """The width of the data frame ``obsm[key]`` where the viewer opens on it as on an array: every column is an
    array of numbers and the key names an embedding (``data_mapping.obsm_entries``: an ``X_umap`` written from an
    R data frame). None for any other."""
    from .data_mapping import names_embedding

    columns = [_child(frame, name) for name in _text_list(frame.attrs.get("column-order"))]
    numeric = all(getattr(getattr(column, "dtype", None), "kind", None) in ("i", "u", "f") for column in columns)
    return len(columns) if columns and numeric and names_embedding(key) else None


def _obsm_widths(node: Any) -> dict[str, int | None]:
    if node is None:
        return {}
    if not _is_group(node):
        # Before anndata 0.7: one compound dataset, a field per array.
        dtype = node.dtype
        return {
            name: (int(dtype[name].shape[0]) if len(dtype[name].shape) == 1 else None)
            for name in dtype.names or ()
        }
    widths: dict[str, int | None] = {}
    for key in node:
        child = node[key]
        if _is_group(child) and _text(child.attrs.get("encoding-type")) == "dataframe":
            widths[key] = _frame_width(key, child)
            continue
        shape = child.attrs.get("shape") if _is_group(child) else getattr(child, "shape", None)
        widths[key] = int(shape[1]) if shape is not None and len(shape) == 2 else None
    return widths


def _group_keys(node: Any) -> frozenset[str]:
    if node is None or not _is_group(node):
        return frozenset()
    return frozenset(node.keys())


def _contents_of_root(root: Any) -> AnnDataContents:
    from ._source_arrays import stored_element

    n_obs, obs_columns = _obs_fields(root)
    n_vars, var_columns = _dataframe(_child(root, "var"), "var")
    raw = _child(root, "raw")
    raw_var = _child(raw, "var") if raw is not None and _is_group(raw) else _child(root, "raw.var")
    raw_x = _child(raw, "X") if raw is not None and _is_group(raw) else _child(root, "raw.X")
    raw_var_columns = _dataframe(raw_var, "raw.var")[1] if raw_var is not None and raw_x is not None else None
    return AnnDataContents(
        n_obs=n_obs,
        n_vars=n_vars,
        obs_columns=obs_columns,
        var_columns=var_columns,
        obsm=_obsm_widths(_child(root, "obsm")),
        obsp=_group_keys(_child(root, "obsp")),
        layers=_group_keys(_child(root, "layers")),
        has_x=stored_element(_child(root, "X")) is not None,
        raw_var_columns=raw_var_columns,
    )


#: What writes a store of each format a person writes themselves.
_WRITTEN_BY = {
    "h5ad": " with anndata (adata.write_h5ad(...))",
    "zarr": " with anndata (adata.write_zarr(...))",
    "h5mu": " with mudata (mdata.write(...))",
    "mudata-zarr": " with mudata (mdata.write_zarr(...))",
    "spatialdata": " with spatialdata (sdata.write(...))",
}


def _damaged(store: AnnDataStore, problem: str) -> ArgumentError:
    """The refusal of a store that cannot be read as its format: ``problem``, and what to do."""
    hdf5 = _container_of(store) == "hdf5"
    return ArgumentError(
        "file-hdf5-damaged" if hdf5 else "file-store-damaged",
        f"{store.path.name} cannot be read as {_format_entry(store.kind)['label']}: "
        f"{(_hdf5_problem(store.path) if hdf5 and store.path.is_file() else None) or problem}. "
        f"Copy it again, or write it again{_WRITTEN_BY.get(store.kind, '')}.",
    )


@contextmanager
def refusing_damage(store: AnnDataStore) -> Iterator[None]:
    """Reading ``store`` inside: an element its format needs and it lacks, or
    metadata that is not JSON, is the store's damage and refused as such.

    A missing element is a ``KeyError`` of h5py or zarr. One raised anywhere
    else is a defect of Cellucid, and stays one."""
    try:
        yield
    except json.JSONDecodeError as error:
        raise _damaged(store, f"its metadata is not valid JSON ({error})") from error
    except KeyError as error:
        raised = error.__traceback__
        while raised is not None and raised.tb_next is not None:
            raised = raised.tb_next
        if raised is None or str(raised.tb_frame.f_globals.get("__name__")).partition(".")[0] not in ("h5py", "zarr"):
            raise
        # h5py says a sentence that quotes the name; zarr gives the name.
        quoted = re.search(r"'([^']+)'", str(error))
        raise _damaged(store, f"its element {quoted.group(1) if quoted else error} is missing") from error


@contextmanager
def _open_root(store: AnnDataStore) -> Iterator[Any]:
    """The store's root group, open for reading metadata."""
    try:
        with refusing_damage(store):
            if _container_of(store) == "hdf5":
                with open_hdf5(store.path) as file:
                    yield file
                return
            import zarr

            if store.layout == "zip":
                zip_store = zarr.storage.ZipStore(store.path, mode="r")
                try:
                    yield zarr.open_group(zip_store, path=store.zip_root, mode="r")
                finally:
                    zip_store.close()
                return
            yield zarr.open_group(str(store.path), mode="r")
    except BlockingIOError as error:
        raise ArgumentError(
            "argument-file-locked",
            f"{store.path.name} is open for writing in another program, which keeps it locked: a script or a "
            "notebook that wrote it, for example. Close it there, then open it here again.",
        ) from error
    except OSError as error:
        if error.errno is None:
            raise _damaged(store, f"{error}. It may be corrupted or truncated") from error
        # The operating system refused it (a permission, a failing disk):
        # that says nothing of what the store holds.
        if error.filename is not None:
            raise
        raise OSError(error.errno, os.strerror(error.errno), str(store.path)) from error


def require_every_chunk(store: AnnDataStore, root: Any) -> Any:
    """``root``, the group of a Zarr store about to be read by zarr-python,
    refused where an array lacks a chunk its writer stored.

    zarr-python reads a chunk that is not there as the fill value. Every
    array a Cellucid writer makes says that all its chunks are stored
    (:data:`~cellucid.prepare_data._store.EVERY_CHUNK_STORED`), so one that is
    not there was lost, by a copy cut short or by another program that wrote
    into the store and left it out, and the values the server would make of it
    are wrong. (A store served as it is needs no such look: the browser's
    reader refuses the chunk.)"""
    import zarr

    from .prepare_data._store import EVERY_CHUNK_STORED

    in_archive: set[str] = set()
    if store.layout == "zip":
        with zipfile.ZipFile(store.path) as archive:
            in_archive.update(archive.namelist())
    for path, node in root.members(max_depth=None):
        if not isinstance(node, zarr.Array) or node.attrs.get(EVERY_CHUNK_STORED) is not True:
            continue
        if store.layout == "zip":
            held, prefix = in_archive, f"{store.zip_root}/{path}/" if store.zip_root else f"{path}/"
        else:
            folder = store.path / path
            held, prefix = {Path(at, name).relative_to(folder).as_posix() for at, _, names in os.walk(folder) for name in names}, ""
        grid = (range(math.ceil(extent / size)) for extent, size in zip(node.shape, node.shards or node.chunks, strict=True))
        for position in product(*grid):
            key = node.metadata.encode_chunk_key(position)
            if f"{prefix}{key}" not in held:
                raise ArgumentError(
                    "file-store-incomplete",
                    f"{store.path.name} is not whole: '{path}/{key}' is not in it, which every copy of it holds (a copy or "
                    "a download that was cut short, or another program that changed the store and left it out). "
                    f"Copy it again, or write it again{_WRITTEN_BY.get(store.kind, '')}.",
                )
    return root


#: HDF5's format signature, at offset 0 or a power of two from 512 (a user block).
_HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"


def _hdf5_problem(path: Path) -> str | None:
    """Why the library refused an HDF5 file, when its first bytes and its size
    say so: "it is empty", "it is not an HDF5 file", or "it is truncated" with
    the length its superblock states against its size (the web app's words,
    ``formats/hdf5/superblock.js``; cellucid-r's ``.hdf5_problem()``); None
    when they do not. Read only after a failed open."""
    size = path.stat().st_size
    if size == 0:
        return "it is empty (0 bytes)"
    with path.open("rb") as file:
        offset = 0
        while offset + 8 <= size:
            file.seek(offset)
            if file.read(8) == _HDF5_SIGNATURE:
                break
            offset = 512 if offset == 0 else offset * 2
        else:
            return "it is not an HDF5 file (it holds no HDF5 signature)"
        head = file.read(64)
    if not head:
        return None
    version = head[0]
    # The end-of-file address: superblock versions 0 and 1 hold it after the
    # base and free-space addresses, at byte 16 (version 1: 20) of the
    # superblock's fields; versions 2 and 3 after the base and extension
    # addresses, at byte 4. Every address is `offsets` bytes, little-endian.
    if version in (0, 1):
        offsets, start = (head[5] if len(head) > 5 else 0), 16 + (4 if version == 1 else 0)
        start += 2 * offsets
    elif version in (2, 3):
        offsets = head[1] if len(head) > 1 else 0
        start = 4 + 2 * offsets
    else:
        return None
    if offsets not in (2, 4, 8) or len(head) < start + offsets:
        return None
    end = int.from_bytes(head[start : start + offsets], "little")
    if end <= size:
        return None
    return (
        f"it is truncated: its superblock says it is {end:,} {plural(end, 'byte')} long, "
        f"but it is {size:,} {plural(size, 'byte')}"
    )


def _modality_names(mod: Any) -> list[str]:
    """The modality names in their stored order: ``mod-order`` when it lists them all."""
    keys = [key for key in mod if _is_group(mod[key])]
    order = _text_list(mod.attrs.get("mod-order"))
    return order if sorted(order) == sorted(keys) else keys


def _mudata_contents(root: Any) -> AnnDataContents:
    """A MuData store as the browser presents it (``views/mudata.js``).

    The shared cells' ``obs``, ``obsm`` and ``obsp``, each modality's own
    ``obs`` columns as ``<modality>:<column>`` and ``obsm``/``obsp`` keys as
    ``<modality>:<key>``, the per-modality boolean masks of the root ``obsm``
    as ``<modality>:measured`` columns, and the default modality's features
    (``data_mapping.default_modality``) at the root when it measured every cell.
    """
    from .data_mapping import default_modality, shown_name

    axis = root.attrs.get("axis", 0)
    if int(axis) != 0:
        raise ArgumentError(
            "argument-mudata-axis",
            f"This MuData shares features, not cells (axis {int(axis)}); Cellucid shows "
            "cells. Write it with shared cells (axis=0)."
        )
    n_obs, obs_columns = _obs_fields(root)
    mod = _child(root, "mod")
    if mod is None or not _is_group(mod):
        raise ArgumentError("file-breaks-format", "The MuData store has no mod group of modalities.")
    names = _modality_names(mod)
    if not names:
        raise ArgumentError("argument-mudata-empty", "The MuData store holds no modality.")
    modalities = {name: _contents_of_root(mod[name]) for name in names}
    columns = set(obs_columns)
    obsm: dict[str, int | None] = {}
    for key, width in _obsm_widths(_child(root, "obsm")).items():
        if key in modalities:
            columns.add(shown_name("measured", key))
        else:
            obsm[key] = width
    obsp = set(_group_keys(_child(root, "obsp")))
    for name, contents in modalities.items():
        columns.update(
            shown_name(column, name) for column in contents.obs_columns if column not in obs_columns
        )
        obsm.update({shown_name(key, name): width for key, width in contents.obsm.items()})
        obsp.update(shown_name(key, name) for key in contents.obsp)
    chosen = modalities[str(default_modality(names))]
    at_root = chosen.n_obs == n_obs
    return AnnDataContents(
        n_obs=n_obs,
        n_vars=chosen.n_vars,
        obs_columns=frozenset(columns),
        var_columns=chosen.var_columns if at_root else frozenset(),
        obsm=obsm,
        obsp=frozenset(obsp),
        layers=chosen.layers if at_root else frozenset(),
        has_x=chosen.has_x and at_root,
        raw_var_columns=chosen.raw_var_columns if at_root else None,
        modalities=modalities,
    )


def read_anndata_contents(store: AnnDataStore) -> AnnDataContents | None:
    """Read the names and sizes of what ``store`` holds, from metadata only.

    None for a format whose layout only the browser reads (Loom, Cell Ranger
    files and folders, MatrixMarket folders, R objects): its contents are
    learned when the browser opens it.
    """
    if store.kind not in ANNDATA_KINDS | MUDATA_KINDS:
        return None
    with _open_root(store) as root:
        return _mudata_contents(root) if store.kind in MUDATA_KINDS else _contents_of_root(root)


def _scalar_text(node: Any) -> str | None:
    if node is None or _is_group(node) or getattr(node, "shape", None) != ():
        return None
    value = node[()]
    if hasattr(value, "item"):
        value = value.item()
    return value.decode() if isinstance(value, bytes) else value if isinstance(value, str) else None


def read_cellucid_identity(
    store: AnnDataStore, *, named: Collection[str] = ()
) -> tuple[str | None, str | None]:
    """The dataset id and name a store declares in ``uns['cellucid']``, if any.

    ``uns['cellucid']`` is the dataset's own description (``schema``, ``id``,
    ``name``, ``description``, ``citation``, ``source`` and launch
    ``defaults``), which the viewer reads from the store itself. Only the id
    and name are read here: they name the route and key sessions.

    An absent field declares nothing. A present one that cannot be read is a
    damaged store, refused (``argument-file-identity``) rather than passed over for
    the file's name, unless the caller names that field itself: ``named``
    holds ``"id"`` when ``dataset_id`` is given and ``"name"`` when
    ``dataset_name`` is, and such a field is ``None`` when it cannot be read
    (cellucid-r's ``.zarr_store_identity(named =)``).
    """
    if store.kind not in ANNDATA_KINDS | MUDATA_KINDS:
        return None, None
    with _open_root(store) as root:
        uns = _child(root, "uns")
        cellucid = _child(uns, "cellucid") if uns is not None and _is_group(uns) else None
        if cellucid is None or not _is_group(cellucid):
            return None, None

        def field(name: str) -> str | None:
            try:
                return _scalar_text(_child(cellucid, name))
            # What a damaged array raises depends on the library and the
            # damage (JSON, codec, HDF5): every failure to read it is one.
            except Exception as error:
                if name in named:
                    return None
                raise ArgumentError(
                    "argument-file-identity",
                    f"The store {store.path.name} holds uns/cellucid/{name} and it cannot be "
                    f"read ({error}). Write the store again, or give dataset_{name}= yourself."
                ) from error

        return field("id"), field("name")


# =============================================================================
# Consolidated metadata of a Zarr store folder
# =============================================================================


def _is_array_folder(directory: str, files: list[str]) -> bool:
    """Whether ``directory`` is a Zarr array, below which only chunks are stored."""
    if ".zarray" in files:
        return True
    if _ZARR_V3_METADATA_FILE not in files:
        return False
    try:
        document = json.loads(Path(directory, _ZARR_V3_METADATA_FILE).read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return False
    return isinstance(document, dict) and document.get("node_type") == "array"


def _metadata_files(root: Path, names: frozenset[str]) -> Iterator[tuple[str, Path]]:
    """Every metadata file below ``root`` whose name is in ``names``, by store key.

    An array's folder is not walked below: it holds only chunks (as files or
    nested chunk folders), which can number in the millions in a large store.
    """
    for directory, subdirectories, files in os.walk(root):
        subdirectories.sort()
        if _is_array_folder(directory, files):
            subdirectories.clear()
        for name in sorted(files):
            if name in names:
                path = Path(directory, name)
                yield path.relative_to(root).as_posix(), path


def _read_json(path: Path) -> Any:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (UnicodeError, json.JSONDecodeError) as error:
        raise ArgumentError("file-store-damaged", f"Zarr metadata {path} is not readable UTF-8 JSON: {error}") from error


def consolidated_zarr_metadata(store: AnnDataStore) -> tuple[str, bytes] | None:
    """The consolidated metadata a Zarr store folder lacks, or None when it has it.

    Returns the store key to answer and its bytes: ``.zmetadata`` for a Zarr v2
    store, or the root ``zarr.json`` with ``consolidated_metadata`` added for a
    v3 store. A browser cannot list a folder, so this one document is how it
    learns every array and group the store holds.
    """
    if store.layout != "folder":
        raise ValueError("Only a Zarr store folder is served key by key.")
    root = store.path
    if store.zarr_format == 3:
        document = _read_json(root / _ZARR_V3_METADATA_FILE)
        if not isinstance(document, dict):
            raise ArgumentError("file-store-damaged", f"{root / _ZARR_V3_METADATA_FILE} is not a JSON object.")
        if isinstance(document.get("consolidated_metadata"), dict):
            return None
        nodes: dict[str, Any] = {}
        for key, path in _metadata_files(root, frozenset({_ZARR_V3_METADATA_FILE})):
            node = key.rsplit("/", 1)[0] if "/" in key else ""
            if node:
                nodes[node] = _read_json(path)
        consolidated = {
            **document,
            "consolidated_metadata": {
                "kind": "inline",
                "must_understand": False,
                "metadata": nodes,
            },
        }
        return _ZARR_V3_METADATA_FILE, json.dumps(consolidated).encode("utf-8")
    if (root / ".zmetadata").is_file():
        return None
    metadata = {key: _read_json(path) for key, path in _metadata_files(root, _ZARR_V2_METADATA_FILES)}
    document = {"zarr_consolidated_format": 1, "metadata": metadata}
    return ".zmetadata", json.dumps(document).encode("utf-8")


# =============================================================================
# What the browser's reader decodes
# =============================================================================

#: HDF5 filters the browser's reader undoes (``formats/hdf5/filters.js``):
#: deflate, shuffle, Fletcher-32, LZF, and hdf5plugin's Blosc, LZ4,
#: bitshuffle and Zstandard.
BROWSER_HDF5_FILTERS: frozenset[int] = frozenset({1, 2, 3, 32000, 32001, 32004, 32008, 32015})

#: Zarr v2 compressors the browser's reader decodes
#: (``formats/zarr/codecs/pipeline.js``).
BROWSER_ZARR_V2_COMPRESSORS: frozenset[str] = frozenset(
    {"gzip", "zlib", "blosc", "zstd", "lz4", "bz2", "lzma", "crc32c", "shuffle", "bitround"}
)

#: Zarr v2 filters it undoes: the string codecs, and filters that keep sizes.
BROWSER_ZARR_V2_FILTERS: frozenset[str] = frozenset({"vlen-utf8", "vlen-bytes", "shuffle", "bitround"})

#: Zarr v3 codecs it decodes, by name.
BROWSER_ZARR_V3_CODECS: frozenset[str] = frozenset(
    {
        "transpose",
        "bytes",
        "endian",
        "vlen-utf8",
        "vlen-bytes",
        "sharding_indexed",
        "gzip",
        "zstd",
        "blosc",
        "crc32c",
        *(
            f"numcodecs.{name}"
            for name in ("gzip", "zlib", "blosc", "zstd", "lz4", "bz2", "lzma", "crc32c", "shuffle", "bitround")
        ),
    }
)

_HDF5_FILTER_NAMES = {4: "szip", 5: "nbit", 6: "scaleoffset", 307: "bzip2", 32001: "Blosc",
                      32004: "LZ4", 32008: "bitshuffle", 32015: "Zstandard", 32026: "Blosc2"}


def _hdf5_undecodable(path: Path) -> list[str]:
    import h5py

    found: list[str] = []

    def visit(name: str, node: Any) -> None:
        if not isinstance(node, h5py.Dataset):
            return
        plist = node.id.get_create_plist()
        for index in range(plist.get_nfilters()):
            filter_id = int(plist.get_filter(index)[0])
            if filter_id not in BROWSER_HDF5_FILTERS:
                label = _HDF5_FILTER_NAMES.get(filter_id, f"filter {filter_id}")
                found.append(f"{name} ({label})")

    with open_hdf5(path) as file:
        file.visititems(visit)
    return found


def _zarr_v3_undecodable(codecs: Any) -> list[str]:
    names: list[str] = []
    for codec in codecs if isinstance(codecs, list) else []:
        name = codec if isinstance(codec, str) else codec.get("name") if isinstance(codec, dict) else None
        if not isinstance(name, str) or name not in BROWSER_ZARR_V3_CODECS:
            names.append(str(name))
        elif name == "sharding_indexed" and isinstance(codec, dict):
            configuration = codec.get("configuration") or {}
            names.extend(_zarr_v3_undecodable(configuration.get("codecs")))
            names.extend(_zarr_v3_undecodable(configuration.get("index_codecs")))
    return names


def _zarr_document_undecodable(key: str, document: Any) -> list[str]:
    if not isinstance(document, dict):
        return []
    if key.endswith(".zarray"):
        names = []
        compressor = document.get("compressor")
        if isinstance(compressor, dict) and compressor.get("id") not in BROWSER_ZARR_V2_COMPRESSORS:
            names.append(str(compressor.get("id")))
        for codec in document.get("filters") or []:
            if isinstance(codec, dict) and codec.get("id") not in BROWSER_ZARR_V2_FILTERS:
                names.append(str(codec.get("id")))
        return names
    if document.get("node_type") == "array":
        return _zarr_v3_undecodable(document.get("codecs"))
    return []


def _zarr_metadata_documents(store: AnnDataStore) -> Iterator[tuple[str, Any]]:
    names = _ZARR_V2_METADATA_FILES | {_ZARR_V3_METADATA_FILE}
    if store.layout == "folder":
        for key, path in _metadata_files(store.path, frozenset(names)):
            yield key, _read_json(path)
        return
    prefix = f"{store.zip_root}/" if store.zip_root else ""
    with zipfile.ZipFile(store.path) as archive:
        for name in archive.namelist():
            if name.startswith(prefix) and PurePosixPath(name).name in names:
                yield name[len(prefix) :], json.loads(archive.read(name).decode("utf-8"))


def browser_undecodable(store: AnnDataStore) -> list[str]:
    """Every stored array the browser's reader cannot decode, with what stops it.

    Read from metadata only (HDF5 filter pipelines, Zarr compressors, filters
    and codecs). An empty list means the browser reads the whole store.
    """
    container = _container_of(store)
    if store.files is not None:
        # A folder of files: its HDF5 files (a Cell Ranger outs/ matrix) are
        # read in place; its text files are read once and need no codec.
        return [
            f"{file}: {problem}"
            for file in store.files
            if file.lower().endswith(".h5")
            for problem in _hdf5_undecodable(store.path / file)
        ]
    if container == "hdf5":
        return _hdf5_undecodable(store.path)
    if container != "zarr":
        return []
    found = []
    for key, document in _zarr_metadata_documents(store):
        names = _zarr_document_undecodable(key, document)
        if names:
            found.append(f"{key.rsplit('/', 1)[0] if '/' in key else '/'} ({', '.join(names)})")
    return found


def read_into_memory(store: AnnDataStore) -> anndata.AnnData:
    """Read a whole store into memory with anndata (and its codec plugins)."""
    import anndata as ad

    with refusing_damage(store):
        if _container_of(store) == "hdf5":
            require_one_file(store.path)
            return ad.read_h5ad(store.path)
        import zarr

        if store.layout == "zip":
            zip_store = zarr.storage.ZipStore(store.path, mode="r")
            try:
                return ad.read_zarr(require_every_chunk(store, zarr.open_group(zip_store, path=store.zip_root, mode="r")))
            finally:
                zip_store.close()
        return ad.read_zarr(require_every_chunk(store, zarr.open_group(str(store.path), mode="r")))


# =============================================================================
# An in-memory MuData object, as a temporary file
# =============================================================================


def is_mudata(value: object) -> bool:
    """Whether ``value`` is a ``mudata.MuData``, without importing mudata."""
    return any(
        cls.__name__ == "MuData" and cls.__module__.split(".")[0] == "mudata"
        for cls in type(value).__mro__
    )
