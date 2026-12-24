"""The dataset's own record, ``uns['cellucid']``, as ``prepare()`` takes it.

The record of ``data`` fills the arguments the caller leaves out: identity,
citation, source, launch defaults, and the column of the cells' totals over
all genes. It names columns and arrays as ``data`` is shown, and the file
written may hold one under another name, or not at all:

- one modality of a MuData written as an AnnData holds ``rna:X_pca`` as
  ``X_pca``, and has no modality to open on (:func:`mudata_record`);
- what the record names and the file does not hold is left out, and a note
  names it (:class:`RecordedNames`). The viewer opens a file by the same rule.
  So is a column of the cells' totals that the matrix written does not bear
  out: one of counts, where the values were normalized since.
  What the caller names is refused instead.

cellucid-r reads an object's record by the same rules (``R/dataset-record.R``).
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from functools import partial
from typing import Any, TypeVar

from .._anndata_files import AnnDataContents
from .._contracts import ArgumentError
from .._launch_defaults import launch_defaults
from ..data_mapping import DIMENSION_SLOTS, default_modality, own_name, shown_name, slot_dimension
from ._data import Note, native, say_note
from ._totals import NAMED_OVER, OVER_SOURCE_PANEL

#: The launch defaults ``uns['cellucid']['defaults']`` may hold, by the
#: ``prepare()`` argument each one fills; ``embedding1d`` to ``embedding3d``
#: fill ``embedding_defaults``. ``knn`` and ``expression`` are not here:
#: ``prepare()`` writes ``obsp['connectivities']`` and ``X`` alone, and the
#: viewer's own rule finds them.
_DEFAULT_ARGUMENTS = {
    "latentKey": "latent_key",
    "obsKeys": "obs_keys",
    "geneIdColumn": "var_gene_id_column",
    "vectorFieldDefault": "vector_field_default",
    "normalizeEmbeddings": "normalize_embeddings",
    "centroidMinPoints": "centroid_min_points",
    "modality": "modality",
}
_RECORD_KEYS = {argument: key for key, argument in _DEFAULT_ARGUMENTS.items()}

#: The launch defaults that name an ``obsm`` array.
_ARRAY_DEFAULTS = ("latentKey", *(f"embedding{slot}" for slot in DIMENSION_SLOTS))

#: The arguments a record fills that name a part of the file.
_NAMING = (
    "modality", "embedding_defaults", "latent_key", "vector_field_default", "obs_keys", "var_gene_id_column", "total_counts",
)

#: The parts of a record a file has once.
_ONCE = ("id", "name", "description", "citation", "source", "defaults")

#: The component saying where the record is that filled the others.
RECORD_COMPONENT = "_record"

_Totals = TypeVar("_Totals")


def held_record(uns: Any, *, where: str) -> dict[str, Any] | None:
    """``uns['cellucid']`` as plain Python, its parts :func:`record_components` reads; None without one."""
    record = uns.get("cellucid") if isinstance(uns, Mapping) else None
    if record is None:
        return None
    if not isinstance(record, Mapping):
        raise ArgumentError("argument-cellucid-record", f"{where}.uns['cellucid'] must be a mapping, got {type(record).__name__}.")
    # Only the parts read are converted: the record of a Cellucid-ready
    # dataset (one prepare() wrote) also holds its outlier quantiles (one value per cell and categorical column),
    # which prepare() recomputes and would otherwise turn into Python lists.
    return {str(key): native(item) for key, item in record.items() if str(key) in (*_ONCE, "totalCounts")}


def record_components(record: Mapping[str, Any] | None, *, at: str) -> dict[str, Any]:
    """The ``prepare()`` arguments ``record`` (:func:`held_record`) fills: identity, citation, source,
    launch defaults, and the column of the cells' totals over all genes. ``at``: where the record is."""
    if record is None:
        return {}
    filled: dict[str, Any] = {RECORD_COMPONENT: at}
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
    filled.update(_default_components(record.get("defaults")))
    # The caller's column of the cells' totals (over all genes, or over the
    # source's gene panel) stays named (``total_counts=``, with what it
    # covers, ``total_counts_over=``); totals over the stored genes are summed
    # again from the genes then stored (``._totals``).
    totals = record.get("totalCounts")
    if isinstance(totals, Mapping):
        entries = {None: totals} if "field" in totals else totals
        named = {modality: entry for modality, entry in entries.items() if _names_a_total(entry)}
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


def _default_components(defaults: Any) -> dict[str, Any]:
    """The arguments the launch defaults of a record fill."""
    filled: dict[str, Any] = {}
    if not isinstance(defaults, Mapping):
        return filled
    slots: dict[str, Any] = {}
    for slot in DIMENSION_SLOTS:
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
    return filled


def _names_a_total(entry: Any) -> bool:
    """Whether a ``totalCounts`` entry names a column of the caller's, not the stored genes' sums."""
    return isinstance(entry, Mapping) and entry.get("over") in NAMED_OVER


# =============================================================================
# The record of a MuData, for the file written
# =============================================================================


def _with_names(record: Mapping[str, Any], obs: Callable[[str], str], obsm: Callable[[str], str]) -> dict[str, Any]:
    """``record`` with each ``obs`` column and each ``obsm`` array it names called what ``obs`` and ``obsm`` say."""
    from ..anndata_session._columns import rename_column_records

    renamed = dict(record)
    defaults = record.get("defaults")
    totals = record.get("totalCounts")
    named: list[Any] = []
    if isinstance(defaults, Mapping):
        listed = defaults.get("obsKeys")
        named += listed if isinstance(listed, list) else [listed]
        called = {}
        for key, value in defaults.items():
            if key in _ARRAY_DEFAULTS and isinstance(value, str):
                value = obsm(value)
            elif key in _ARRAY_DEFAULTS and isinstance(value, Mapping) and isinstance(value.get("key"), str):
                value = {**value, "key": obsm(value["key"])}
            called[key] = value
        renamed["defaults"] = called
    if isinstance(totals, Mapping):
        named += [entry.get("field") for entry in ([totals] if "field" in totals else totals.values()) if isinstance(entry, Mapping)]
    rename_column_records(renamed, {name: obs(name) for name in named if isinstance(name, str)})
    return renamed


def mudata_record(
    mdata: Any,
    names: Sequence[str],
    notes: list[Note] | None = None,
    *,
    opened: str | None = None,
    alone: tuple[Mapping[str, str], Mapping[str, str]] | None = None,
) -> dict[str, Any]:
    """The components the record of ``mdata`` fills for a file of its modalities ``names``.

    Such a file has one record, the MuData's own (``mdata.uns``). Each
    modality may hold another, as an AnnData read from a file of its own
    does: the column of its cells' totals is taken from it where the MuData's
    names none, for a record holds one of each modality; the rest is named in
    ``notes``, with the arguments that say its launch defaults. The gene-name
    column is one of the modality the viewer opens on (``opened``: the one
    ``modality=`` names); where another is opened than the record was made
    for, it is that one's still (``rna:symbol``), which the file does not hold.

    ``alone``: one modality is written as an AnnData, its own ``obs`` columns
    and ``obsm`` arrays under these names. The record then says the names of
    that file, and no modality to open on; a MuData with no record gives the
    modality's own.
    """
    every = [str(name) for name in mdata.mod]
    record = held_record(mdata.uns, where="mdata")
    at = "mdata.uns['cellucid']"
    own: dict[str, dict[str, Any]] = {}
    for name in names:
        held = held_record(mdata.mod[name].uns, where=f"mdata.mod[{name!r}]")
        if held:
            shown = partial(shown_name, modality=name)
            own[name] = _with_names(held, shown, shown)
    if alone is not None and record is None and names[0] in own:
        record, at, every = own.pop(names[0]), f"mdata.mod[{names[0]!r}].uns['cellucid']", list(names)
        record["totalCounts"] = {names[0]: record.get("totalCounts")}
    record = dict(record or {})

    totals = record.get("totalCounts")
    if totals is None or isinstance(totals, Mapping) and "field" not in totals:
        entries = {name: entry for name, entry in (totals or {}).items() if name in names}
        for name, other in own.items():
            entry = other.get("totalCounts")
            if name in entries or not isinstance(entry, Mapping) or not _names_a_total(entry):
                continue
            if own_name(str(entry["field"]), name) in mdata.mod[name].obs:
                entries[name] = entry
        record["totalCounts"] = entries

    defaults = dict(record["defaults"]) if isinstance(record.get("defaults"), Mapping) else {}
    made_for = defaults.get("modality") or default_modality(every)
    opens = opened or (made_for if made_for in names else default_modality(names))
    if isinstance(defaults.get("geneIdColumn"), str) and made_for != opens:
        defaults["geneIdColumn"] = shown_name(defaults["geneIdColumn"], made_for)

    if alone is not None:
        defaults.pop("modality", None)
        if isinstance(record["totalCounts"], Mapping) and "field" not in record["totalCounts"]:
            record["totalCounts"] = record["totalCounts"].get(names[0])
    if defaults:
        record["defaults"] = defaults
    else:
        record.pop("defaults", None)

    def written(called: Mapping[str, str]) -> Callable[[str], str]:
        return lambda shown: shown if (key := own_name(shown, names[0])) is None else called.get(key, shown)

    if alone is not None:
        record = _with_names(record, *map(written, alone))
        own = {name: _with_names(other, *map(written, alone)) for name, other in own.items()}
    if notes is not None:
        notes.extend(_not_the_files(name, other, opens) for name, other in own.items() if any(part in other for part in _ONCE))
    return record_components({key: value for key, value in record.items() if value is not None}, at=at)


def _not_the_files(name: str, record: Mapping[str, Any], opens: str | None) -> Note:
    """The note of the parts of a modality's own record a file has once, its
    names those of the file: with the arguments that say its launch defaults."""
    parts = [part for part in _ONCE if part in record]
    says = _default_components(record.get("defaults"))
    if name != opens:
        says.pop("var_gene_id_column", None)
    where = f"mdata.mod[{name!r}].uns['cellucid']"
    given = ", ".join(f"{argument}={value!r}" for argument, value in says.items())
    return Note(
        "uns", "of-a-modality", tuple(f"{where}[{part!r}]" for part in parts),
        f"{where} not written ({', '.join(parts)}): the file has one record, mdata.uns['cellucid']."
        + (f" Its launch defaults as arguments: {given}." if given else ""),
    )


# =============================================================================
# What the record names, held to the file
# =============================================================================


class RecordedNames:
    """What the record of ``data`` names, held to the file written.

    ``arguments`` are ``prepare()``'s, the record's among them; ``given`` the
    names of those the caller gave, which are refused where the file does not
    hold what they name. One of the record is taken out of ``arguments`` and
    said, as the viewer opens such a file on its own choice and says so.
    """

    def __init__(self, arguments: dict[str, Any], given: Collection[str]) -> None:
        self._arguments = arguments
        self._given = frozenset(given)
        self._held = frozenset(name for name in _NAMING if arguments.get(name) is not None and name not in given)

    def of_the_caller(self) -> dict[str, Any]:
        """The arguments but the record's, for a refusal made before the file's parts are known."""
        return {name: value for name, value in self._arguments.items() if name not in self._held}

    def _leave(self, argument: str, key: str, names: Sequence[Any]) -> None:
        at = self._arguments[RECORD_COMPONENT]
        element = f"{at}['totalCounts']" if key == "totalCounts" else f"{at}['defaults'][{key!r}]"
        say_note(Note(
            argument, "not-in-the-file", (element,),
            f"{at}: {key} left out, it names what the file does not hold: {', '.join(repr(name) for name in names)}.",
        ))

    def fit(self, argument: str, names: Collection[str]) -> None:
        """Hold the one name ``argument`` gives to ``names``."""
        value = self._arguments.get(argument)
        if argument in self._held and isinstance(value, str) and value not in names:
            self._leave(argument, _RECORD_KEYS[argument], [value])
            self._arguments[argument] = None

    def fit_totals(self, holds: Callable[[str | None, str], bool]) -> None:
        """Hold the column of the cells' totals, a MuData's by modality, to the file: ``holds(modality, column)``."""
        if "total_counts" not in self._held:
            return
        value = self._arguments["total_counts"]
        entries = value if isinstance(value, Mapping) else {None: value}
        kept = {modality: column for modality, column in entries.items() if holds(modality, column)}
        if len(kept) == len(entries):
            return
        self._leave("total_counts", "totalCounts", [column for modality, column in entries.items() if modality not in kept])
        self._arguments["total_counts"] = kept or None
        over = self._arguments.get("total_counts_over")
        if over is not None and "total_counts_over" not in self._given:
            self._arguments["total_counts_over"] = {name: said for name, said in over.items() if name in kept} or None if kept else None

    def totals_of(self, column: str | None, modality: str | None, made: Callable[[str | None], _Totals]) -> _Totals:
        """``made(column)``: the cells' totals, checked against the matrix
        written (:mod:`._totals`), ``column`` the one named for them (``modality``'s, of a MuData).

        One the record alone names was true of the matrix it was made with.
        Where the one written refuses it (it was normalized since, or its cells
        or values changed), the totals are ``made(None)``, and a note says why
        and how to give them.
        """
        try:
            return made(column)
        except ArgumentError as refusal:
            if (
                column is None or "total_counts" not in self._held or "total_counts_over" in self._given
                or not refusal.code.startswith("argument-total-counts")
            ):
                raise
            at = self._arguments[RECORD_COMPONENT]
            element, named = (f"{at}['totalCounts']", column) if modality is None else (f"{at}['totalCounts'][{modality!r}]", {modality: column})
            say_note(Note(
                "total_counts", "totals-of-other-values", (element,),
                f"{at}: totalCounts left out, total_counts={named!r} does not fit the matrix written. {refusal}",
            ))
        return made(None)

    def fit_defaults(self, contents: AnnDataContents, embeddings: Collection[str]) -> None:
        """Hold the launch defaults that name an embedding, a vector field or
        an ``obs`` column to ``contents``; ``embeddings``: the ``obsm`` keys a latent space may be."""
        if "embedding_defaults" in self._held:
            slots = dict(self._arguments["embedding_defaults"])
            kept = {slot: spec for slot, spec in slots.items() if _is_drawable(contents, slot, spec)}
            for slot in slots:
                if slot not in kept:
                    self._leave("embedding_defaults", f"embedding{slot}", [slots[slot] if isinstance(slots[slot], str) else slots[slot][0]])
            self._arguments["embedding_defaults"] = kept or None
        self.fit("latent_key", embeddings)
        if "vector_field_default" in self._held and not _opens_on_field(contents, self._arguments):
            self.fit("vector_field_default", ())
        keys = self._arguments.get("obs_keys")
        if "obs_keys" in self._held and isinstance(keys, list):
            left = [key for key in keys if key not in contents.obs_columns]
            if left:
                self._leave("obs_keys", "obsKeys", left)
                self._arguments["obs_keys"] = [key for key in keys if key in contents.obs_columns] or None


def _is_drawable(contents: AnnDataContents, slot: str, spec: str | tuple[str, list[int]]) -> bool:
    """Whether ``contents`` holds the array an embedding default names, with the columns it plots."""
    key, columns = (spec, range(slot_dimension(slot))) if isinstance(spec, str) else spec
    width = contents.obsm.get(key)
    return width is not None and all(column < width for column in columns if isinstance(column, int))


def _opens_on_field(contents: AnnDataContents, arguments: Mapping[str, Any]) -> bool:
    """Whether the viewer draws the vector field ``vector_field_default`` names as it opens ``contents``."""
    try:
        launch_defaults(
            contents,
            latent_key=arguments.get("latent_key"),
            var_gene_id_column=None,
            normalize_embeddings=None,
            centroid_min_points=None,
            obs_keys=None,
            embedding_defaults=arguments.get("embedding_defaults"),
            knn_key=None,
            expression_source=None,
            vector_field_default=arguments["vector_field_default"],
            modality=arguments.get("modality"),
        )
    except ArgumentError as error:
        return error.code not in ("argument-vector-field-default", "argument-vector-field-default-undrawn")
    return True
