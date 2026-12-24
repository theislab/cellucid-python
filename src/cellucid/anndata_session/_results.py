"""
What a person made in the Cellucid viewer, brought into an AnnData in one call.

The viewer sends every result it holds (``viewer-protocol.json``, kind
``result``): highlight groups, user-defined categorical fields (labels,
annotations, clusters), continuous fields, the obs columns a computation
made in it (origin ``computed``: Leiden's labels, a QC metric, a Gene
signature's scores),
gene sets, the filter's visible cells and the cells it opened. :func:`pull`
writes them onto ``obs`` -- the global ``obs`` of a MuData -- and the gene
sets into ``uns['cellucid']['gene_sets']``, and gives the object's own
columns and categories the names the person gave them in the viewer
(:mod:`._viewer_names`), from a live viewer
(:class:`~cellucid.AnnDataViewer`) or from what the web app exports with no
notebook at all: obs-column CSV files, GMT files and ``.cellucid-session``
files.

Column names, one scheme (documented in the Python API reference, "Round
trip"):

- a highlight group: ``<highlight_prefix><page>__<group>``
  (``cellucid_highlight__QC__Doublets``: its page's name and its label, as
  every writer names a group, :func:`._highlights.highlight_column`),
  ``bool``;
- a categorical or continuous field: ``<field_prefix><key>``;
- the visible cells (``visibility=True``): ``cellucid_visible``.

Every column a pull writes is recorded in ``uns['cellucid']['pulled']`` with
where it came from (``pulled_from``: ``"viewer"`` or the file's name) and the
result it holds (``kind``, ``id``). A later pull of the same result writes the
same column again, whatever suffix it took; a viewer pull removes a column
only when the viewer no longer holds its result (``prune``); a column another
source wrote, or Cellucid did not write, is a conflict (``on_conflict``). The
column rules -- dtype, missing values, a subsample's unopened cells as
``<NA>``, the colors in ``uns['<column>_colors']`` that go with a column (a
categorical field: the colors it is shown in -- a live viewer's result
carries them, a session file's are read by :mod:`._colors`; none otherwise,
and a column removed takes its colors) -- are :mod:`._columns`',
shared with :func:`~cellucid.apply_cellucid_session_to_anndata`.
"""

from __future__ import annotations

import copy
import json
import os
import re
import warnings
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .._anndata_files import is_mudata
from .._cell_names import index_names, row_names
from .._exact_integers import as_exact_text, holds_unsafe_integers
from .._plural import plural
from .._whole_file import replaced_whole
from ._columns import (
    categorical_column,
    continuous_column,
    membership_column,
    whole_or_as_it_was,
    write_columns,
)
from ._highlights import highlight_column
from ._primitives import RoundTripError
from ._records import _ColumnPlan
from ._viewer_names import WrittenNames, write_viewer_names

#: The ``uns['cellucid']`` key recording what :func:`pull` wrote.
PULLED_KEY = "pulled"
#: The ``uns['cellucid']`` key holding the gene sets :func:`pull` brought.
GENE_SETS_KEY = "gene_sets"
#: The column of the filter's visible cells.
VISIBLE_COLUMN = "cellucid_visible"
#: The first column of an obs-column CSV: the cells' obs names.
OBS_NAME_COLUMN = "obs_name"
#: The first cell of an obs-column CSV's second row, which declares each
#: column's kind.
KIND_ROW = "kind"
#: What a column of an obs-column CSV holds (its kind row).
CSV_KINDS = ("highlight", "categorical", "continuous")
#: The first cell of an obs-column CSV's third row, which lists each
#: categorical column's categories as its legend lists them, an ordered
#: column's in its own order (a JSON array of strings; empty for the other
#: kinds).
CATEGORIES_ROW = "categories"
#: Where a pull read a result: the live viewer (a file's results carry the
#: file's name).
VIEWER_SOURCE = "viewer"

#: Why a viewer's pull does not write what an ``unsent`` result names, and what does.
_UNSENT_WORDS = {
    "no-values": "computed earlier, and its values are not in the browser: color by it in the viewer, then pull again",
    "not-obs": "no column of obs: apply the session to write it (viewer.request_session(), then viewer.apply_session_to_anndata())",
}

#: Why a pull does not write a field this session pushed: the object has it.
_PUSHED_WORDS = "pushed from a notebook (include_pushed=True brings it back)"

_CONFLICT_RULES = frozenset({"error", "replace", "suffix"})


@dataclass(frozen=True)
class ViewerResult:
    """One result the viewer holds (the protocol's ``result``).

    ``cells`` are original positions (rows of ``obs``), ascending, or None for
    every cell; ``values`` are a field's codes or numbers, one per cell named
    (or per cell of the dataset), or None.
    """

    kind: str
    id: str
    revision: int
    n_obs: int
    meta: dict[str, Any]
    cells: np.ndarray | None
    values: np.ndarray | None
    #: The ``obs`` column it is written to, when it names one itself (a column
    #: of an obs-column CSV); None follows the naming scheme.
    column: str | None = None
    #: Where it was read: ``"viewer"``, or the name of the file it came from.
    source: str = VIEWER_SOURCE
    #: A highlight's known cells, when the source says which (an obs-column
    #: CSV lists them); None: the cells the viewer opened.
    known: np.ndarray | None = None

    @classmethod
    def from_event(cls, payload: Mapping[str, Any]) -> ViewerResult:
        """The result of one decoded ``result`` event payload."""
        return cls(
            kind=str(payload["kind"]),
            id=str(payload["id"]),
            revision=int(payload["revision"]),
            n_obs=int(payload["nObs"]),
            meta=copy.deepcopy(dict(payload["meta"])),
            cells=payload["cells"],
            values=payload["values"],
        )


@dataclass(frozen=True)
class Selection:
    """The cells of the viewer's last selection: original positions, their obs
    names (when the viewer's dataset has them in this process), and the tool
    that made it."""

    cells: np.ndarray
    obs_names: pd.Index | None
    source: str

    def __len__(self) -> int:
        return int(self.cells.size)


@dataclass(frozen=True)
class PullSummary:
    """What :func:`pull` wrote.

    ``columns`` maps each ``obs`` column written to what it holds (``kind``,
    ``id``, ``pulled_from`` and the result's label, key or page);
    ``renamed_columns`` maps each column of the object's own that was renamed
    to its new name, and ``renamed_categories``, by column (its name now), each
    category to its new one; ``removed`` lists the columns of an earlier
    viewer pull whose result the viewer no longer holds, and the computed
    elements by groups that are no longer there (``uns/paga``, once two
    clusters are one); ``gene_sets`` maps each gene set brought to its
    genes, and ``removed_gene_sets`` names the gene sets of an earlier viewer
    pull the viewer no longer holds; ``skipped`` names what the viewer holds
    and the pull did not write, and why.
    """

    columns: dict[str, dict[str, Any]] = field(default_factory=dict)
    renamed_columns: dict[str, str] = field(default_factory=dict)
    renamed_categories: dict[str, dict[str, str]] = field(default_factory=dict)
    removed: list[str] = field(default_factory=list)
    gene_sets: dict[str, list[str]] = field(default_factory=dict)
    removed_gene_sets: list[str] = field(default_factory=list)
    skipped: dict[str, str] = field(default_factory=dict)

    def __repr__(self) -> str:
        categories = sum(map(len, self.renamed_categories.values()))
        counts = {
            f"{plural(len(self.columns), 'column')} written": len(self.columns), "removed": len(self.removed),
            f"{plural(len(self.renamed_columns), 'column')} renamed": len(self.renamed_columns),
            f"{plural(categories, 'category', 'categories')} renamed": categories,
            plural(len(self.gene_sets), "gene set"): len(self.gene_sets),
            f"{plural(len(self.removed_gene_sets), 'gene set')} removed": len(self.removed_gene_sets), "not written": len(self.skipped),
        }
        lines = [f"PullSummary({', '.join(f'{count:,} {what}' for what, count in counts.items() if count) or 'nothing to write'})"]
        for what, names in (
            ("columns", self.columns), ("removed", self.removed), ("gene_sets", self.gene_sets), ("removed_gene_sets", self.removed_gene_sets),
        ):
            if names:
                lines.append(f"{what}: {', '.join(names)}")
        renames = [("renamed_columns", self.renamed_columns)]
        renames += [(f"renamed_categories of {column}", names) for column, names in self.renamed_categories.items()]
        lines += [f"{what}: {', '.join(f'{old} is now {new}' for old, new in names.items())}" for what, names in renames if names]
        if self.skipped:
            lines.append(f"skipped:{_left_out_lines(self.skipped)}")
        return "\n".join(lines)


def _left_out_lines(skipped: Mapping[str, str]) -> str:
    """What a pull did not write, a line for each reason, naming every result it is the reason of."""
    named: dict[str, list[str]] = {}
    for name, why in skipped.items():
        named.setdefault(why, []).append(name)
    return "".join(f"\n  {', '.join(names)}: {why}" for why, names in named.items())


# ---------------------------------------------------------------------------
# GMT
# ---------------------------------------------------------------------------


_GMT_BREAKS = re.compile(r"[\t\r\n]+")


def _clean_gmt_text(value: object) -> str:
    """Text a GMT cell can hold: each run of tabs and line breaks one space,
    trimmed (the web app's ``formatGmt`` and cellucid-r's rule)."""
    return _GMT_BREAKS.sub(" ", str(value)).strip()


def unique_gene_set_name(name: str, taken: set[str]) -> str:
    """``name``, or ``"name (2)"``, ``"name (3)"``... -- the first not in
    ``taken`` -- added to ``taken``. The one rule for a gene set name used
    twice, in the web app, cellucid-python and cellucid-r alike."""
    candidate = name
    number = 2
    while candidate in taken:
        candidate = f"{name} ({number})"
        number += 1
    taken.add(candidate)
    return candidate


def write_gmt(
    gene_sets: Mapping[str, Sequence[str]],
    path: str | os.PathLike[str],
    *,
    descriptions: Mapping[str, str] | None = None,
) -> Path:
    """Write gene sets as a GMT file (MSigDB): one set per line,
    ``name<TAB>description<TAB>gene...``.

    Parameters
    ----------
    gene_sets
        Each set's name and its genes, in order.
    path
        The file to write.
    descriptions
        A description per set name; empty when not given.

    Returns
    -------
    Path
        The file written. Each run of tabs and line breaks in a name,
        description or gene is written as one space; a name that then reads
        as an earlier one's is written ``"name (2)"`` (as :func:`read_gmt`
        names a repeated name); each gene once. The Cellucid web app reads it
        (Gene signature and Dot plot: Import), as do :func:`read_gmt` and
        cellucid-r's ``cellucid_read_gmt()``.
    """
    if not isinstance(gene_sets, Mapping):
        raise RoundTripError("gmt-sets", "gene_sets must map each set name to its genes")
    descriptions = {} if descriptions is None else dict(descriptions)
    lines: list[str] = []
    taken: set[str] = set()
    for name, genes in gene_sets.items():
        clean_name = _clean_gmt_text(name)
        if not clean_name:
            raise RoundTripError("gmt-set-name", "A gene set needs a name")
        if isinstance(genes, str):
            raise RoundTripError("gmt-genes", f"Gene set {name!r} must list its genes, not one string")
        clean_genes = dict.fromkeys(gene for gene in (_clean_gmt_text(gene) for gene in genes) if gene)
        lines.append("\t".join([
            unique_gene_set_name(clean_name, taken), _clean_gmt_text(descriptions.get(name, "")), *clean_genes,
        ]))
    target = Path(path).expanduser()
    with replaced_whole(target) as partial:
        partial.write_text("".join(f"{line}\n" for line in lines), encoding="utf-8", newline="\n")
    return target


def read_gmt(path: str | os.PathLike[str]) -> dict[str, list[str]]:
    """Read a GMT file into ``{set name: [genes]}``, in file order.

    One rule with the web app and cellucid-r: cells are tab-separated and
    trimmed; blank lines are skipped; a line without a name is ``"Set <n>"``
    (its place among the sets); a name used again is ``"name (2)"``,
    ``"name (3)"``...; each gene is kept once.
    """
    sets: dict[str, list[str]] = {}
    taken: set[str] = set()
    for line in Path(path).expanduser().read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        cells = line.split("\t")
        name = unique_gene_set_name(cells[0].strip() or f"Set {len(sets) + 1}", taken)
        sets[name] = list(dict.fromkeys(gene.strip() for gene in cells[2:] if gene.strip()))
    return sets


# ---------------------------------------------------------------------------
# Results -> columns
# ---------------------------------------------------------------------------


def _uns_record(target: Any) -> dict[str, Any]:
    uns = target.uns
    cellucid = uns.get("cellucid")
    if cellucid is None:
        return {}
    if not isinstance(cellucid, Mapping):
        raise RoundTripError("object-uns", "uns['cellucid'] must be a dictionary if present")
    return dict(cellucid)


def _require_conflict_rule(value: object) -> str:
    if value not in _CONFLICT_RULES:
        raise RoundTripError("pull-option-value", f"on_conflict must be one of {sorted(_CONFLICT_RULES)}, not {value!r}")
    return str(value)


#: Which result a column holds: where it was pulled from, its kind and id.
_ResultKey = tuple[str, str, str]


def _key_of(info: Mapping[str, Any]) -> _ResultKey | None:
    """The result a ``pulled`` record names, or None for a record that names
    none (it is then never replaced or removed by a pull)."""
    pulled_from, kind, result_id = info.get("pulled_from"), info.get("kind"), info.get("id")
    if not all(isinstance(value, str) for value in (pulled_from, kind, result_id)):
        return None
    return (str(pulled_from), str(kind), str(result_id))


@dataclass
class _Naming:
    """Column names, unique among the pull's own.

    A result an earlier pull wrote takes the column it wrote then (``ours``,
    by result) -- its own name, or that name with the suffix it took (unless
    ``on_conflict="replace"`` asks for the name itself) -- so a pull run
    again writes the same column. Otherwise its name is used when no
    column has it, or when a pull of the same source wrote it; any other
    existing column is a conflict, settled by ``on_conflict``.
    """

    on_conflict: str
    existing: set[str]
    ours: dict[_ResultKey, str]
    written_by: dict[str, str]
    used: set[str] = field(default_factory=set)
    conflicts: list[str] = field(default_factory=list)

    def _suffixed(self, wanted: str) -> str:
        number = 2
        while f"{wanted}_{number}" in self.existing or f"{wanted}_{number}" in self.used:
            number += 1
        return f"{wanted}_{number}"

    def name(self, wanted: str, key: _ResultKey) -> str:
        earlier = self.ours.get(key)
        if earlier is not None and earlier not in self.used and (
            earlier == wanted
            or (self.on_conflict != "replace" and re.fullmatch(rf"{re.escape(wanted)}_[0-9]+", earlier) is not None)
        ):
            name = earlier
        elif wanted in self.used:
            name = self._suffixed(wanted)
        elif wanted not in self.existing or self.written_by.get(wanted) == key[0] or self.on_conflict == "replace":
            name = wanted
        elif self.on_conflict == "suffix":
            name = self._suffixed(wanted)
        else:
            self.conflicts.append(wanted)
            name = wanted
        self.used.add(name)
        return name


def _open_cells(results: Iterable[ViewerResult]) -> np.ndarray | None:
    for result in results:
        if result.kind == "subset":
            return result.cells
    return None


@dataclass(frozen=True)
class _Candidate:
    """One column a pull would write: the result it holds, the name it wants,
    and the colors it is shown in when the pull knows them (a session file's
    categorical field, :mod:`._colors`; ``uns['<column>_colors']`` under the
    name it is written to)."""

    key: _ResultKey
    wanted: str
    values: pd.Series
    info: dict[str, Any]
    colors: tuple[str, ...] | None = None


def _result_candidates(
    target: Any,
    results: Sequence[ViewerResult],
    *,
    highlights: bool,
    fields: bool,
    visibility: bool,
    include_pushed: bool,
    highlight_prefix: str,
    field_prefix: str,
) -> tuple[list[_Candidate], dict[str, str]]:
    """The columns of ``results`` on ``target`` before naming, and the results
    skipped (with why)."""
    n_obs = int(target.n_obs)
    index = target.obs_names
    open_cells = _open_cells(results)
    candidates: list[_Candidate] = []
    skipped: dict[str, str] = {}
    for result in sorted(results, key=lambda item: (item.kind, item.revision)):
        key = (result.source, result.kind, result.id)
        meta = result.meta
        colors: tuple[str, ...] | None = None
        provenance = {"kind": result.kind, "id": result.id, "pulled_from": result.source}
        if result.kind == "highlight":
            if not highlights:
                continue
            wanted = result.column or highlight_column(
                meta["pageName"], meta["pageId"], meta["label"], result.id, prefix=highlight_prefix
            )
            values = membership_column(
                n_obs, result.cells, open_cells=open_cells if result.known is None else result.known, index=index
            )
            info = {**provenance, "label": meta["label"], "tool": meta["tool"], "page": meta["pageName"],
                    "enabled": meta["enabled"]}
        elif result.kind in {"categorical", "continuous"}:
            origin = meta["origin"]
            if origin == "notebook" and not include_pushed:
                skipped[f"{result.kind}:{result.id}"] = _PUSHED_WORDS
                continue
            if not fields:
                continue
            wanted = result.column or f"{field_prefix}{meta['key']}"
            assert result.values is not None
            if result.kind == "categorical":
                values = categorical_column(
                    result.values,
                    meta["categories"],
                    cells=result.cells,
                    n_obs=n_obs,
                    missing_code=int(np.iinfo(result.values.dtype).max),
                    index=index,
                )
                # The colors the viewer shows it in (a live viewer's result
                # carries them; an obs-column CSV's does not).
                shown = meta.get("colors")
                colors = None if shown is None else tuple(shown)
            else:
                values = continuous_column(result.values, cells=result.cells, n_obs=n_obs, index=index)
            info = {**provenance, "key": meta["key"], "origin": origin}
        elif result.kind == "visibility":
            if not visibility:
                continue
            wanted = VISIBLE_COLUMN
            values = membership_column(n_obs, result.cells, open_cells=open_cells, index=index)
            info = provenance
        elif result.kind == "unsent":
            if fields:
                skipped[result.id] = _UNSENT_WORDS[meta["reason"]]
            continue
        else:
            continue
        candidates.append(_Candidate(key=key, wanted=wanted, values=values, info=info, colors=colors))
    return candidates, skipped


def _name_candidates(
    target: Any, candidates: Sequence[_Candidate], *, on_conflict: str
) -> tuple[list[_ColumnPlan], dict[str, Any]]:
    """The plans of ``candidates``, named (see :class:`_Naming`), and the
    ``pulled`` record they are named against."""
    record = _uns_record(target)
    previous = record.get(PULLED_KEY) or {}
    if not isinstance(previous, Mapping):
        raise RoundTripError("object-record", "uns['cellucid']['pulled'] must be a dictionary")
    columns = set(map(str, target.obs.columns))
    ours: dict[_ResultKey, str] = {}
    written_by: dict[str, str] = {}
    for column, info in previous.items():
        key = _key_of(info) if isinstance(info, Mapping) else None
        if key is None or column not in columns:
            continue
        ours[key] = str(column)
        written_by[str(column)] = key[0]
    naming = _Naming(on_conflict=on_conflict, existing=columns, ours=ours, written_by=written_by)
    plans = [
        _ColumnPlan(name=naming.name(candidate.wanted, candidate.key), values=candidate.values, metadata=candidate.info,
                    colors=candidate.colors)
        for candidate in candidates
    ]
    if naming.conflicts:
        raise RoundTripError(
            "pull-name-taken",
            "These obs columns exist already and no pull from the same source wrote them: "
            + ", ".join(repr(name) for name in naming.conflicts)
            + ". Pass on_conflict='replace' to overwrite them, on_conflict='suffix' to write "
            "beside them, or another highlight_prefix/field_prefix."
        )
    return plans, dict(previous)


def _pruned(
    target: Any, previous: Mapping[str, Any], plans: Sequence[_ColumnPlan], held: set[_ResultKey]
) -> list[str]:
    """The columns of an earlier viewer pull to remove: those whose result the
    viewer no longer holds, and those of a result this pull wrote under
    another name. A column a file pull wrote is never removed."""
    written = {plan.name for plan in plans}
    written_keys = {_key_of(plan.metadata) for plan in plans}
    remove = []
    for column, info in previous.items():
        key = _key_of(info) if isinstance(info, Mapping) else None
        if key is None or key[0] != VIEWER_SOURCE or column in written or column not in target.obs.columns:
            continue
        if key not in held or key in written_keys:
            remove.append(str(column))
    return sorted(remove)


def _gene_sets_of(results: Sequence[ViewerResult]) -> list[tuple[_ResultKey, str, dict[str, Any]]]:
    """Each gene set: the result it is, a name unique among them
    (:func:`unique_gene_set_name`), and its entry: its genes by identifier
    (the var index: ``adata.var_names``), and, from a viewer whose data
    mapping names the genes by a var column, the name it shows for each
    (``symbols``)."""
    sets = []
    taken: set[str] = set()
    for result in results:
        if result.kind != "geneSet":
            continue
        meta = result.meta
        sets.append((
            (result.source, result.kind, result.id),
            unique_gene_set_name(meta["name"], taken),
            {"genes": list(meta["genes"]), "description": meta["description"], "origin": meta["origin"],
             **({"symbols": list(meta["symbols"])} if meta.get("symbols") is not None else {})},
        ))
    return sets


def _merge_gene_sets(
    existing: Mapping[str, Any],
    brought: Sequence[tuple[_ResultKey, str, dict[str, Any]]],
    *,
    held: set[_ResultKey] | None,
) -> tuple[dict[str, Any], list[str], dict[str, list[str]]]:
    """``uns['cellucid']['gene_sets']`` with ``brought``: a set brought again
    replaces its earlier entry; with ``held`` (a viewer pull that prunes), a
    set of an earlier viewer pull the viewer no longer holds goes. Names are
    unique (:func:`unique_gene_set_name`). Returns the sets, the names
    removed, and each set brought by its name."""
    brought_keys = {key for key, _, _ in brought}
    merged: dict[str, Any] = {}
    removed: list[str] = []
    for name, entry in existing.items():
        key = _key_of({**entry, "kind": "geneSet"}) if isinstance(entry, Mapping) else None
        if key is not None and key in brought_keys:
            continue
        if key is not None and held is not None and key[0] == VIEWER_SOURCE and key not in held:
            removed.append(str(name))
            continue
        merged[str(name)] = entry
    taken = set(merged)
    names: dict[str, list[str]] = {}
    for key, name, entry in brought:
        final = unique_gene_set_name(name, taken)
        merged[final] = {**entry, "pulled_from": key[0], "id": key[2]}
        names[final] = list(entry["genes"])
    return merged, sorted(removed), names


def _write_pull(
    target: Any,
    plans: Sequence[_ColumnPlan],
    previous: Mapping[str, Any],
    remove: Sequence[str],
    *,
    gene_sets: Sequence[tuple[_ResultKey, str, dict[str, Any]]] | None,
    held_gene_sets: set[_ResultKey] | None,
    skipped: dict[str, str],
    names: WrittenNames,
) -> PullSummary:
    """Write the named columns and the gene sets (None: leave them) onto
    ``target`` at once, and record what was written. ``names``: what was
    renamed before, which the summary says too."""
    removed_sets: list[str] = []
    brought: dict[str, list[str]] = {}
    with whole_or_as_it_was(target):
        write_columns(target, plans, remove=list(remove))
        record = _uns_record(target)
        pulled = {
            str(name): info for name, info in previous.items() if name not in remove and name in target.obs.columns
        }
        pulled.update({plan.name: copy.deepcopy(plan.metadata) for plan in plans})
        record[PULLED_KEY] = pulled
        if gene_sets is not None:
            record[GENE_SETS_KEY], removed_sets, brought = _merge_gene_sets(
                dict(record.get(GENE_SETS_KEY) or {}), gene_sets, held=held_gene_sets
            )
        target.uns["cellucid"] = record
    return PullSummary(
        columns={plan.name: copy.deepcopy(plan.metadata) for plan in plans},
        renamed_columns=names.columns,
        renamed_categories=names.categories,
        removed=[*remove, *names.removed],
        gene_sets=brought,
        removed_gene_sets=removed_sets,
        skipped=skipped,
    )


def _require_pull_options(target: Any, flags: Mapping[str, object], prefixes: Mapping[str, object], on_conflict: object) -> str:
    for label, flag in flags.items():
        if type(flag) is not bool:
            raise RoundTripError("pull-option-type", f"{label} must be exactly True or False")
    for label, prefix in prefixes.items():
        if not isinstance(prefix, str):
            raise RoundTripError("pull-option-type", f"{label} must be a string")
    rule = _require_conflict_rule(on_conflict)
    if not hasattr(target, "obs") or not hasattr(target, "uns") or not hasattr(target, "n_obs"):
        raise RoundTripError("pull-object-type", "pull writes into an AnnData or a MuData")
    if getattr(target, "isbacked", False) and not is_mudata(target):
        raise RoundTripError("pull-object-backed", "A backed AnnData cannot take new obs columns; load it with adata.to_memory() first")
    return rule


def _said(summary: PullSummary, *, stacklevel: int) -> PullSummary:
    """The summary of a pull, what it left out said as a warning.

    A pull whose summary nobody looks at leaves something the person made out
    of the object (a result, or a name): it is said, with what writes it. A
    field this session pushed is in the object already and is not named."""
    left = {name: why for name, why in summary.skipped.items() if why != _PUSHED_WORDS}
    if left:
        warnings.warn(f"Not written:{_left_out_lines(left)}", UserWarning, stacklevel=stacklevel)
    return summary


def apply_results(
    target: Any,
    results: Sequence[ViewerResult],
    *,
    highlights: bool = True,
    fields: bool = True,
    visibility: bool = False,
    gene_sets: bool = True,
    include_pushed: bool = False,
    highlight_prefix: str = "cellucid_highlight__",
    field_prefix: str = "",
    on_conflict: str = "error",
    prune: bool = True,
    renames: bool = True,
) -> PullSummary:
    """Write a viewer's ``results`` onto ``target`` in place (see :func:`pull`)."""
    on_conflict = _require_pull_options(
        target,
        {"highlights": highlights, "fields": fields, "visibility": visibility,
         "gene_sets": gene_sets, "include_pushed": include_pushed, "prune": prune, "renames": renames},
        {"highlight_prefix": highlight_prefix, "field_prefix": field_prefix},
        on_conflict,
    )
    candidates, skipped = _result_candidates(
        target, results, highlights=highlights, fields=fields, visibility=visibility,
        include_pushed=include_pushed, highlight_prefix=highlight_prefix, field_prefix=field_prefix,
    )
    # A computed column whose values the browser lacks is still the viewer's.
    held = {
        (result.source, kind, result.id)
        for result in results
        for kind in (("categorical", "continuous") if result.kind == "unsent" else (result.kind,))
    }
    given = next((result.meta for result in results if result.kind == "names"), None)
    with whole_or_as_it_was(target):
        # The object's own names first: the columns written next are named beside the ones it has then.
        names = write_viewer_names(target, given, take_back=prune) if renames and given is not None else WrittenNames()
        plans, previous = _name_candidates(target, candidates, on_conflict=on_conflict)
        summary = _write_pull(
            target, plans, previous, _pruned(target, previous, plans, held) if prune else [],
            gene_sets=_gene_sets_of(results) if gene_sets else None,
            held_gene_sets=held if prune else None,
            skipped={**skipped, **names.skipped},
            names=names,
        )
    return _said(summary, stacklevel=4)


# ---------------------------------------------------------------------------
# The web app's exports
# ---------------------------------------------------------------------------


#: A cell the web app wrote an apostrophe before, so that a spreadsheet does not run it as a formula
#: (``csv-export.js`` ``csvText``).
_CSV_FORMULA = re.compile(r"'(?='*\s*[=+\-@][\s\S]*[(|!])")


def _csv_text(cell: str) -> str:
    """A cell's text: without the apostrophe the web app writes before a formula."""
    return cell[1:] if _CSV_FORMULA.match(cell) else cell


def _csv_categories(listed: str, name: str, kind: str, source: str) -> list[str] | None:
    """A column's cell of the categories row: a categorical's categories in
    the order the viewer wrote them (a JSON array of distinct strings),
    nothing for the other kinds."""
    if kind != "categorical":
        if listed != "":
            raise RoundTripError("pull-csv-categories-kind", f"{source}: the {kind} column {name!r} lists categories; only a categorical column does")
        return None
    if listed == "":
        raise RoundTripError(
            "pull-csv-categories-missing",
            f"{source}: the categorical column {name!r} lists no categories "
            f"(its cell of the {CATEGORIES_ROW!r} row holds them, as a JSON array of strings)"
        )
    try:
        categories = json.loads(listed)
    except ValueError:
        categories = None
    if not isinstance(categories, list) or not all(isinstance(category, str) for category in categories):
        raise RoundTripError(
            "pull-csv-categories-json",
            f"{source}: the categories of the categorical column {name!r} are not a JSON array of strings: {listed!r}"
        )
    seen: set[str] = set()
    for category in categories:
        if category in seen:
            raise RoundTripError("pull-csv-category-twice", f"{source}: the categorical column {name!r} lists the category {category!r} twice")
        seen.add(category)
    return categories


def _csv_column_result(
    name: str,
    kind: str,
    categories: list[str] | None,
    column: pd.Series,
    positions: np.ndarray,
    n_obs: int,
    *,
    source: str,
    revision: int,
) -> ViewerResult:
    """One CSV column as the result its kind row declares: ``highlight``
    (``true``/``false``; empty is unknown), ``categorical`` (labels, each one
    of ``categories`` exactly, the categories row's list, kept in its order;
    empty is no category) or ``continuous`` (numbers; empty is no value). A
    cell the file does not list is unknown, or has no value."""
    text = column.astype(str).str.strip()
    present = (text != "").to_numpy()
    order = np.argsort(positions, kind="stable")
    if kind == "highlight":
        lowered = text.str.lower()
        unreadable = present & ~lowered.isin(["true", "false"]).to_numpy()
        if unreadable.any():
            raise RoundTripError(
                "pull-csv-highlight",
                f"{source}: the highlight column {name!r} holds {text.iloc[int(np.flatnonzero(unreadable)[0])]!r}; "
                "a highlight column holds true, false or nothing"
            )
        members = positions[present & (lowered == "true").to_numpy()]
        return ViewerResult(
            kind="highlight", id=name, revision=revision, n_obs=n_obs,
            meta={"label": name, "tool": "annotation", "pageId": "csv", "pageName": source, "color": "#000000",
                  "enabled": True},
            cells=np.sort(members).astype(np.uint32), values=None, column=name, source=source,
            known=np.sort(positions[present]).astype(np.int64),
        )
    if kind == "continuous":
        numbers = pd.to_numeric(text.where(present, None), errors="coerce").to_numpy(dtype=np.float64)
        unreadable = present & np.isnan(numbers)
        if unreadable.any() or np.isinf(numbers).any():
            bad = int(np.flatnonzero(unreadable | np.isinf(numbers))[0])
            raise RoundTripError(
                "pull-csv-number",
                f"{source}: the continuous column {name!r} holds {text.iloc[bad]!r}; "
                "a continuous column holds finite numbers or nothing"
            )
        return ViewerResult(
            kind="continuous", id=name, revision=revision, n_obs=n_obs, meta={"key": name, "origin": "user"},
            cells=positions[order].astype(np.uint32), values=numbers[order], column=name, source=source,
        )
    assert categories is not None
    # Each label exactly as written (the categories row lists it so), never
    # trimmed; an empty cell has no category.
    labels = column.astype(str)
    labeled = (labels != "").to_numpy()
    found = pd.Categorical(labels, categories=pd.Index(categories, dtype=object)).codes.astype(np.int64)
    unlisted = labeled & (found < 0)
    if unlisted.any():
        raise RoundTripError(
            "pull-csv-category-unlisted",
            f"{source}: the categorical column {name!r} holds {labels.iloc[int(np.flatnonzero(unlisted)[0])]!r}, "
            f"which its categories (the {CATEGORIES_ROW!r} row) do not list"
        )
    dtype = _code_dtype(len(categories))
    codes = np.where(labeled, found, np.iinfo(dtype).max).astype(dtype)
    return ViewerResult(
        kind="categorical", id=name, revision=revision, n_obs=n_obs,
        meta={"key": name, "categories": categories, "origin": "user"},
        cells=positions[order].astype(np.uint32), values=codes[order], column=name, source=source,
    )


def read_obs_csv(path: str | os.PathLike[str], obs_names: pd.Index) -> list[ViewerResult]:
    """Read an obs-column CSV the web app exports: a header row (``obs_name``,
    then each column's name), a kind row (``kind``, then each column's kind:
    ``highlight``, ``categorical`` or ``continuous``), a categories row
    (``categories``, then each categorical column's categories as its legend
    lists them, an ordered column's in its own order, as a JSON array of
    strings, empty for the other kinds),
    then a row per cell. A categorical's categories are the categories row's,
    in its order, those no cell holds too; a label it does not list is
    refused. A cell the file does not list is unknown; a name this object
    does not have is refused."""
    path = Path(path).expanduser()
    with path.open(encoding="utf-8", newline="") as handle:
        frame = pd.read_csv(handle, dtype=str, keep_default_na=False, header=None).map(_csv_text)
    if (frame.shape[0] < 3 or frame.shape[1] < 1 or frame.iloc[0, 0] != OBS_NAME_COLUMN
            or frame.iloc[1, 0] != KIND_ROW or frame.iloc[2, 0] != CATEGORIES_ROW):
        raise RoundTripError(
            "pull-csv-header",
            f"{path.name}: an obs-column CSV starts with a header row whose first cell is {OBS_NAME_COLUMN!r}, "
            f"a kind row whose first cell is {KIND_ROW!r} (then each column's kind: {', '.join(CSV_KINDS)}) "
            f"and a categories row whose first cell is {CATEGORIES_ROW!r} (then each categorical column's "
            "categories, as a JSON array of strings)"
        )
    header = [str(value) for value in frame.iloc[0]]
    kinds = [str(value) for value in frame.iloc[1]]
    for name, kind in zip(header[1:], kinds[1:], strict=True):
        if kind not in CSV_KINDS:
            raise RoundTripError("pull-csv-kind", f"{path.name}: the column {name!r} is of kind {kind!r}, not one of {', '.join(CSV_KINDS)}")
    if len(set(header)) != len(header):
        raise RoundTripError("pull-csv-column-twice", f"{path.name}: a column is named twice")
    categories = [
        _csv_categories(str(listed), name, kind, path.name)
        for name, kind, listed in zip(header[1:], kinds[1:], frame.iloc[2, 1:], strict=True)
    ]
    rows = frame.iloc[3:].reset_index(drop=True)
    names = rows[0]
    if names.duplicated().any():
        raise RoundTripError("pull-csv-cell-twice", f"{path.name}: the cell {names[names.duplicated()].iloc[0]!r} is listed twice")
    if not obs_names.is_unique:
        raise RoundTripError("object-names-twice", "This object's obs names are not unique; make them unique (obs_names_make_unique()) first")
    positions = obs_names.get_indexer(names)
    if (positions < 0).any():
        unknown = names[positions < 0]
        raise RoundTripError(
            "pull-csv-cell-unknown",
            f"{path.name}: {len(unknown)} of its cells are not in this object (first: {unknown.iloc[0]!r})"
        )
    return [
        _csv_column_result(
            header[number], kinds[number], categories[number - 1], rows[number], positions.astype(np.int64),
            len(obs_names),
            source=path.name, revision=number,
        )
        for number in range(1, len(header))
    ]


def results_of_files(paths: Sequence[Path], target: Any) -> tuple[list[ViewerResult], list[Path]]:
    """The results of the web app's exports among ``paths`` (CSV and GMT), and
    the session files among them, which are applied as sessions."""
    results: list[ViewerResult] = []
    sessions: list[Path] = []
    revision = 1
    for path in paths:
        suffix = path.name.lower()
        if suffix.endswith(".csv"):
            for result in read_obs_csv(path, target.obs_names):
                results.append(result)
        elif suffix.endswith(".gmt"):
            for name, genes in read_gmt(path).items():
                results.append(ViewerResult(
                    kind="geneSet", id=name, revision=revision, n_obs=int(target.n_obs),
                    meta={"name": name, "description": "", "genes": genes, "origin": "user"},
                    cells=np.empty(0, dtype=np.uint32), values=None, source=path.name,
                ))
                revision += 1
        elif suffix.endswith(".cellucid-session"):
            sessions.append(path)
        else:
            raise RoundTripError(
                "pull-file-type",
                f"{path.name}: pull reads the web app's exports -- .csv (obs columns), .gmt (gene sets) "
                "and .cellucid-session files"
            )
    return results, sessions


def export_paths(source: str | os.PathLike[str] | Sequence[str | os.PathLike[str]]) -> list[Path]:
    """The files of ``source``: one file, a folder's exports, or a list of them."""
    items = [source] if isinstance(source, str | os.PathLike) else list(source)
    paths: list[Path] = []
    for item in items:
        path = Path(item).expanduser()
        if path.is_dir():
            paths.extend(
                sorted(
                    child for child in path.iterdir()
                    if child.is_file() and child.name.lower().endswith((".csv", ".gmt", ".cellucid-session"))
                )
            )
        elif path.is_file():
            paths.append(path)
        else:
            raise FileNotFoundError(f"{path} does not exist")
    if not paths:
        raise RoundTripError("pull-folder-empty", f"{source} holds no .csv, .gmt or .cellucid-session file to pull")
    return paths




# ---------------------------------------------------------------------------
# The one call
# ---------------------------------------------------------------------------


def pull(
    adata: Any,
    source: Any,
    *,
    highlights: bool = True,
    fields: bool = True,
    visibility: bool = False,
    gene_sets: bool = True,
    include_pushed: bool = False,
    highlight_prefix: str = "cellucid_highlight__",
    field_prefix: str = "",
    on_conflict: str = "error",
    prune: bool = True,
    renames: bool = True,
) -> PullSummary:
    """Write what was made in Cellucid onto ``adata`` in one call, in place.

    Every highlight group (a ``bool`` column each), every user-defined
    categorical field -- labels, annotations, clusters -- (``category``),
    every continuous field (``float32``), and every obs column computed in
    the viewer -- Leiden's labels, a QC metric, a Gene signature's scores --
    under its key, as the viewer lists it (``category`` or ``float32``), go
    to ``adata.obs``
    (a MuData's global ``obs``), and every gene set to
    ``adata.uns['cellucid']['gene_sets']``: its genes by identifier -- the
    var index, ``adata.var_names`` -- and, from a viewer whose data mapping
    names the genes by a var column (such as ``feature_name``), the names it
    shows for them (``symbols``).

    From a viewer, the object's own ``obs`` columns and their categories get
    the names you gave them there (clusters given cell types), in place, as
    :func:`~cellucid.apply_cellucid_session_to_anndata` renames them: their
    colors and scanpy's records that name them follow, two categories given
    one name become one, and a name another column has is never taken. The
    summary says each (``renamed_columns``, ``renamed_categories``), a later
    pull gives back a name you took back, and ``renames=False`` leaves every
    name as it is.

    A column's colors go with it as Scanpy keeps them,
    ``uns['<column>_colors']`` under the name it is written to: a categorical
    field gets the colors it is shown in, one a category in its order -- from
    a live viewer, the colors its view in focus shows it in (the result
    carries them); from a session file, its view in focus's recolors, else its
    ``palette`` (a field made from highlight pages: its pages' colors), else
    Cellucid's own category colors, as
    :func:`~cellucid.apply_cellucid_session_to_anndata` writes them; any other
    column written gets none (colors held under its name described another
    column, and are removed), and a column a viewer pull removes takes its
    colors with it.

    Parameters
    ----------
    adata : anndata.AnnData or mudata.MuData
        The object the viewer shows, with its cells in the same order. From
        a viewer, an object holding the viewer's cells in another order is
        refused (nothing is written), as is one read from a Cellucid-ready
        file in its stored order (``obs['cellucid_original_position']``;
        :func:`cellucid.restore_original_order` puts it back).
    source : AnnDataViewer, path, or list of paths
        A viewer (a notebook widget or a browser-tab viewer): what it holds,
        as it last sent it -- every result as it was made, and all of them
        whenever it opened its dataset, so a cell run after the work pulls it
        all, with no waiting -- or what the web app exports with no
        notebook: obs-column ``.csv`` files (a header row, ``obs_name``
        then each column's name; a kind row, ``kind`` then each column's
        kind, ``highlight``, ``categorical`` or ``continuous``; a
        categories row, ``categories`` then each categorical column's
        categories as its legend lists them, an ordered column's in its own
        order, as a JSON array of strings, empty for the other kinds; a row
        per cell; each column written as named, a categorical with the
        categories row's categories in its order), ``.gmt`` gene sets and
        ``.cellucid-session`` files (the state the session shows, its active
        history's head: its highlight groups, user-defined fields and gene
        sets, checked against ``adata`` as an apply checks it;
        :func:`~cellucid.apply_cellucid_session_to_anndata` applies another
        step, and the session's renames) -- one file, a list, or a folder of
        them.
    highlights, fields, visibility, gene_sets : bool
        Which results to write: highlight groups; user-defined fields and
        the obs columns computed in the viewer (a Gene signature's scores
        among them); the filter's visible cells (``cellucid_visible``, off
        by default); gene sets.
    include_pushed : bool
        Also write the fields this notebook pushed (``viewer.push``), which
        ``adata`` holds already.
    highlight_prefix, field_prefix : str
        Each highlight's column is ``<highlight_prefix><page>__<group>``
        (its page's name and its label, each run of characters other than
        ASCII letters and digits one ``_``: ``cellucid_highlight__QC__Doublets``,
        the name every Cellucid writer gives it; a second group of the same
        name ``_2``); each field's ``<field_prefix><key>``. A column of an
        obs-column CSV keeps the name the file gives it.
    on_conflict : {"error", "replace", "suffix"}
        What a column name that ``adata.obs`` has already does, when no pull
        from the same source (the viewer, or the same file) wrote it: raise
        (nothing is written), overwrite it, or write ``<name>_2`` beside it.
        A result an earlier pull wrote is written to the same column again,
        suffix and all.
    prune : bool
        For a viewer: remove the columns, and the gene sets, an earlier
        viewer pull wrote whose result the viewer no longer holds (a
        highlight deleted since). A result left out of this pull
        (``highlights=False``, a pushed field) keeps its column, and files
        never remove anything. A name an earlier pull gave, and the viewer no
        longer says, is taken back.
    renames : bool
        For a viewer: rename the object's own ``obs`` columns and their
        categories as they are called there.

    Returns
    -------
    PullSummary
        The columns written (``columns``), renamed (``renamed_columns``, and
        ``renamed_categories``), removed (``removed``), the gene
        sets brought (``gene_sets``) and removed (``removed_gene_sets``),
        and the results left out (``skipped``).

    Notes
    -----
    When the viewer opened a subsample, a cell it did not open is ``<NA>`` in
    a highlight column and missing in a field's: unknown, not "not
    selected"; a cell an obs-column CSV does not list is the same.
    ``adata.uns['cellucid']['pulled']`` records each column written, with
    where it came from (``pulled_from``) and the result it holds (``kind``,
    ``id``); each gene set in ``uns['cellucid']['gene_sets']`` the same.
    What a pull renames is recorded with every apply's renames
    (:func:`~cellucid.history_applied`).
    """
    from ..jupyter._viewer import AnnDataViewer

    if isinstance(source, AnnDataViewer):
        source._require_viewer_order(adata)
        return apply_results(
            adata,
            source.results,
            highlights=highlights,
            fields=fields,
            visibility=visibility,
            gene_sets=gene_sets,
            include_pushed=include_pushed,
            highlight_prefix=highlight_prefix,
            field_prefix=field_prefix,
            on_conflict=on_conflict,
            prune=prune,
            renames=renames,
        )
    from ._apply import session_columns

    on_conflict = _require_pull_options(
        adata,
        {"highlights": highlights, "fields": fields, "visibility": visibility,
         "gene_sets": gene_sets, "include_pushed": include_pushed, "prune": prune, "renames": renames},
        {"highlight_prefix": highlight_prefix, "field_prefix": field_prefix},
        on_conflict,
    )
    paths = export_paths(source)
    results, sessions = results_of_files(paths, adata)
    candidates, skipped = _result_candidates(
        adata, results, highlights=highlights, fields=fields, visibility=visibility,
        include_pushed=include_pushed, highlight_prefix=highlight_prefix, field_prefix=field_prefix,
    )
    sets = _gene_sets_of(results)
    for path in sessions:
        # The state the session shows (its active history's head), checked
        # as an apply checks it; its names are then settled with every other
        # column of this pull (on_conflict, reuse). A pull writes results;
        # renaming the object's own columns is apply_cellucid_session_to_anndata's.
        columns, session_sets, left_out = session_columns(path, adata)
        if fields:
            skipped.update(left_out)
        for column in columns:
            kind = str(column.metadata["kind"])
            if (kind == "highlight" and not highlights) or (kind != "highlight" and not fields):
                continue
            result_id = str(column.metadata.get("group_id") or column.metadata.get("field_id"))
            metadata = column.metadata
            wanted = (
                highlight_column(metadata["page_name"], metadata["page_id"], metadata["label"], result_id, prefix=highlight_prefix)
                if kind == "highlight"
                else f"{field_prefix}{metadata['key']}"
            )
            info = {**column.metadata, "id": result_id, "pulled_from": path.name}
            assert column.values is not None
            candidates.append(_Candidate(key=(path.name, kind, result_id), wanted=wanted, values=column.values, info=info,
                                         colors=column.colors))
        taken = {name for _, name, _ in sets}
        for entry in session_sets:
            sets.append((
                (path.name, "geneSet", entry["name"]),
                unique_gene_set_name(entry["name"], taken),
                {"genes": list(entry["genes"]), "description": entry["description"], "origin": "notebook"},
            ))
    plans, previous = _name_candidates(adata, candidates, on_conflict=on_conflict)
    summary = _write_pull(
        adata, plans, previous, [], gene_sets=sets if gene_sets else None, held_gene_sets=None, skipped=skipped,
        names=WrittenNames(),
    )
    return _said(summary, stacklevel=3)


# ---------------------------------------------------------------------------
# The other way: a column and the dataset's obs names
# ---------------------------------------------------------------------------


def read_obs_names(data: Any) -> pd.Index | None:
    """The obs names of what a viewer shows, by original position (the order
    the viewer names cells in): an AnnData or MuData object's, or those an
    AnnData or MuData file holds (read alone, nothing else); None for a format
    only the browser reads (``.loom``, 10x, MatrixMarket, R objects).

    A file in priority order (``uns['cellucid']['priority']``, as
    ``prepare()`` writes it) stores its rows in another order: its names are
    put back in original order, as the viewer reads it -- when the record
    describes the file's cells (:func:`cellucid.prepare_data._priority.stored_order`,
    the rule the viewer reads it by); a record that does not is reported and
    the names are taken as stored. An object's names follow the same rule:
    one read from such a file and still in its stored order is named in its
    original order, as it is served (:mod:`cellucid._served_store`)."""
    if hasattr(data, "obs_names"):
        from ..prepare_data._priority import stored_order_of

        names = pd.Index(data.obs_names)
        positions = stored_order_of(data).positions if hasattr(data, "uns") and hasattr(data, "obs") else None
        if positions is None:
            return names
        named = np.empty(len(names), dtype=object)
        named[positions] = np.asarray(names, dtype=object)
        return pd.Index(named, dtype=object)
    from .._anndata_files import (
        ANNDATA_KINDS,
        MUDATA_KINDS,
        _open_root,
        _text,
        classify_anndata_path,
    )

    store = classify_anndata_path(data)
    if store.kind not in ANNDATA_KINDS | MUDATA_KINDS:
        return None
    from anndata.io import read_elem

    from ..prepare_data._priority import ORIGINAL_POSITION_COLUMN, stored_order

    with _open_root(store) as root:
        obs = root["obs"]
        names = np.asarray(read_elem(obs[_text(obs.attrs.get("_index", "_index"))]), dtype=object)
        cellucid_uns = root["uns"]["cellucid"] if "uns" in root and "cellucid" in root["uns"] else None
        record = read_elem(cellucid_uns["priority"]) if cellucid_uns is not None and "priority" in cellucid_uns else None
        column = read_elem(obs[ORIGINAL_POSITION_COLUMN]) if ORIGINAL_POSITION_COLUMN in obs else None
        order = stored_order(record, names.size, column)
        if order.notice is not None:
            warnings.warn(f"{data}: {order.notice}", UserWarning, stacklevel=2)
        if order.positions is not None:
            in_original_order = np.empty_like(names)
            in_original_order[order.positions] = names
            names = in_original_order
        return pd.Index(names, dtype=object)


def _code_dtype(count: int) -> np.dtype:
    """The narrowest code type whose largest value is free for "no category"."""
    for dtype in (np.uint8, np.uint16, np.uint32):
        if count < np.iinfo(dtype).max:
            return np.dtype(dtype)
    raise RoundTripError("push-categories-many", f"{count} {plural(count, 'category', 'categories')} are more than a field holds")


def push_matched_by(values: Any, *, columns: bool = False) -> str:
    """How what is pushed is matched to the viewer's cells: ``"name"``, by the
    names the index of a Series or a DataFrame gives (a graph's ``columns``
    name cells too); ``"position"``, one value a cell in order: an array, or
    an index that only counts its rows."""
    named = row_names(values) is not None or (
        columns and isinstance(values, pd.DataFrame) and index_names(values.columns) is not None
    )
    return "name" if named else "position"


def _pushed_cells(given: pd.Index, obs_names: pd.Index | None, what: str) -> np.ndarray | None:
    """The original position of the cell each name of ``given`` (``what``, a
    refusal calls them) says; None where they are the viewer's cells, in order."""
    if obs_names is None:
        raise RoundTripError(
            "push-viewer-names-unknown",
            f"{what[0].upper()}{what[1:]} name cells, and this process cannot read the names of the viewer's cells (a format only the "
            "browser reads), so which cell each is for is not known: push an array (.to_numpy()), one a cell in the file's order"
        )
    if given.equals(obs_names):
        return None
    if not obs_names.is_unique:
        raise RoundTripError("push-viewer-names-twice", "The viewer's obs names are not unique: push an array in obs order instead")
    positions = obs_names.get_indexer(given)
    if (positions < 0).any():
        raise RoundTripError(
            "push-cell-unknown",
            f"{int((positions < 0).sum())} of {what} are not cells of the viewer's dataset (first: {given[positions < 0][0]!r})"
        )
    if pd.Index(positions).has_duplicates:
        raise RoundTripError("push-cell-twice", f"A cell is named twice by {what}")
    return np.asarray(positions, dtype=np.int64)


def _aligned(values: Any, *, n_obs: int, obs_names: pd.Index | None, thing: str, row: str) -> tuple[Any, np.ndarray | None]:
    """A pushed Series or DataFrame (``thing``, of one ``row`` a cell) with its
    rows by original position, and those positions (``uint32``), None for every
    cell in order: by the names its index gives them (every cell, or some), or
    as they are where it names none (:func:`.._cell_names.row_names`)."""
    given = row_names(values)
    if given is None:
        if len(values) != n_obs:
            raise RoundTripError(
                "push-cell-count",
                f"The {thing} has {len(values)} {plural(len(values), row)} for the viewer's {n_obs} {plural(n_obs, 'cell')}, and "
                f"names none of them: push one {row} per cell in order, or name the rows by obs names (a pandas index)"
            )
        return values, None
    positions = _pushed_cells(given, obs_names, f"the {thing}'s index names")
    if positions is None:
        return values, None
    order = np.argsort(positions, kind="stable")
    return values.iloc[order], None if positions.size == n_obs else positions[order].astype(np.uint32)


def embedding_push_params(values: Any, key: str, *, n_obs: int, obs_names: pd.Index | None) -> dict[str, Any]:
    """The parameters of the ``embedding.push`` action of one embedding,
    aligned to the viewer's cells: ``key``, ``n_obs``, ``cells`` (original
    positions as ``uint32``, ascending, or None for every cell in order),
    ``dimensions`` (2 or 3) and ``values`` (``float32``, the rows one after
    another; NaN for a cell without a position).

    A DataFrame is aligned by its index: the viewer's obs names (every cell,
    or some). An array is one row per cell, in ``obs`` order.
    """
    if isinstance(values, pd.DataFrame):
        frame = values
    else:
        array = np.asarray(values)
        if array.ndim != 2:
            raise RoundTripError("push-embedding-type", "push_embedding takes a 2-D array (adata.obsm['X_umap']) or a DataFrame indexed by obs names")
        frame = pd.DataFrame(array)
    if frame.shape[1] not in (2, 3):
        raise RoundTripError("push-embedding-width", f"An embedding has 2 or 3 coordinates a cell; this one has {frame.shape[1]}")
    frame, cells = _aligned(frame, n_obs=n_obs, obs_names=obs_names, thing="embedding", row="row")
    try:
        rows = np.ascontiguousarray(frame.to_numpy(dtype=np.float32, na_value=np.nan))
    except (TypeError, ValueError) as error:
        raise RoundTripError("push-embedding-numbers", "An embedding holds numbers") from error
    if np.isinf(rows).any():
        raise RoundTripError("push-embedding-infinite", "An embedding holds finite coordinates (NaN for a cell without a position)")
    return {
        "key": key,
        "n_obs": int(n_obs),
        "cells": cells,
        "dimensions": int(rows.shape[1]),
        "values": rows.reshape(-1),
    }


def graph_push_params(graph: Any, key: str, *, n_obs: int, obs_names: pd.Index | None) -> dict[str, Any]:
    """The parameters of the ``graph.push`` action of one neighbor graph over
    every cell of the viewer's dataset, in ``obs`` order: ``key``, ``n_obs``,
    ``cells`` (None: every cell), and the graph in compressed rows,
    ``indptr`` and ``indices`` as ``uint32`` and ``data`` as ``float32``.

    Takes a SciPy sparse matrix (``adata.obsp['connectivities']``) or a
    square array, a row and a column a cell in order, or a DataFrame, aligned
    by the obs names its index and columns give. Stored zeros are left out and
    duplicate entries summed, as SciPy holds a matrix in canonical form; the
    viewer checks the rest (symmetric, weights finite and not negative).
    """
    from scipy import sparse

    try:
        matrix = sparse.csr_matrix(graph)
    except (TypeError, ValueError) as error:  # What SciPy raises for no matrix of numbers; a lack of memory is said as one.
        raise RoundTripError("push-graph-type", "push_graph takes a SciPy sparse matrix (adata.obsp['connectivities']) or a square array") from error
    if matrix.shape != (n_obs, n_obs):
        raise RoundTripError(
            "push-graph-shape",
            f"The graph is {matrix.shape[0]} by {matrix.shape[1]} and the viewer's dataset has "
            f"{n_obs} {plural(n_obs, 'cell')}: a neighbor graph has a row and a column a cell"
        )
    if isinstance(graph, pd.DataFrame):
        # An axis nobody named lists the cells as the other does.
        rows, columns = index_names(graph.index), index_names(graph.columns)
        rows, columns = columns if rows is None else rows, rows if columns is None else columns
        for axis, named in enumerate((rows, columns)):
            positions = None if named is None else _pushed_cells(named, obs_names, "the graph's row and column names")
            if positions is not None:
                order = np.argsort(positions, kind="stable")
                matrix = matrix[:, order] if axis else matrix[order]
    matrix = matrix.astype(np.float32)
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    matrix.sort_indices()
    if matrix.nnz > np.iinfo(np.uint32).max:
        raise RoundTripError(
            "push-graph-entries",
            f"The graph holds {matrix.nnz} {plural(matrix.nnz, 'entry', 'entries')}, more than the viewer's graphs hold"
        )
    return {
        "key": key,
        "n_obs": int(n_obs),
        "cells": None,
        "indptr": matrix.indptr.astype(np.uint32),
        "indices": matrix.indices.astype(np.uint32),
        "data": np.ascontiguousarray(matrix.data, dtype=np.float32),
    }


def field_push_params(values: Any, key: str, *, n_obs: int, obs_names: pd.Index | None) -> dict[str, Any]:
    """The parameters of the ``field.push`` action of one column, aligned to
    the viewer's cells: ``key``, ``kind``, ``categories``, ``n_obs``,
    ``cells`` (original positions as ``uint32``, ascending, or None for every
    cell in order) and ``values`` (codes, the code type's largest value for no
    category, or ``float32`` with NaN for no value).

    A Series is aligned by its index: the viewer's obs names (every cell, or
    some, the rest without a value). An array or list, and a Series whose index
    only counts its rows, is one value per cell, in order. Categorical,
    string, object and bool values make a categorical (a bool's labels are
    ``"false"`` and ``"true"``, as cellucid-r pushes them), and so do integers
    holding identifiers past 2^53 (their exact decimal texts, as the viewer
    reads such a column); numbers a continuous field.
    """
    if isinstance(values, pd.Series):
        series = values
    elif isinstance(values, np.ndarray | list | tuple | pd.Index | pd.Categorical):
        series = pd.Series(values)
    else:
        raise RoundTripError("push-column-type", "push takes a pandas Series (e.g. adata.obs['leiden']), an array or a list")
    series, cells = _aligned(series, n_obs=n_obs, obs_names=obs_names, thing="column", row="value")
    dtype = series.dtype
    if holds_unsafe_integers(series):
        # Identifiers past 2^53 are their exact decimal text, as the viewer
        # reads such a column (``_exact_integers``).
        series = as_exact_text(series)
        dtype = series.dtype
    if dtype.kind == "b" or isinstance(dtype, pd.BooleanDtype):
        # A boolean column's labels are "false" and "true", in every language.
        labels = series.map({False: "false", True: "true"})
        present = set(labels.dropna())
        series = labels.astype(pd.CategoricalDtype([label for label in ("false", "true") if label in present]))
        dtype = series.dtype
    if isinstance(dtype, pd.CategoricalDtype) or dtype.kind in "OUS" or pd.api.types.is_string_dtype(dtype):
        categorical = series if isinstance(dtype, pd.CategoricalDtype) else series.astype("category")
        categories = [str(category) for category in categorical.cat.categories]
        if len(set(categories)) != len(categories):
            raise RoundTripError("push-category-twice", "Two categories read as the same text; rename them before pushing")
        if not categories:
            raise RoundTripError("push-column-empty", "The column has no value to push")
        codes = categorical.cat.codes.to_numpy().astype(np.int64)
        code_dtype = _code_dtype(len(categories))
        out = np.where(codes < 0, np.iinfo(code_dtype).max, codes).astype(code_dtype)
        kind, field_categories, field_values = "categorical", categories, out
    elif dtype.kind in "iuf":
        numbers = series.to_numpy(dtype=np.float64, na_value=np.nan)
        if bool(np.isinf(numbers).any()):
            raise RoundTripError("push-column-infinite", "The column holds an infinity; the viewer takes finite numbers (NaN for no value)")
        if bool((np.abs(numbers[np.isfinite(numbers)]) > np.finfo(np.float32).max).any()):
            raise RoundTripError(
                "push-column-float32",
                "The column holds a value beyond the float32 range the viewer takes (about 3.4e38); "
                "scale it first, or push its logarithm"
            )
        kind, field_categories, field_values = "continuous", None, numbers.astype(np.float32)
    else:
        raise RoundTripError("push-column-type", f"Values of dtype {dtype} cannot be pushed: push labels or numbers")
    return {
        "key": key,
        "kind": kind,
        "categories": field_categories,
        "n_obs": n_obs,
        "cells": cells,
        "values": field_values,
    }
