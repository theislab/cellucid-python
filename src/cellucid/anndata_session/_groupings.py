"""
The records that name an ``obs`` column, scanpy's and an enrichment's, and
what follows a column an apply renames: the one rule the web app, this
package and cellucid-r hold (``computed_structures.json`` ``groupings``, the web app's
``data/anndata/structure-homes.js`` ``GROUPINGS``).

A kind of record names the column in some of its members (``names``: a
Marker genes record's and an enrichment's ``params.groupby``, a
dendrogram's ``groupby``, PAGA's ``groups``, an embedding density's
``covariate``, the doublet scores' ``batched_by``), each a text or a list of one text, and scanpy may
key it by the column (``key``: ``dendrogram_<column>``, ``<column>_sizes``).
A root ``uns`` record is of the first kind whose ``names`` and ``holds`` it
holds all; one under a key a kind keys by the column is of that kind.

When an apply renames a column, every such record names it by its new name,
in the form it was, and one keyed by the column moves to the key of its new
name, replacing what the object held there (as a renamed column's colors
do: ``_columns.write_columns``). A record of any other structure is left as
it is: nothing in it is taken for a column's name.

A kind may name the column's categories too (``categories``: a Marker genes
record's fields, the groups of an enrichment's table, a dendrogram's leaves,
the samples of doublet scores): when
an apply renames a category, or writes a record computed by the names of
then, each is named as the category is called now
(:class:`CategoryNames`, :func:`category_names_after`; the web app's
``data/anndata/grouping-names.js``). Every other kind keeps its groups by
their places among the categories, which a rename keeps. The groups of an
enrichment of gene programs are the columns of a table of ``obsm``, which a
person may name (``of``): they follow those as the others follow a column's
categories.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, MutableMapping
from dataclasses import dataclass, field
from functools import cache
from typing import Any

import numpy as np
import pandas as pd

from ..data_mapping import own_name, shown_name
from ..session import CarriedResult
from ._columns import ShownColumns
from ._computed import (
    DecidedResult,
    OwnField,
    ValuesName,
    _folded,
    _own_codes_digest,
    computed_structures,
    element_name,
    element_of_name,
    own_categories_now,
)
from ._primitives import RoundTripError

#: Where a kind's key puts the column's name.
GROUPING_COLUMN = "<column>"


def groupings() -> dict[str, dict[str, Any]]:
    """The kinds of record that name a column, by id: each ``title``
    (the words the renamed column's note names it by), ``calls``, ``key``
    (or None), ``of`` (what a name is of: an ``obs`` column, or a table of
    ``obsm``, whose columns stand for the categories), ``names`` and
    ``holds`` (paths below the record), and
    ``categories`` (``{path, as, except}``: the members that name the
    column's categories, how, and the text that names none there)."""
    table: dict[str, dict[str, Any]] = computed_structures()["groupings"]
    return table


def groups_key(of: str, name: str) -> str:
    """What the names of groups are found by: an ``obs`` column's by its name, a table's by ``obsm/<table>``, which no
    column of a file is called (the web app's ``groupsKey``)."""
    return name if of == "obs" else f"{of}/{name}"


def renamed_column_note() -> str:
    """What goes with a column an apply renames, the note of its
    ``column-renamed`` row: its colors, and the kinds of :func:`groupings`
    by their titles, each once in the table's order (the web app's
    ``renamedColumnNote``, cellucid-r's ``.renamed_column_note()``)."""
    titles = list(dict.fromkeys(str(row["title"]) for row in groupings().values()))
    return (
        f"Its colors and the records that name it ({', '.join(titles)}) name it anew; "
        "uns records of other structures are left as they are."
    )


#: The renamed column's note (:func:`renamed_column_note`), made once from the shared table.
RENAMED_COLUMN_NOTE = renamed_column_note()


def column_names_after(columns: list[str], rename: Mapping[str, str], applied: list[dict[str, Any]]) -> dict[str, str]:
    """Each name a record may give an ``obs`` column by that names another
    column once this apply is made, to that column's name there (the web
    app's ``columnNamesAfter``): a column this apply renames, to its new
    name; a name an earlier apply renamed (``Provenance.renamed``, followed
    through every later one) that the object does not hold, to the name its
    column has now, as this apply leaves it (a record written now names a
    column by the session's key, which an earlier apply of another step may
    have renamed).

    ``columns``: the object's ``obs`` columns, the computed ones the apply
    writes among them; ``applied``: every earlier apply, oldest first. The
    renames of one apply are made at once: two names that change places are
    two renames of it."""
    held = set(columns)
    now: dict[str, str] = {}
    for record in applied:
        made = {entry["from"]: entry["to"] for entry in record["renamed"] if entry["kind"] == "column"}
        now = {name: made.get(current, current) for name, current in now.items()} | made
    names = dict(rename)
    for name, current in now.items():
        if name not in held and current in held:
            names[name] = rename.get(current, current)
    return names


def category_lists(column: str, now: list[str], applied: list[dict[str, Any]]) -> list[list[str]]:
    """What the categories of a column the object holds were called: ``now``,
    then before each earlier apply (``applied``, oldest first) that renamed
    one of them, latest first, by the same places. An apply that made two of
    them one ends the list: the categories before it were others."""
    lists = [list(now)]
    name = column
    for record in reversed(applied):
        relabeled = [entry for entry in record["renamed"] if entry["kind"] == "category" and entry["column"] == name]
        if relabeled:
            was = {entry["to"]: entry["from"] for entry in relabeled}
            before = [was.get(label, label) for label in lists[-1]]
            if len(was) < len(relabeled) or len(set(before)) < len(before):
                break
            lists.append(before)
        name = next((entry["from"] for entry in record["renamed"] if entry["kind"] == "column" and entry["to"] == name), name)
    return lists


@dataclass(frozen=True)
class CategoryNames:
    """What the categories of a column are called: ``lists``, the names they
    had at one time each, by place, what the object holds now first;
    ``after``, the names they have once the apply is made, by the same places
    (none where it makes two of them one: a record by the column says nothing
    of the groups there are then)."""

    lists: list[list[str]]
    after: list[str]


@dataclass(frozen=True)
class GroupingNames:
    """What the records of :func:`groupings` call columns and their categories once an apply
    is made: ``columns``, each name of a column that names another then, to
    that name (:func:`column_names_after`); by the column a record names,
    what its categories are called, for a record the object holds (``held``)
    and, by its element's name (:func:`._computed.element_name`), for one the
    apply writes, whose names are those of its run (``written``); those of a
    table's columns are among them by :func:`groups_key`. A column is
    named as the viewer shows it, as a record in the object's own ``uns``
    names it; one in a modality's names the modality's columns by their names
    there (:meth:`within`)."""

    columns: Mapping[str, str] = field(default_factory=dict)
    held: Mapping[str, CategoryNames] = field(default_factory=dict)
    written: Mapping[str, Mapping[str, CategoryNames]] = field(default_factory=dict)

    def categories(self, key: str) -> Mapping[str, CategoryNames]:
        """By column, what the record under ``key`` calls its categories."""
        return self.written.get(key, self.held)

    def within(self, modality: str | None) -> GroupingNames:
        """The names for the records of one ``uns``: the object's own (None) or a modality's, each record by its key there."""
        def names(by_column: Mapping[str, Any]) -> dict[str, Any]:
            return {key: value for column, value in by_column.items() if (key := own_name(column, modality)) is not None}

        elements = {name: element_of_name(name) for name in self.written}
        return GroupingNames(
            columns={column: key for column, to in names(self.columns).items() if (key := own_name(to, modality)) is not None},
            held=names(self.held),
            written={ref[1]: names(self.written[name]) for name, ref in elements.items() if ref is not None and ref[2] == modality},
        )


def category_names_after(names: list[str], categories: CategoryNames) -> dict[str, str]:
    """Each category of a record that is called otherwise now, to that name
    (the web app's ``categoryNamesAfter``). The list the record's names are
    read by is the one that holds the most of them; of several, one that holds
    them in order (two categories that took each other's names are told apart
    by their places), then the first."""
    best: tuple[int, bool, list[int]] = (0, False, [])
    for listed in categories.lists:
        place_of = {name: place for place, name in enumerate(listed)}
        places = [place_of.get(name, -1) for name in names]
        held = [place for place in places if place >= 0]
        candidate = (len(held), held == sorted(held), places)
        if candidate[:2] > best[:2] and candidate[0] > 0:
            best = candidate
    after = categories.after
    return {name: after[place] for name, place in zip(names, best[2], strict=False) if 0 <= place < len(after) and after[place] != name}


#: The structures whose records may name the categories of a column they were computed by (:func:`groupings`).
NAMING_STRUCTURES = frozenset({"uns.hierarchy", "uns.record"})


@dataclass(frozen=True)
class GroupingCategories:
    """What the categories of columns are called once an apply is made
    (:func:`grouping_categories_of`): ``of`` an ``obs`` column the object
    holds (None where it holds no categories), and by column those a record of
    the object's is renamed by (``held``) and, by its element's name, a record the
    apply writes (``written``), as :class:`GroupingNames` holds them."""

    of: Callable[[str], CategoryNames | None]
    held: dict[str, CategoryNames]
    written: dict[str, dict[str, CategoryNames]]


def grouping_categories_of(
    decided: list[DecidedResult], obs: ShownColumns, labels: Any, applied: list[dict[str, Any]],
    *, carried: Mapping[ValuesName, CarriedResult], fields: Mapping[str, OwnField], replaced: Mapping[str, pd.Series],
    column_of: Callable[[str], str | None],
) -> GroupingCategories:
    """What the records that name a column call its categories once the apply is
    made: the object's own records, those of each column this apply names
    anew; the records each computed result brings, those of every column it
    read, by what the run called them. A column two of whose categories this
    apply makes one gives none, and one written over from a field of the
    person's own its new names only while each cell keeps its group. The
    arguments are :func:`._computed.follow_labelings`'s."""
    from ._labels import _labels_of, label_text

    def texts(column: pd.Series) -> list[str] | None:
        held = _labels_of(column)
        return None if held is None else [label_text(category) for category in held]

    @cache
    def of(column: str) -> CategoryNames | None:
        stored = obs[column]
        now = texts(stored)
        if now is None:
            return None
        after = labels.relabeled.get(column, now)
        over = None if column in labels.rename else replaced.get(column)
        if over is not None:
            same = (isinstance(stored.dtype, pd.CategoricalDtype) and isinstance(over.dtype, pd.CategoricalDtype)
                    and len(stored.cat.categories) == len(over.cat.categories) and np.array_equal(stored.cat.codes, over.cat.codes))
            after = (texts(over) or []) if same else []
        return CategoryNames(lists=category_lists(column, now, applied), after=after)

    held: dict[str, CategoryNames] = {}
    for column in dict.fromkeys([*labels.relabeled, *replaced]):
        names = of(column)
        if names is not None and names.after and names.after != names.lists[0]:
            held[column] = CategoryNames(lists=names.lists[:1], after=names.after)
    written: dict[str, dict[str, CategoryNames]] = {}
    for each in decided:
        for entry in each.entries:
            element = entry.element
            if (
                each.result is None or element["slot"] != "uns"
                or element["structure"] not in NAMING_STRUCTURES or entry.status not in ("write", "replace")
            ):
                continue
            own = each.result.get("own") or {}
            by_column: dict[str, CategoryNames] = {}
            for read in each.result["recipe"]["inputs"]:
                if read["slot"] != "obs":
                    continue
                key, note = shown_name(read["key"], read.get("modality")), own.get(read["role"])
                source = column_of(key) if note is None else None
                if source is not None:
                    names = of(source)
                    if names is not None:
                        by_column[key] = names
                elif note is not None and note["categories"] is not None:
                    now = own_categories_now(each.result, read["role"], fields, carried)
                    if now is not None:
                        by_column[key] = CategoryNames(lists=[[label_text(category) for category in note["categories"]]], after=now)
            written[element_name("uns", element["key"], element.get("modality"))] = by_column
    return GroupingCategories(of=of, held=held, written=written)


@dataclass(frozen=True)
class TableOfGroups:
    """The groups of an analysis result that are the columns of a computed
    table, as gene programs are (the web app's ``TableOfGroups``): the
    ``result`` the table is of, by its id; of each group, its column's name at
    that run (``columns``) and what it was called at this one (``names``)."""

    result: str
    columns: list[str]
    names: list[str]


@dataclass(frozen=True)
class GroupedBy:
    """The groups of an analysis result, as it names them (the web app's
    ``GroupedBy``): ``group_by``, the field they are the categories of;
    ``column``, the column that was (``key``, ``modality`` and, for a field of
    the person's own, its id ``user`` and what it said of every cell,
    ``values``), with its ``categories`` at the run; each group's name
    (``names``) and its place among those categories (``places``: -1 for small
    groups pooled)."""

    group_by: str
    column: Mapping[str, Any]
    categories: list[str]
    names: list[str]
    places: list[int]


def grouped_by(group_by: str, grouping: Any, names: list[str], places: Any) -> GroupedBy:
    """The :class:`GroupedBy` a result says by its ``grouping`` and the place
    of each group; refused where it holds none."""
    columns = grouping.get("columns") if isinstance(grouping, dict) else None
    categories = grouping.get("categories") if isinstance(grouping, dict) else None
    if not columns or not isinstance(categories, list) or not isinstance(places, list) or len(places) != len(names):
        raise RoundTripError("apply-result-content", "A result must say the column its groups are the categories of, and which")
    return GroupedBy(group_by=group_by, column=columns[0], categories=[str(category) for category in categories], names=names, places=places)


def group_names_of(
    grouped: GroupedBy | TableOfGroups, *, rename: Mapping[str, str], source_of: Callable[[str], str | None],
    categories_of: Callable[[str], CategoryNames | None], fields: Mapping[str, OwnField], tables: Mapping[str, Mapping[str, str]],
) -> tuple[str | None, list[str]]:
    """What the column a result's groups are of and those groups are called
    once the apply is made (the web app's ``groupNamesOf``). A field of the
    person's own names them by their places while it says of every cell what
    it said at the run; one changed since, a field the apply does not write,
    and small groups pooled keep the names the result has. The columns of a
    computed table are called as the table's are, or as at the run where the
    step has that result no more; the table's own name is the result's (None).

    ``rename``: the columns the apply renames; ``source_of``,
    ``categories_of``: the column the object holds that the session calls so,
    and what its categories are called; ``fields``: each field of the
    person's own, by its id; ``tables``: by the id of a computed result, each
    column of its table by its name at the run
    (:class:`._table_columns.TableColumns`)."""
    from ._labels import label_text

    if isinstance(grouped, TableOfGroups):
        called = tables.get(grouped.result, {})
        return None, [called.get(column, name) for column, name in zip(grouped.columns, grouped.names, strict=True)]
    column = grouped.column

    def placed(named: list[str]) -> list[str]:
        return [named[place] if 0 <= place < len(named) else name for name, place in zip(grouped.names, grouped.places, strict=True)]

    if column.get("user") is not None:
        now = fields.get(column["user"])
        if now is None or now.status == "not-applied" or now.values is None:
            return grouped.group_by, grouped.names
        same = _own_codes_digest(now.values, None) == column.get("values")
        return now.key, placed([label_text(category) for category in now.values.cat.categories]) if same else grouped.names
    key = shown_name(column["key"], column["modality"])
    source = source_of(key)
    of = None if source is None else categories_of(source)
    after = {} if of is None else category_names_after(grouped.categories, of)
    return key if source is None else rename.get(source, source), placed([after.get(name, name) for name in grouped.categories])


def moved_grouping_key(key: str, names: Mapping[str, str]) -> str | None:
    """The key a record under ``key`` moves to once the columns ``names``
    renames are renamed (a kind scanpy keys by its column, of a column
    renamed), or None when it stays."""
    for row in groupings().values():
        pattern = row["key"]
        if pattern is None:
            continue
        before, after = pattern.split(GROUPING_COLUMN)
        if len(key) <= len(before) + len(after) or not key.startswith(before) or not key.endswith(after):
            continue
        to = names.get(key[len(before): len(key) - len(after)])
        if to is not None:
            return f"{before}{to}{after}"
    return None


def _member(record: Any, path: list[str]) -> Any:
    """The member of ``record`` at ``path``, a data frame's its column of that name, or None."""
    value = record
    for member in path:
        if not isinstance(value, (Mapping, pd.DataFrame)) or member not in value:
            return None
        value = value[member]
    return value


def grouping_of(record: Any) -> dict[str, Any] | None:
    """The kind of record ``record`` is that names a column by a member,
    told by the members it holds, or None."""
    if not isinstance(record, Mapping):
        return None
    for row in groupings().values():
        if row["names"] and all(_member(record, path) is not None for path in [*row["names"], *row["holds"]]):
            return row
    return None


def grouping_name(value: Any) -> str | None:
    """A column's name as a member holds it: a text, or a list of one text
    (as scanpy keeps a dendrogram's ``groupby``); None for anything else."""
    if isinstance(value, str):
        return value
    if isinstance(value, (list, tuple, np.ndarray)) and len(value) == 1 and isinstance(value[0], str):
        return value[0]
    return None


def _names_held(value: Any, form: str) -> list[str] | None:
    """The names a member holds, by how it holds them (``as`` of a kind's
    ``categories``; a column's name, a text or a list of one, as ``text``), or
    None where it holds none so."""
    if form == "text" and isinstance(value, str):
        return [value]
    if form == "fields":
        names = getattr(getattr(value, "dtype", None), "names", None)
        return None if names is None else list(names)
    if form == "columns":
        listed = list(value.columns) if isinstance(value, pd.DataFrame) else None
    elif form == "keys":
        listed = list(value) if isinstance(value, Mapping) else None
    else:
        listed = list(value) if isinstance(value, (list, tuple, np.ndarray, pd.Series, pd.api.extensions.ExtensionArray)) and np.ndim(value) == 1 else None
    return listed if listed is not None and all(isinstance(name, str) for name in listed) else None


def _with_names(value: Any, form: str, names: list[str]) -> Any:
    """``value`` holding ``names`` in place of the ones it holds, in its form."""
    if isinstance(value, str):
        return names[0]
    if form == "fields":
        # A record array holding text of any length is not viewed under another type: its fields are taken over.
        out = np.empty(value.shape, dtype=[(name, value.dtype[at]) for at, name in enumerate(names)])
        for old, name in zip(value.dtype.names, names, strict=True):
            out[name] = value[old]
        return out.view(type(value))
    if form == "columns":
        out = value.copy(deep=False)
        out.columns = pd.Index(names, name=value.columns.name, dtype=object if value.columns.dtype.kind == "O" else value.columns.dtype)
        return out
    if form == "keys":
        return dict(zip(names, value.values(), strict=True))
    if isinstance(value, np.ndarray):
        return np.array(names, dtype=None if value.dtype.kind == "U" else value.dtype)
    if isinstance(value, pd.Series):
        return pd.Series(names, index=value.index, name=value.name, dtype="category" if isinstance(value.dtype, pd.CategoricalDtype) else value.dtype)
    return type(value)(names) if isinstance(value, (list, tuple)) else pd.array(names, dtype=value.dtype)


def _can_hold(names: list[str], held: list[str], form: str) -> bool:
    """Whether a member can hold ``names`` in place of ``held``: no two groups
    by one name, and, where the names are paths of a store, each a path of its
    own (the names given to keys are: ``portable_names``)."""
    from ..prepare_data._inputs import require_element_key

    paths = form in ("columns", "keys")
    if len({_folded(name) if paths else name for name in names}) != len(set(held)):
        return False
    if form != "columns":
        return True
    try:
        for name in names:
            require_element_key(name, "The group")
    except (TypeError, ValueError):
        return False
    return "_index" not in names


def renamed_grouping(record: Any, columns: Mapping[str, str], categories: Mapping[str, CategoryNames]) -> Any:
    """``record`` with each member of its kind that names a column, or a
    category of it, called otherwise (``columns``: old name to new;
    ``categories``: by the column as the record names it) naming it anew, in
    its form; ``record`` itself when it names none (every record is copied on
    the way to a member changed). A record two of whose groups would take one
    name, or whose data frame would name a column as no store can, keeps the
    names of its groups, all of them. The samples of doublet scores are keys
    of a mapping: each is under its category's name as a store can name it
    (``portable_names``), as the web app's run writes it."""
    from ..prepare_data._inputs import portable_names

    row = grouping_of(record) if columns or categories else None
    if row is None:
        return record
    out = record
    for path in row["names"] if row["of"] == "obs" else ():
        value = _member(out, path)
        name = grouping_name(value)
        to = None if name is None else columns.get(name)
        if to is not None:
            out = _with_member(out, path, _with_names(value, "text", [to]))
    called = grouping_name(_member(record, row["names"][0]))
    of = None if called is None or not row["categories"] else categories.get(groups_key(row["of"], called))
    if of is None:
        return out
    held = [(member, _names_held(_member(record, member["path"]), member["as"])) for member in row["categories"]]
    # Every group any member names: the one a Marker genes record compares with is among no tested ones.
    groups = dict.fromkeys(name for member, names in held for name in names or [] if name != member["except"])
    keyed = any(member["as"] == "keys" for member in row["categories"])
    if keyed:
        # A key is read by its category's own name (as scanpy holds it in memory) or by the one a store can hold.
        of = CategoryNames(lists=[*of.lists, *map(portable_names, of.lists)], after=of.after)
    after = category_names_after(list(groups), of)
    keys = dict(zip(of.after, portable_names(of.after), strict=True)) if keyed else {}
    named = out
    for member, names in held:
        called_now = {name: keys[to] for name, to in after.items()} if member["as"] == "keys" else after
        renamed = None if names is None else [called_now.get(name, name) for name in names]
        if names is None or renamed is None or renamed == names:
            continue
        if member["except"] is not None and member["except"] in (names[0], renamed[0]):
            continue
        if not _can_hold(renamed, names, member["as"]):
            return out
        named = _with_member(named, member["path"], _with_names(_member(record, member["path"]), member["as"], renamed))
    return named


def _with_member(record: Any, path: list[str], value: Any) -> Any:
    """``record`` with the member at ``path`` set to ``value``, every record and data frame on the way copied."""
    first, *rest = path
    member = value if not rest else _with_member(record[first], rest, value)
    return record.assign(**{first: member}) if isinstance(record, pd.DataFrame) else {**record, first: member}


def rename_groupings(uns: MutableMapping[str, Any], names: GroupingNames) -> None:
    """Name each column and category ``names`` calls otherwise by its new name
    in every record of an ``uns`` of a kind that names it (``names``: by the
    names its records give columns, :meth:`GroupingNames.within`), and move
    each keyed by such a column to the key of the new name, replacing what was
    there; every other record, ``uns['cellucid']`` among them, as it is."""
    if not names.columns and not names.held and not names.written:
        return
    moved: dict[str, str] = {}
    for key in list(uns):
        to = None if key == "cellucid" else moved_grouping_key(str(key), names.columns)
        if to is not None:
            moved[str(key)] = to
    held = {key: uns.pop(key) for key in moved}
    for key in list(uns):
        if key == "cellucid":
            continue
        renamed = renamed_grouping(uns[key], names.columns, names.categories(str(key)))
        if renamed is not uns[key]:
            uns[key] = renamed
    for key, to in moved.items():
        uns[to] = renamed_grouping(held[key], names.columns, names.categories(key))
