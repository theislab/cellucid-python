"""
What the names a history uses are called in an object that earlier applies
renamed columns and categories of: the one rule of an apply, the web app's
(``app/history/names-held.js``) and cellucid-r's (``R/session-names.R``) too.

A history calls every column and every category what its dataset called it
when the history began, and says beside it what the person calls it at a step.
The object an apply meets may hold another name by then. Each apply that
renamed something recorded it (``uns['cellucid']['history_applied']``,
``Provenance.renamed``): the renames of one apply are made at once, and one
that made categories one lists every one of them, that whose name they took as
renamed to itself. Undoing the records one after another gives the names the
object had at every time (:func:`names_over_time`).

- **Which time a history speaks of** (:func:`read_names`). One applied to the
  object before speaks of a time before its first apply. Of the times left,
  the ones that held the most of the names the step uses; in the object a
  viewer shows (a pull), now when it is one of them.
- A name those times read as one column (or category) is that one, whatever it
  is called now. Read as two, it is not applied, and its row says which two. A
  name none of them held is the one another rename of the step calls so (a
  category renamed, and renamed again in a copy that held the first name),
  else the one any other time called so.
- **What the step leaves** (:func:`plan_names`). Each column and category it
  names gets its name at the step. One it does not name keeps the name it has,
  but for a name an apply on the step's line of the history gave (the step
  applied then leads to this one, or this one to it): the person took that
  rename back, and it is called again what it was before it.
- Two categories become one only where the step makes them one. Those an
  earlier apply made one stay one: renamed together, or, where the step calls
  them two names, not at all.

Every name is a text (a category's its label's, :func:`._labels.label_text`),
and a column's is the one the viewer shows it by: a column of a MuData's
modality is ``<modality>:<column>`` (:class:`._columns.ShownColumns`).
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from ..data_mapping import shown_name
from ._computed import DecidedResult, _Decided, computed_applied, element_of_name
from ._groupings import column_names_after

#: The names an object had at one time, each to the place of its column (or category) now.
_Time = Mapping[str, int]


def names_over_time(now: Sequence[str], applied: Sequence[Mapping[str, Any]], column: str | None = None) -> tuple[list[_Time], list[list[int]]]:
    """The names an object had at every time: ``times[n]``, once its last
    ``n`` applies are undone, each name then to the place of its column (or
    category) now; and, by place, the applies that renamed it (each by its
    index in ``applied``, oldest first), the last first. ``now``: its ``obs``
    columns, or the categories of ``column`` as it calls it."""
    name = column
    at: dict[str, int] = {label: place for place, label in enumerate(now)}
    times: list[_Time] = [at]
    renamers: list[list[int]] = [[] for _ in now]
    for index in range(len(applied) - 1, -1, -1):
        renamed = applied[index]["renamed"]
        made = [entry for entry in renamed if (entry["kind"] == "column" if column is None else entry["kind"] == "category" and entry["column"] == name)]
        if made:
            given = {entry["to"] for entry in made}
            before = {label: place for label, place in at.items() if label not in given}
            for entry in made:
                place = at.get(entry["to"])
                if place is None:
                    continue
                before[entry["from"]] = place
                if entry["from"] != entry["to"] and index not in renamers[place]:
                    renamers[place].append(index)
            at = before
        times.append(at)
        if column is not None:
            name = next((entry["from"] for entry in renamed if entry["kind"] == "column" and entry["to"] == name), name)
    return times, renamers


def earlier_names(now: Sequence[str], applied: Sequence[Mapping[str, Any]]) -> list[tuple[str, str]]:
    """Each name a column had at some time and has not now, with the one it
    has: what a record of the object that knows the column by an earlier name
    is found under."""
    times, _ = names_over_time(now, applied)
    return list(dict.fromkeys((was, now[place]) for at in times for was, place in at.items() if was != now[place]))


@dataclass(frozen=True)
class Place:
    """Where a name is in the object: its ``place``, or None; ``among``, the
    places it had where they differ (none where no time held the name)."""

    place: int | None
    among: tuple[int, ...] = ()


@dataclass(frozen=True)
class NamesRead:
    """How a history's names read in an object (:func:`read_names`)."""

    now: Sequence[str]
    times: list[_Time]
    likely: list[_Time]
    renamers: list[list[int]]
    brought: frozenset[str]

    def _read(self, name: str, among: list[_Time]) -> Place:
        if name in self.brought:
            return Place(list(self.now).index(name))
        places = sorted({at[name] for at in among if name in at})
        return Place(places[0]) if len(places) == 1 else Place(None, tuple(places))

    def at(self, name: str) -> Place:
        """The place of a name at the times the history may speak of."""
        return self._read(name, self.likely)

    def ever(self, name: str) -> Place:
        """The place of a name at any time."""
        return self._read(name, self.times)

    def called(self, place: int) -> list[list[str]]:
        """The names of a place at each of the times the history may speak of."""
        return [
            [name for name, held in at.items() if held == place and (name not in self.brought or self.now[place] == name)]
            for at in self.likely
        ]

    def before(self, place: int, on_line: Callable[[int, int], bool]) -> list[str] | None:
        """The names of a place before the last applies that renamed it, as
        far back as ``on_line`` takes them; None when it does not take the
        last."""
        since = None
        for index in self.renamers[place]:
            if not on_line(index, place):
                break
            since = index
        if since is None:
            return None
        return [name for name, held in self.times[len(self.times) - 1 - since].items() if held == place]


def read_names(
    now: Sequence[str], applied: Sequence[Mapping[str, Any]], *, history: str, names: Sequence[str], column: str | None = None,
    brought: frozenset[str] = frozenset(), shown: bool = False,
) -> NamesRead:
    """How a history (by its id) reads in an object: ``names``, those of the
    object's columns (or of the categories of ``column``) the step uses;
    ``brought``, the names the apply itself brings (a computed column it
    writes): each is that column's; ``shown``, whether the object is the one
    the history's viewer shows."""
    times, renamers = names_over_time(now, applied, column)
    first = next((index for index, record in enumerate(applied) if record["history"] == history), None)
    may = times if first is None else times[len(applied) - first:]
    holding = [sum(name in at for name in names) for at in may]
    most = max(holding)
    likely = [at for at, held in zip(may, holding, strict=True) if held == most]
    if shown and likely[0] is times[0]:
        likely = likely[:1]
    return NamesRead(now=now, times=times, likely=likely, renamers=renamers, brought=brought)


@dataclass
class PlannedName:
    """One rename of a step, or one name it takes back, as the apply leaves
    it: ``place`` in the object (None: ``among`` says which it can be, none
    when the object has no such name), ``name``, what that is called once the
    apply is made (of a rename of a rename, the last), and ``status``:
    ``write``; ``unchanged``, it is called so already; ``said``, another
    writes the same; ``absent``; ``several``; ``together``, the object holds
    it as one with others the step calls another name (``held``: what they
    were called); ``taken``, another has the name."""

    place: int | None
    among: tuple[int, ...]
    name: str
    status: str
    held: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class PlannedNames:
    """What a step's renames do to the columns of an object, or to one
    column's categories: ``entries``, of each rename; ``back``, of each name
    taken back; ``after``, the names once the apply is made, by place;
    ``joined``, those of them two or more places have."""

    entries: list[PlannedName]
    back: list[PlannedName]
    after: list[str]
    joined: set[str]


def _found(read: NamesRead, renames: Sequence[tuple[str, str]]) -> tuple[list[Place], set[int], set[int]]:
    """The place each rename is of: at the history's own time, else through
    another rename (``followed``: the renames another goes on from), else at
    any time (``late``)."""
    found = [read.at(was) for was, _ in renames]
    followed: set[int] = set()
    again = True
    while again:
        again = False
        for index, (was, _) in enumerate(renames):
            if found[index].place is not None or found[index].among:
                continue
            first = next(
                (other for other, (before, to) in enumerate(renames) if other != index and to == was and before != to and found[other].place is not None),
                None,
            )
            if first is not None:
                found[index] = Place(found[first].place)
                followed.add(first)
                again = True
    late: set[int] = set()
    for index, (was, _) in enumerate(renames):
        if found[index].place is None and not found[index].among:
            found[index] = read.ever(was)
            late.add(index)
    return found, followed, late


def plan_names(
    now: Sequence[str], read: NamesRead, renames: Sequence[tuple[str, str]], *, merges: bool, on_line: Callable[[int, int], bool],
) -> PlannedNames:
    """What a step's ``renames`` (each name to its new one, in its order) do.

    ``merges``: whether two may become one (categories do, columns never);
    ``on_line(apply, place)``: whether the step an earlier apply applied and
    this one are on one line of one history, which knows what is at the
    place."""
    found, followed, late = _found(read, renames)
    entries = [
        PlannedName(place=at.place, among=at.among, name=to, status="write" if at.place is not None else "several" if at.among else "absent")
        for at, (_, to) in zip(found, renames, strict=True)
    ]

    # The name each place gets: the one the last of its renames says, where the step calls it one name.
    target: dict[int, str] = {}
    named = list(dict.fromkeys(entry.place for entry in entries if entry.place is not None))
    for place in named:
        of = [index for index, entry in enumerate(entries) if entry.place == place]
        of_late = [index for index in of if index in late]
        names = list(dict.fromkeys(renames[index][1] for index in of_late or of if index not in followed))
        said = {renames[index][0] for index in of} | set(names)
        # Ones an earlier apply made one, of which the step names some and leaves the others their own names.
        apart = None if of_late else next((called for called in read.called(place) if any(name not in said for name in called)), None)
        for index in of:
            if len(names) == 1 and apart is None:
                target[place] = entries[index].name = names[0]
            else:
                entries[index].status = "together"
                entries[index].held = apart if apart is not None else [renames[other][0] for other in of]

    # The names taken back: ones the step's line gave, which the step does not say.
    back: list[PlannedName] = []
    for place, name in enumerate(now):
        were = None if place in named else read.before(place, on_line)
        if were is None or were == [name]:
            continue
        if len(were) == 1:
            target[place] = were[0]
        back.extend(
            PlannedName(place=place, among=(), name=was, status="together" if len(were) > 1 else "write", held=were) for was in were if was != name
        )
    every = [*entries, *back]

    def says(place: int) -> bool:
        """Whether the name a place has once the apply is made is the step's own word for it."""
        return place in target or (all(entry.place != place for entry in every) and all(called == [now[place]] for called in read.called(place)))

    # No two of one name, but categories the step makes one.
    again = True
    after: list[str] = []
    places: dict[str, list[int]] = {}
    while again:
        again = False
        after = [target.get(place, name) for place, name in enumerate(now)]
        places = {}
        for place, name in enumerate(after):
            places.setdefault(name, []).append(place)
        for those in places.values():
            if len(those) == 1 or (merges and all(says(place) for place in those)):
                continue
            changed = [place for place in target if place in those and after[place] != now[place]]
            # Of columns that all come to the name, the first has it.
            for place in changed[1:] if not merges and len(changed) == len(those) else changed:
                del target[place]
                for entry in every:
                    if entry.place == place and entry.status == "write":
                        entry.status = "taken"
                again = True

    # What each comes to.
    written: set[int] = set()
    for entry in every:
        if entry.status != "write" or entry.place is None:
            continue
        if now[entry.place] == entry.name:
            entry.status = "unchanged"
        elif entry.place in written:
            entry.status = "said"
        written.add(entry.place)
    return PlannedNames(entries=entries, back=back, after=after, joined={name for name, those in places.items() if len(those) > 1})


#: What to do where a name of the session may be two of the object's.
_APPLY_ELSEWHERE = (
    "Apply the session to the dataset it was made on, or, if that is this object as it is now, delete the object's record "
    "of the earlier applies first (uns['cellucid']['history_applied'] in Python)."
)


def several_columns_note(key: str, columns: Sequence[str]) -> str:
    """A column of the session's that may be several of the object's."""
    return f'''The session's "{key}" may be {" or ".join(f"obs['{name}']" for name in columns)} here, which earlier applies renamed. {_APPLY_ELSEWHERE}'''


def several_categories_note(column: str, category: str, names: Sequence[str]) -> str:
    """A category of the session's that may be several of a column's."""
    listed = " or ".join(f'"{name}"' for name in names)
    return f'The session\'s "{category}" may be {listed} in the obs column "{column}", which earlier applies renamed. {_APPLY_ELSEWHERE}'


def categories_together_note(column: str, names: Sequence[str]) -> str:
    """Categories an earlier apply made one, which the session calls apart."""
    listed = " and ".join(f'"{name}"' for name in names)
    return (
        f'An earlier apply made {listed} one category of the obs column "{column}", '
        "and nothing here says which cell was of which. Apply the session to the dataset as it was before."
    )


def unheld_key_note(name: str, key: str, uns: Collection[str]) -> str | None:
    """Of a category given a name no file holds as a key, ``key`` the one it
    takes there: what scanpy's records under the ``uns`` keys call it;
    None where none names a group by a key."""
    called = [
        *([f'doublet scores by this column name it "{key}"'] if "scrublet" in uns else []),
        *(["a Marker genes record of its groups with the shares of cells (pts) keeps the names it had"]
          if any(held.startswith("rank_genes_groups") for held in uns) else []),
    ]
    return f'No file holds "{name}" as a key beside this column\'s other categories: {", and ".join(called)}.' if called else None


def taken_category_note(column: str, category: str, name: str) -> str:
    """A new name another category of the column has."""
    return f'The obs column "{column}" has another category "{name}", which the session does not make one with "{category}".'


def unapplied_column_note(column: str) -> str:
    """What the session says of a computed column of its own the apply does not write."""
    return f"The session's obs['{column}'] is not applied, so neither is what it calls it."


@dataclass(frozen=True)
class SessionNames:
    """How a step's names read in the object an apply meets.

    ``present``: the object's ``obs`` columns, the computed ones the apply
    writes among them; ``columns``: those, by the history's names;
    ``line(apply)``: whether an earlier apply's step (its index) and this
    one are on one line of the history; ``on_line(apply, column)``: that, of a
    history which knows the column;
    ``relabeled``: the columns an apply on that line renamed categories of;
    ``unapplied``: the session's computed columns the apply does not write
    and the object does not hold: a name of one is of no column of the
    object; ``held``: a computed column's name in the object, of the one the
    session gives it by its modality, any other as it is
    (:meth:`._feature_tables.HeldNames.of`); ``shown``: as :func:`read_names`'."""

    present: list[str]
    columns: NamesRead
    line: Callable[[int], bool]
    on_line: Callable[[int, str], bool]
    relabeled: frozenset[str]
    unapplied: frozenset[str]
    applied: Sequence[Mapping[str, Any]]
    history: str
    held: Callable[[str], str]
    shown: bool = False

    def categories(self, column: str, categories: Sequence[str], names: Sequence[str]) -> NamesRead:
        """How the names of the categories of ``column`` (as the object calls it) read, ``names`` those the step uses."""
        applied = [] if column in self.columns.brought else self.applied
        return read_names(categories, applied, history=self.history, names=names, column=column, shown=self.shown)

    def place_of(self, key: str) -> Place:
        """Where the column the session calls ``key`` is; nowhere for a computed one that is not applied."""
        key = self.held(key)
        if key in self.unapplied:
            return Place(None)
        at = self.columns.at(key)
        return at if at.place is not None or at.among else self.columns.ever(key)

    def column_of(self, key: str) -> str | None:
        """The column the object holds before the apply that the session calls ``key``; None when none is, or two may be."""
        place = self.place_of(key).place
        return None if place is None else self.present[place]

    def unread_note(self, key: str) -> str | None:
        """Why ``key`` reads as no column of the object, where its earlier names say it."""
        if self.held(key) in self.unapplied:
            return unapplied_column_note(key)
        among = self.place_of(key).among
        return several_columns_note(key, [self.present[place] for place in among]) if among else None


def session_names(
    overlays: Mapping[str, Any], used: Sequence[str], *, chosen: tuple[Any, str, str], decided: Sequence[DecidedResult],
    columns: Sequence[str], adata: Any, applied: Sequence[Mapping[str, Any]], held: Callable[[str], str],
) -> SessionNames:
    """How a step's names read in the object an apply meets.

    ``overlays``: the step's ``field-overlays`` value; ``used``: the ``obs``
    columns its state uses, by the history's names; ``chosen``: the history,
    the branch's id and the step's; ``decided``: its computed results
    (none before they are decided: what the step asks of the object itself
    is read then); ``columns``: the object's ``obs`` columns, the computed
    ones the apply writes among them; ``held``: :attr:`SessionNames.held`."""
    history, branch, step = chosen
    own = [
        entry for each in decided if each.result is not None for entry in each.entries
        if entry.element["slot"] == "obs"
    ]

    def shown(entry: _Decided) -> str:
        """The name the viewer shows a computed column by."""
        return shown_name(entry.held_key or entry.element["key"], entry.element.get("modality"))

    brought = frozenset(shown(entry) for entry in own if entry.status in ("write", "replace"))
    names = dict.fromkeys(used)
    for member, name in (("renamedFields", "key"), ("renamedCategories", "field")):
        entries = overlays.get(member)
        names |= dict.fromkeys(
            entry[name] for entry in (entries if isinstance(entries, list) else [])
            if isinstance(entry, Mapping) and entry.get("source") == "obs" and isinstance(entry.get(name), str)
        )
    present = list(columns)
    read = read_names(present, applied, history=history.id, names=list(dict.fromkeys(map(held, names))), brought=brought)
    # A computed column of the object the step does not mount is none the step says anything of.
    mounted = {shown(entry) for entry in own if entry.status == "unchanged"}
    steps = {item.id for item in history.step_records}
    to_step = {item.id for item in history.path_to(step)}

    def same_line(apply: int) -> bool:
        record = applied[apply]
        if record["history"] != history.id:
            return False
        if record["step"] not in steps:
            # A step the history no longer has: by its branch.
            return bool(record["branch"] == branch)
        return record["step"] in to_step or step in {item.id for item in history.path_to(record["step"])}

    lines = [same_line(apply) for apply in range(len(applied))]
    unsaid = _computed_columns(adata) - mounted
    return SessionNames(
        present=present, columns=read, line=lines.__getitem__,
        on_line=lambda apply, column: lines[apply] and column not in unsaid,
        relabeled=frozenset(_relabeled_columns(present, read, applied, lines) - brought),
        unapplied=frozenset(shown(entry) for entry in own if entry.status == "not-applied"),
        applied=applied, history=history.id, held=held,
    )


def _computed_columns(adata: Any) -> set[str]:
    """The ``obs`` columns the object's record of computed results lists, by the names the viewer shows them."""
    listed = [element_of_name(name) for entry in computed_applied(adata) for name in entry["keys"]]
    return {shown_name(key, modality) for slot, key, modality in filter(None, listed) if slot == "obs"}


def _relabeled_columns(present: Sequence[str], read: NamesRead, applied: Sequence[Mapping[str, Any]], lines: Sequence[bool]) -> set[str]:
    """The columns, as the object calls them, an apply of ``lines`` renamed categories of."""
    return {
        present[place]
        for apply, record in enumerate(applied) if lines[apply]
        for entry in record["renamed"] if entry["kind"] == "category"
        if (place := read.times[len(applied) - 1 - apply].get(entry["column"])) is not None
    }


def viewer_names(
    adata: Any, applied: Sequence[Mapping[str, Any]], *, history: str, used: Sequence[str], columns: Sequence[str], take_back: bool,
) -> SessionNames:
    """How the names a viewer gives (``used``: the ``obs`` columns it names,
    by its dataset's names) read in the object it shows, for a pull.
    ``history``: the one the viewer shows. ``columns``: the object's ``obs``
    columns. A pull leaves the object called what the viewer calls it: a name
    any record of that history gave, and the viewer no longer says, is taken
    back (``take_back``), whatever branch gave it; a computed column of the
    object's is none a pull says anything of."""
    present = list(columns)
    read = read_names(present, applied, history=history, names=used, shown=True)
    lines = [take_back and record["history"] == history for record in applied]
    computed = _computed_columns(adata)
    return SessionNames(
        # A viewer names the dataset's own columns, each as the object does.
        present=present, columns=read, line=lines.__getitem__, held=str,
        on_line=lambda apply, column: lines[apply] and column not in computed,
        relabeled=frozenset(_relabeled_columns(present, read, applied, lines)),
        unapplied=frozenset(), applied=applied, history=history, shown=True,
    )


def session_column_of(names: SessionNames, rename: Mapping[str, str]) -> Callable[[str], str | None]:
    """The column the object holds before the apply that the session calls by
    a key, read as its renames are, else the one this apply renames to it
    (``rename``); None when none is, or two may be. A rename takes what was
    computed by the column along with it."""
    before = {new: old for old, new in rename.items()}

    def column_of(key: str) -> str | None:
        key = names.held(key)
        at = names.columns.at(key)
        if at.place is not None:
            return names.present[at.place]
        if at.among:
            return None
        if key in before:
            return before[key]
        ever = names.columns.ever(key).place
        return None if ever is None else names.present[ever]

    return column_of


def record_column_of(columns: Sequence[str], applied: list[dict[str, Any]]) -> Callable[[str], str | None]:
    """The column the object holds before the apply that a record of it calls
    by a key: the one it holds under it, else the one an earlier apply
    renamed from it; None when it holds none."""
    held = set(columns)
    held_as = column_names_after(list(columns), {}, applied)
    return lambda key: key if key in held else held_as.get(key)

