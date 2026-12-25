"""
The files of a local agent connection (``cellucid mcp``): which of this
computer's folders the agent may open datasets from and write into, and the
folder the viewer's files go to.

**The person says which.** A connection starts with the folders of
``--folder``, or without any with the one the agent app works in
(:func:`folder_worked_in`). A path elsewhere is asked of the person, and what
they allow is that one file or folder, until the server ends. Nothing an agent
says allows anything. The rule is one for a dataset that is opened and for one
read beside it (:mod:`cellucid._datasets_beside`). A path is held to the folders after every link in it is
followed, so a link inside one of them to a place outside is outside, and so
is one inside a dataset's own folder (a chunk of a Zarr store that is a link:
:meth:`AgentFiles.outside`). An HDF5 file that names other files as the place
of its data is refused by its reader (:func:`cellucid._anndata_files.open_hdf5`).

**A path is looked for in each of them**, and the page is told a file by its
place in the folder that holds it (:meth:`AgentFiles.name_of`): the steps and
sessions the page keeps never say where on the disk the person's folders are.

**A person names a file, not its place** (:meth:`AgentFiles.meant`): what lies
in none of the folders themselves is looked for deeper in them
(:mod:`cellucid._agent_search`). One found is the one; of several the person is
asked, and an agent reads those alone, never what else is there. Where the
person named no folders themselves, it is then looked for where people keep
their files (:func:`usual_folders`): that allows nothing, so what is found
there is asked of the person as any other path is.

**The first dataset allowed brings a place for its results** where there is
none (:meth:`AgentFiles.results_beside`): a folder beside it, named in the
same question, so the person is asked once.

**A file never takes another's place,** and only whole ones are in the results
folder: the page's files arrive in the browser's own folder, under names of its
own, and are written here under theirs, with a number where one is taken
(:meth:`AgentFiles.place`). Neither the dataset's file nor an earlier result can
be written over.
"""

from __future__ import annotations

import contextlib
import os
import re
import stat
import sys
import time
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from pathlib import Path

from ._refusal import CodedError
from ._whole_file import make_folder

__all__ = ["AgentFiles", "AgentFilesError", "folder_worked_in", "usual_folders"]

#: The folder results go to, in the first allowed one, until another is chosen.
RESULTS_NAME = "cellucid-results"

#: How the person lets Cellucid use another folder, where nobody knows the app: ``{agent}`` is its name.
ADD_A_FOLDER = "open {agent} in the folder that holds it, or add that folder where {agent} keeps its MCP servers (\"cellucid mcp --folder PATH\")"

#: The same in an app whose own settings hold the folders.
ADD_A_FOLDER_IN = {
    "Claude Desktop": 'in Claude under Settings > Extensions > Cellucid, add the folder that holds it to "Folders with your data", then quit Claude and open it again',
}

#: What an agent reads of a path the person does not allow, or cannot be asked about.
NOT_ALLOWED = (
    "{paths} is outside the folders the person lets Cellucid use ({folders}), and they did not allow it here. Nothing was done. "
    "Tell them how to allow it: {how}. Do not copy or link the file to get around it."
)

#: What an agent reads of a name nothing in the folders has.
NOT_FOUND = "Nothing called {name} is in {where}.{looked} Ask the person which folder it is in, then name it by its whole path. Where that is refused: {how}."
NOT_LOOKED_THROUGH = " {looked:,} folders were looked through in {seconds:.0f} seconds, the nearest first, and more are left."

#: What an agent reads of a name several have, the nearest first.
SEVERAL = "{count} files or folders are called {name}: {places}. Ask the person which one they mean, then name it by its whole path."

#: How many of them the sentence holds; the person knows the file by its folder.
_NAMED = 10


class AgentFilesError(CodedError, RuntimeError):
    """A file or folder an agent named cannot be used: one sentence the agent
    reads, and ``code`` (``"agent-path-missing"``, ``"agent-path-several"``,
    ``"agent-path-folder"``, ``"agent-results-none"``)."""


#: How much of a file is held at once as it is written anew.
_PART_BYTES = 2**20

#: How a DOI begins, which has a slash and is no path.
_DOI = re.compile(r"(doi:\s*)?10\.\d{4,}/", re.IGNORECASE)


def _real(path: str | Path) -> Path:
    return Path(os.path.realpath(path))


def _inside(path: Path, folder: Path) -> bool:
    """Whether ``path`` is ``folder`` or in it, as this file system tells names apart."""
    parts, start = (Path(os.path.normcase(each)).parts for each in (path, folder))
    return parts[: len(start)] == start


def is_link(entry: os.DirEntry[str]) -> bool:
    """Whether what a folder lists may lie elsewhere: a symbolic link, or a
    folder of Windows that stands for another (a junction, which anyone may
    make and ``is_symlink`` does not name)."""
    if entry.is_symlink():
        return True
    # Of the listing itself on Windows; elsewhere it would be a question to the disk for every chunk of a store.
    return sys.platform == "win32" and entry.stat(follow_symlinks=False).st_reparse_tag == stat.IO_REPARSE_TAG_MOUNT_POINT


def folder_worked_in(environment: Mapping[str, str] | None = None, *, here: Path | None = None, home: Path | None = None) -> Path | None:
    """The folder the agent app works in: the project Claude Code names
    (``CLAUDE_PROJECT_DIR``), else the folder it started the server in. None
    where that says nothing about the person's work: their home folder or one
    above it, or a folder of the system's or of an app's own."""
    environment = os.environ if environment is None else environment
    home = _real(Path.home() if home is None else home)
    folder = _real(environment.get("CLAUDE_PROJECT_DIR") or (Path.cwd() if here is None else here))
    if _inside(home, folder):
        return None
    if sys.platform == "win32":
        theirs = [environment[name] for name in ("SystemRoot", "ProgramFiles", "ProgramFiles(x86)", "ProgramData", "APPDATA", "LOCALAPPDATA") if environment.get(name)]
    else:
        theirs = ["/Applications", "/Library", "/System", "/bin", "/etc", "/opt", "/sbin", "/usr", str(home / "Library")]
    return None if any(_inside(folder, _real(each)) for each in theirs) else folder


#: The names of the folders people keep their files in, as macOS and Windows have them on the disk in every language.
_USUAL = ("Downloads", "Documents", "Desktop")

#: How a Linux desktop writes down where they are, by their own names: ``XDG_DOWNLOAD_DIR="$HOME/T\u00e9l\u00e9chargements"``.
_XDG_FOLDER = re.compile(r'^\s*XDG_(?:DOWNLOAD|DOCUMENTS|DESKTOP)_DIR="(\$HOME/)?([^"]+)"', re.MULTILINE)


def usual_folders(environment: Mapping[str, str] | None = None, *, home: Path | None = None) -> list[Path]:
    """Where people keep the files they name: their downloads, documents and
    desktop, those that are there, wherever this system has them (a Linux
    desktop names them in the person's language; Windows may keep two of them
    in OneDrive)."""
    environment = os.environ if environment is None else environment
    home = Path.home() if home is None else home
    places = [home / name for name in _USUAL]
    if sys.platform == "win32" and environment.get("OneDrive"):
        places += [Path(environment["OneDrive"]) / name for name in _USUAL]
    elif sys.platform.startswith("linux"):
        config = Path(environment.get("XDG_CONFIG_HOME") or home / ".config") / "user-dirs.dirs"
        with contextlib.suppress(OSError, UnicodeDecodeError):
            places += [(home if inside else Path("/")) / folder for inside, folder in _XDG_FOLDER.findall(config.read_text(encoding="utf-8"))]
    # A desktop without one of them names the home folder itself for it.
    return [folder for folder in dict.fromkeys(map(_real, places)) if folder.is_dir() and not _inside(_real(home), folder)]


class AgentFiles:
    """What one connection may read and write, and where its results go.
    ``usual`` says, when a name is looked for, the folders to look in after
    those allowed (:func:`usual_folders`)."""

    def __init__(self, folders: Sequence[str | Path], *, usual: Callable[[], Sequence[Path]] = tuple) -> None:
        #: The folders and files the person allowed, links followed.
        self.allowed = [_real(Path(folder).expanduser()) for folder in folders]
        #: The folders of them the connection started with: the first takes the results.
        self._given = list(self.allowed)
        self._usual = usual
        self._base = self.allowed[0] if self.allowed else Path.cwd()
        #: The app the person would allow another folder in, as the sentences name it.
        self.agent = "the app"
        self._results: Path | None = None
        #: Every file written so far, where it is.
        self.written: list[Path] = []

    def named(self, path: str) -> Path:
        """The file or folder an agent names, links followed: ``~`` is the home
        folder; a relative path is the one that is there, looked for in each
        folder allowed, else the folder worked in's."""
        written = Path(path).expanduser()
        there = next((place for place in self._places(written) if place.exists()), self._base / written)
        return _real(there)

    def meant(self, name: str, *, session: bool = False) -> Path:
        """The dataset (or saved ``session``) a person names, by its path or by
        its name alone, allowed or not. A whole path and one that leads out of
        its folder are :meth:`named`'s, there or not; but one that is not there,
        in a folder that is looked through by name anyway, was made of a name."""
        return self._meant(name, session=session, usual=self._usual())

    def _meant(self, name: str, *, session: bool, usual: Sequence[Path]) -> Path:
        written = Path(name).expanduser()
        if written.is_absolute() or ".." in written.parts:
            path = self.named(name)
            if path.exists() or not (usual and (path.parent == _real(Path.home()) or any(_inside(path, folder) for folder in usual))):
                return path
            return self._looked_for(path.name, session=session, usual=usual)
        return self._one([place for place in self._places(written) if place.exists()], name) or self._looked_for(name, session=session, usual=usual)

    def kept(self, name: str) -> Path:
        """What a name the page holds means: :meth:`named`'s, which gave it
        (:meth:`name_of`); where nothing is there, and the name is a dataset
        file's, the one of that name in the folders allowed."""
        # The formats are read with the first name that needs them: a server starts without.
        from ._anndata_files import ends_as_a_dataset

        path = self.named(name)
        return path if path.exists() or not ends_as_a_dataset(name) else self._meant(name, session=False, usual=())

    def _one(self, places: Sequence[Path], name: str) -> Path | None:
        """The one of ``places``, None of none; several are refused."""
        each = list(dict.fromkeys(map(_real, places)))
        if len(each) > 1:
            raise AgentFilesError("agent-path-several", SEVERAL.format(count=f"{len(each):,}", name=name, places=self._shown(each)))
        return each[0] if each else None

    @staticmethod
    def _shown(places: Sequence[Path]) -> str:
        return "; ".join([*map(str, places[:_NAMED]), *([f"and {len(places) - _NAMED:,} more"] if len(places) > _NAMED else [])])

    def _looked_for(self, name: str, *, session: bool, usual: Sequence[Path]) -> Path:
        from ._agent_search import SEARCH_SECONDS, look_for

        started = time.monotonic()
        found = [look_for(name, self.allowed, session=session)]
        one = self._one(found[0].places, name)
        if one is None and usual:
            left = max(0.0, SEARCH_SECONDS - (time.monotonic() - started))
            # The home folder holds everything a person has: only what lies in it is looked at.
            found.append(look_for(name, usual, flat=[_real(Path.home())], session=session, seconds=left))
            one = self._one(found[1].places, name)
        if one is None:
            where = [f"the folders the person lets Cellucid use ({self._folders()})"] if self.allowed or not usual else []
            where += [f"the folders people keep their files in ({', '.join(map(str, usual))})"] if usual else []
            all_seen = all(each.everywhere for each in found)
            looked = "" if all_seen else NOT_LOOKED_THROUGH.format(looked=sum(each.looked for each in found), seconds=SEARCH_SECONDS)
            raise AgentFilesError("agent-path-missing", NOT_FOUND.format(name=name, where=" or ".join(where), looked=looked, how=self._how()))
        return one

    def _folders(self) -> str:
        return ", ".join(map(str, self.allowed)) or "none yet"

    def _how(self) -> str:
        return ADD_A_FOLDER_IN.get(self.agent, ADD_A_FOLDER).format(agent=self.agent)

    def _places(self, written: Path) -> Iterator[Path]:
        """Where a relative path may be, in the order it is looked for: in each
        folder allowed, then beside what is allowed, by its own name."""
        if written.is_absolute():
            return
        yield from (folder / written for folder in self.allowed)
        yield from (each.parent / written for each in self.allowed if written.parts[:1] == (each.name,))

    def name_of(self, path: Path) -> str:
        """What the page is told a file by: its place in the folder that holds
        it, which :meth:`named` finds again; the whole path where none does."""
        for folder in self.allowed:
            if _inside(path, folder):
                inner = Path(*path.parts[len(folder.parts) :])
                for name in (inner, folder.name / inner):
                    if name.parts and self.named(str(name)) == path:
                        return name.as_posix()
        return str(path)

    def written_as_path(self, text: str) -> Path | None:
        """The file or folder ``text`` names where it is written as a path:
        a whole one or one from a dot whether or not it is there, any other
        only where it is. None for a web address, an accession, or the bare
        name of a sample, though a folder is called the same."""
        text = text.strip()
        if not text or "://" in text:
            return None
        if text[0] in "~." or Path(text).is_absolute():
            return self.named(text)
        path = self.named(text) if {"/", os.sep} & {*text} or Path(text).suffix else None
        return path if path is not None and path.exists() else None

    def file_or_name(self, text: str) -> tuple[Path | None, str | None]:
        """What ``cellucid_open`` opens by ``text``: the file or folder
        :meth:`meant`, before anything the page calls the same. None where it
        is for the page to open by its name: a web address, a DOI, or a single
        word nothing here is called, which may be a sample's name or an
        accession; beside such a word then where it was looked for, which the
        agent reads too where the page knows none such either."""
        text = text.strip()
        if "://" in text or (_DOI.match(text) is not None and not self.named(text).exists()):
            return None, None
        try:
            return self.meant(text), None
        except AgentFilesError as error:
            if error.code != "agent-path-missing" or text.startswith((".", "~")) or {"/", os.sep} & {*text} or Path(text).suffix:
                raise
            return None, str(error)

    def existing(self, path: str) -> Path:
        """:meth:`named`, refused when nothing is there."""
        found = self.named(path)
        if not found.exists():
            from ._agent_search import look_for

            elsewhere = look_for(found.name, self.allowed).places
            then = f"Called so in the folders you may use: {self._shown(elsewhere)}. Ask the person whether they mean that." if elsewhere else "Ask the person where it is."
            raise AgentFilesError("agent-path-missing", f"There is no file or folder {found}. {then}")
        return found

    def allows(self, path: Path) -> bool:
        return any(_inside(path, folder) for folder in self.allowed)

    def outside(self, path: Path) -> list[Path]:
        """What opening ``path`` would read that is not allowed: itself, or,
        of a folder that is, what the links in it lead to, each once."""
        if not self.allows(path):
            return [path]
        found: dict[Path, None] = {}
        folders, seen = [path] if path.is_dir() else [], set()
        while folders:
            folder = folders.pop()
            if folder in seen:
                continue
            seen.add(folder)
            with os.scandir(folder) as entries:
                for entry in entries:
                    if is_link(entry):
                        target = _real(entry.path)
                        if not self.allows(target):
                            found[target] = None
                        elif target.is_dir():
                            folders.append(target)
                    elif entry.is_dir():
                        folders.append(Path(entry.path))
        return sorted(found)

    def allow(self, path: Path) -> None:
        """The person allowed ``path``."""
        self.allowed.append(path)

    @staticmethod
    def listed(paths: Sequence[Path]) -> str:
        """The paths of a sentence: each, or of many the first two and how many more."""
        shown = [str(path) for path in (paths if len(paths) <= 3 else paths[:2])]
        return " and ".join([*shown, *([] if len(paths) <= 3 else [f"{len(paths) - 2:,} more files that links in it lead to"])])

    def not_allowed(self, paths: Sequence[Path]) -> str:
        """The sentence an agent reads of paths the person does not allow."""
        return NOT_ALLOWED.format(paths=self.listed(paths), folders=self._folders(), how=self._how())

    # -- results ---------------------------------------------------------------

    @property
    def results(self) -> Path | None:
        """Where results go: the folder chosen, else one in the first folder
        the connection started with; None where there is no folder to put them in."""
        if self._results is not None:
            return self._results
        folders = [folder for folder in self._given if folder.is_dir()]
        return folders[0] / RESULTS_NAME if folders else None

    def results_beside(self, dataset: Path) -> Path | None:
        """The folder for the results of a ``dataset`` the person is asked
        about while there is none for them: beside it. None where there is one."""
        return dataset.parent / RESULTS_NAME if self.results is None else None

    def allow_results(self, folder: Path) -> None:
        """The person allowed the results into ``folder``, which is made with the first of them."""
        self.allow(folder)
        self._results = folder

    def choose_results(self, folder: Path) -> None:
        """Put the results into ``folder`` (allowed already) from now on; it is made when it is not there."""
        if folder.exists() and not folder.is_dir():
            raise AgentFilesError("agent-path-folder", f"{folder} is a file. Name a folder for the results.")
        self._results = folder
        self.make_results()

    def make_results(self) -> Path:
        """The results folder, made when it is not there."""
        folder = self.results
        if folder is None:
            raise AgentFilesError(
                "agent-results-none",
                "No folder for the results is chosen yet. Ask the person where to put them, then name it with cellucid_results.",
            )
        make_folder(folder)
        return folder

    def write(self, name: str, parts: Iterable[bytes]) -> Path:
        """Write a file into the results folder under its ``name``, or the name
        with the first number that is free: ``x (2).csv``."""
        # Read with the first file written: a server starts without.
        from ._saved_file import SavedFile

        file = SavedFile(self.make_results())
        file.write(name, parts)
        assert file.saved is not None
        self.written.append(file.saved)
        return file.saved

    def place(self, arrived: Path, name: str) -> Path:
        """:meth:`write` what the file ``arrived`` holds, and let that one go.
        It is written anew, not moved: a file moved from another folder keeps
        that folder's readers, and cannot be moved while another program has
        it open on Windows, where it then goes with its folder."""
        try:
            with arrived.open("rb") as held:
                return self.write(name, iter(lambda: held.read(_PART_BYTES), b""))
        finally:
            with contextlib.suppress(OSError):
                arrived.unlink()
