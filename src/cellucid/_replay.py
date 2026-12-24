"""
A saved history applied again on a file, without a window: ``cellucid replay``
and :func:`replay`.

The page does the work, as the State panel's *Replay a session file here*
does; it is shown in an unseen browser (:mod:`cellucid._hidden_page`). What the
replay made is then written into the folder given, each file as ``save_to``
places the file of any action (:mod:`cellucid._saved_file`): the new history as
a session, its methods text, every analysis's table and plot and the figure of
the view, with a table of what became of every step.
"""

from __future__ import annotations

import contextlib
import tempfile
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ._addresses import CELLUCID_WEB_URL
from ._agent_files import RESULTS_NAME, AgentFiles, AgentFilesError
from ._agent_viewer import answer_of
from ._datasets_beside import viewer_beside
from ._hidden_page import HiddenPage
from ._plural import plural
from ._whole_file import write_refusals

if TYPE_CHECKING:
    import anndata
    import pandas as pd

    from .session import CellucidSession

#: Of a dataset a step names by its path, such as a reference, that is in none of the folders read.
NOT_IN_FOLDERS = "There is no {path} in the folders this replay reads ({folders}). Name the folder that holds it (--folder, or folders= in Python)."

#: The table of what became of every step.
REPORT_NAME = "replay report.csv"

#: Its columns, and those of :attr:`Replay.steps`.
STEP_COLUMNS = ("label", "outcome", "reason", "missing_kind", "missing_name", "missing_field", "note")


@dataclass(frozen=True)
class Replay:
    """What :func:`replay` made: ``print()`` it for a summary."""

    folder: Path
    """The results folder."""
    session: Path
    """The new history, as a session file."""
    files: tuple[Path, ...]
    """Every file written, the session first."""
    steps: pd.DataFrame
    """Every step replayed: its ``label``, its ``outcome`` (``applied``,
    ``unchanged``: it changed nothing here, ``unmatched``, ``skipped``: a change
    made outside the recorded steps, ``stopped``), why it did not match
    (``reason``), the name nothing here answers to (``missing_kind``,
    ``missing_name``, ``missing_field``) and what to check of one that was
    applied (``note``), such as a name given to a cluster by its number, which
    is another group of cells here."""
    not_written: tuple[str, ...]
    """What could not be written, each with why."""

    @property
    def matched(self) -> bool:
        """Whether every step found what it names."""
        return not self.steps["outcome"].isin(["unmatched", "stopped"]).any()

    def __str__(self) -> str:
        counts = self.steps["outcome"].value_counts()
        said = ", ".join(f"{counts[outcome]} {words}" for outcome, words in _OUTCOME_WORDS.items() if outcome in counts)
        lines = [f"{len(self.steps)} {plural(len(self.steps), 'step')} replayed: {said or 'none in this branch'}."]
        lines += [f"  {step.label}: {step.reason}" for step in self.steps.itertuples() if step.outcome == "unmatched"]
        noted = self.steps[self.steps["note"].notna() & (self.steps["outcome"] == "applied")]
        if len(noted):
            lines.append(f"{len(noted)} to check ({REPORT_NAME} has all), the first: {noted['label'].iloc[0]}. {noted['note'].iloc[0]}")
        lines += [f"Written to {self.folder}:", *(f"  {file.name}" for file in self.files), *self.not_written]
        return "\n".join(lines)


#: How much of the view the cells fill before the figure is framed on them:
#: framed to fill more, a view may leave its outermost cells out.
_LOOSE_SHOT = 0.5

#: Of an analysis whose result has no plot here; the page's own sentence names a tool of agents.
_NOTHING_DRAWN = "its result holds nothing to draw; its table is there."

_OUTCOME_WORDS = {
    "applied": "applied", "unchanged": "changed nothing here", "unmatched": "did not match", "skipped": "skipped", "stopped": "not reached",
}


class _FilesRead(AgentFiles):
    """The files a replayed step may name beside the dataset: those of the
    dataset's own folder and of the folders the call names, never more because
    a history names a path."""

    def existing(self, path: str) -> Path:
        try:
            return super().existing(path)
        except AgentFilesError as error:
            raise AgentFilesError(error.code, self._none(path)) from None

    def not_allowed(self, paths: Sequence[Path]) -> str:
        return self._none(", ".join(map(str, paths)))

    def _none(self, path: str) -> str:
        return NOT_IN_FOLDERS.format(path=path, folders=", ".join(map(str, self.allowed)) or "none")


def replay(
    session: str | Path | CellucidSession,
    data: str | Path | anndata.AnnData,
    out: str | Path = RESULTS_NAME,
    *,
    history: str | None = None,
    branch: str | None = None,
    mapping: dict[str, Any] | None = None,
    folders: Sequence[str | Path] = (),
    on_step: Callable[[int, int], Any] | None = None,
    web_source_url: str = CELLUCID_WEB_URL,
    web_cache_dir: str | Path | None = None,
) -> Replay:
    """
    Apply the steps of a saved history again on another dataset, without a
    window, and write the results into a folder.

    Every step is applied by name, in the web app itself, held in an unseen
    Chrome, Edge or Chromium of this computer (no screen or GPU needed). A step
    whose field, category or gene the dataset does not have is reported and
    the next one is tried.

    The folder then holds the new history as a session file, its methods text,
    the table and the plot of each analysis that has a result, the figure of
    the view, and ``replay report.csv``, what became of every step. A name
    already there is numbered, never written over.

    Parameters
    ----------
    session : str, Path or CellucidSession
        The ``.cellucid-session`` file whose steps are applied.
    data : str, Path or AnnData
        The dataset to apply them on: any file or folder ``cellucid serve``
        reads, or an AnnData in memory.
    out : str or Path
        The results folder, made when it is not there.
    history, branch : str, optional
        Which history of the file and which of its branches, by name or id
        (the history it shows and its main branch when left out).
    mapping : dict, optional
        Names to use in place of recorded ones:
        ``{"fields": [{"from": "cell_type", "to": "celltype"}]}``, and
        ``"genes"`` and ``"categories"`` (each with its ``"field"``).
    folders : sequence of str or Path
        Where to look, after the dataset's own folder, for a file a step names
        by its path: a reference that cells were mapped onto. No other file is
        read; a step whose file is in none of them does not match.
    on_step : callable, optional
        Called with the number of steps recorded so far and of steps to
        replay, whenever one is recorded.
    web_source_url, web_cache_dir : optional
        Where the web app is loaded from and kept, as for
        :class:`~cellucid.AnnDataViewer`.

    Returns
    -------
    Replay
        The files written and what became of every step.

    Examples
    --------
    >>> made = cellucid.replay("pbmc.cellucid-session", "new_donor.h5ad", "results")
    >>> made.matched
    True
    >>> made.steps[["label", "outcome"]]
    """
    from .session import CellucidSession, read_session

    source = session if isinstance(session, CellucidSession) else read_session(session)
    recorded = source.history(history)
    line = recorded.branch(recorded.main_branch if branch is None else branch)
    folder = Path(out).expanduser().resolve()
    files = AgentFiles([folder])
    files.choose_results(folder)

    beside = [Path(data).expanduser().resolve().parent] if isinstance(data, (str, Path)) else []
    page = HiddenPage()
    viewer = None
    try:
        viewer = viewer_beside(_FilesRead([*beside, *folders]), "cellucid-replay")(
            data if not isinstance(data, (str, Path)) else str(Path(data).expanduser()),
            # Nobody opens its address, so it leaves the usual port to a viewer someone does.
            port=0, auto_open=False, web_source_url=web_source_url, web_cache_dir=web_cache_dir,
        )
        page.show(viewer.viewer_url)
        with _steps_told(viewer, len(line.path) - 1, on_step):
            answer_of(viewer, viewer.replay_session(source, history=recorded.id, branch=line.id, mapping=mapping))
        writing = _Writing(viewer, files)
        stem = Path(data).name.split(".")[0] if isinstance(data, (str, Path)) else source.path.stem
        kept = writing.write("history.share", file=f"{stem}.cellucid-session")
        writing.write("history.report", **{"as": "methods"})
        for analysis in answer_of(viewer, viewer.act("analysis.list"))["analyses"]:
            if analysis["has_result"]:
                for what, form in (("table", "csv"), ("plot", "png")):
                    writing.write_or_say(f"The {what} of {analysis['title']}", "analysis.export", **{"analysis": analysis["analysis"], "in": analysis["in"], "format": form})
        if not any("camera" in step.touches for step in line.path):
            _take_cells_in(viewer)
        writing.write_or_say("The figure", "figure.export")
    finally:
        if viewer is not None:
            viewer.stop()
        page.close()
    steps = _steps_of(kept)
    _write_report(steps, folder, files)
    return Replay(folder=folder, session=kept, files=tuple(files.written), steps=steps, not_written=tuple(writing.said))


@contextlib.contextmanager
def _steps_told(viewer: Any, total: int, on_step: Callable[[int, int], Any] | None) -> Iterator[None]:
    """``on_step`` is told every step recorded meanwhile."""
    done = 0

    def recorded(change: dict[str, Any]) -> None:
        nonlocal done
        if on_step is not None and change["kind"] == "step":
            done += 1
            on_step(done, total)

    viewer.register_hook("history_changed", recorded)
    try:
        yield
    finally:
        viewer.unregister_hook("history_changed", recorded)


def _take_cells_in(viewer: Any) -> None:
    """Show every cell of each view in the figure, which nobody turned the view
    or framed the figure for: the dataset's own camera may leave some outside."""
    from .jupyter import ActionError

    if answer_of(viewer, viewer.act("figure-export.get"))["frame"] is not None:
        return
    try:
        for view in answer_of(viewer, viewer.act("views.state"))["views"]:
            whole = answer_of(viewer, viewer.act("camera.framing", view=view["name"], fill=_LOOSE_SHOT))["whole"]
            answer_of(viewer, viewer.act("camera.set", view=view["name"], camera=whole["camera"]))
        answer_of(viewer, viewer.act("figure-export.set", frame="cells"))
    except ActionError:
        return  # A view that shows no cell: the figure is of the view as it is.


class _Writing:
    """The page's exports, each file put under its own name in the results folder."""

    def __init__(self, viewer: Any, files: AgentFiles) -> None:
        self._viewer = viewer
        self._files = files
        #: What could not be written, with why.
        self.said: list[str] = []

    def write(self, action: str, **params: Any) -> Path:
        """Carry out ``action``, which writes a file; returns where it is."""
        file = Path(answer_of(self._viewer, self._viewer.act(action, save_to=self._files.results, **params))["saved"])
        self._files.written.append(file)
        return file

    def write_or_say(self, what: str, action: str, **params: Any) -> None:
        """:meth:`write`, where the page may have nothing to write: its reason is kept."""
        from .jupyter import ActionError

        try:
            self.write(action, **params)
        except ActionError as error:
            if error.code != "analysis-draws-no-plot":
                self.said.append(f"{what} was not written: {_NOTHING_DRAWN if error.code == 'analysis-plot-not-drawn' else error.reason}")


def _steps_of(session: Path) -> pd.DataFrame:
    """What became of every step, as the new history keeps it."""
    import pandas as pd

    from .session import read_session

    rows = []
    for entry in read_session(session).history().start.report or ():
        kind, name, field = (None, None, None) if entry.missing is None else (entry.missing.kind, entry.missing.name, entry.missing.field)
        rows.append((entry.label, entry.outcome, entry.reason, kind, name, field, entry.note))
    return pd.DataFrame(rows, columns=list(STEP_COLUMNS))


def _write_report(steps: pd.DataFrame, folder: Path, files: AgentFiles) -> None:
    """The table of the steps in the results folder."""
    with write_refusals(folder / REPORT_NAME, folder):
        handle, name = tempfile.mkstemp(prefix=".cellucid-", suffix=".csv", dir=folder)
        with open(handle, "w", encoding="utf-8", newline="") as stream:
            steps.to_csv(stream, index=False)
    files.place(Path(name), REPORT_NAME)
