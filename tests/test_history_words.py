"""A history in words: the methods paragraph and the pseudocode, by the web app's rules.

The golden history (``tests/fixtures/history_golden``) pins the text of three
branches of its annotation history byte for byte (``test_sessions.py``). These
tests cover the wording rules the golden branches do not reach, on the golden
history's own steps (the Scratch branch up to its paused period, s14) changed
with :func:`dataclasses.replace`: a squashed step of each cause (recording
paused, steps merged, the history cleared, a state shared) listed in the
methods and kept as a pseudocode comment, the sentence that says a squashed
step holds only its result, everyone who acted while recording was paused,
and the "Before"/"After" headings around a group. The same strings are
asserted by R's ``test-history-words.R``.
"""

from __future__ import annotations

import dataclasses
import re
from pathlib import Path

import pytest

from cellucid import _history_model as model
from cellucid.history import methods_paragraph, pseudocode_text, squash_phrase
from cellucid.session import read_session

GOLDEN = Path(__file__).parent / "fixtures" / "history_golden" / "history_golden.cellucid-session"
DATASET = {"name": "History golden", "cells": 600, "genes": 4}
OPENING = (
    "Single-cell data were explored interactively in Cellucid. The dataset “History golden” (600 cells and 4 genes) was"
    " opened in full."
)
COMPLETE = "The complete history, with every parameter, can be reopened from the accompanying Cellucid session file."


@pytest.fixture(scope="module")
def history():  # type: ignore[no-untyped-def]
    return read_session(GOLDEN).history("Annotation")


def test_squash_phrases() -> None:
    def phrase(cause: str, count: int | None) -> str:
        return squash_phrase(model.Squash(cause=cause, count=count, by=(), carried=model.Carried(notes=(), bookmarks=())))

    assert phrase("paused", None) == "Changes made with recording paused"
    assert phrase("steps", 3) == "3 steps merged into one"
    assert phrase("clear", 9) == "A fresh start from the state reached before the history was cleared"
    assert phrase("share", None) == "A shared state, received without its history"


def test_a_paused_period_that_changed_the_data_is_listed_and_said_plainly(history) -> None:  # type: ignore[no-untyped-def]
    scratch = list(history.path_to("s14"))
    # Recording was paused while the filters and the colors changed (the person and a notebook acted).
    scratch[-1] = dataclasses.replace(scratch[-1], touches=("filters", "colors"))
    text = methods_paragraph(scratch, dataset=DATASET, version=None, notes=history.notes[:0], groups=history.groups)
    assert text == "\n\n".join([
        f"{OPENING} The 6 steps applied are listed below, in order."
        " For step 6, only the state it reached was kept, not the operations that led to it."
        " 1 further step only changed what is shown (the camera, colors, panels, display settings) and is not listed."
        f" {COMPLETE}",
        "Before QC\nThe following 1 step was applied: (1) renamed NK cell to NK in cell_type.",
        'QC\nThe following 2 steps were applied, in this order: (2) highlighted 40 cells as "Doublets" on page "QC";'
        " (3) added the continuous column score. Steps 2–3 were taken by a Python notebook through the Cellucid viewer API.",
        "After QC\nThe following 3 steps were applied, in this order: (4) ran Marker genes; (5) kept the gene set T cell"
        " markers (2 genes); (6) changes made with recording paused (filters, colors). Steps 4–5 were taken by an AI"
        " assistant (Claude, claude-sonnet-4-6) at the user's request, and step 6 by a Python notebook through the"
        " Cellucid viewer API.",
    ])


def test_each_squash_cause_in_the_methods_and_the_pseudocode(history) -> None:  # type: ignore[no-untyped-def]
    scratch = list(history.path_to("s14"))
    root, paused = scratch[0], scratch[-1]
    person = paused.by
    cases = {
        "steps": (3, "3 steps merged into one"),
        "clear": (5, "a fresh start from the state reached before the history was cleared"),
        "share": (None, "a shared state, received without its history"),
    }
    for cause, (count, said) in cases.items():
        step = dataclasses.replace(
            paused, parent=root.id, group=None, bookmark=None, touches=("field-overlays", "highlights"),
            squashed=model.Squash(
                cause=cause, count=count, by=() if cause == "share" else (person,), carried=model.Carried(notes=(), bookmarks=()),
            ),
        )
        assert methods_paragraph([root, step], dataset=DATASET, version=None) == (
            f"{OPENING} The following 1 step was applied: (1) {said} (fields and labels, highlights)."
            f" For step 1, only the state it reached was kept, not the operations that led to it. {COMPLETE}"
        )
        assert pseudocode_text([root, step], dataset_name=None, version=None, history="T", branch="B") == (
            '# Cellucid\n# History "T", branch "B": 1 step\n'
            f"# {said[0].upper()}{said[1:]}: Fields and labels, Highlights (values only)\n"
        )


def test_the_seeds_of_the_steps_that_drew_are_named_by_seed(history) -> None:  # type: ignore[no-untyped-def]
    path = list(history.path_to("s14"))
    root, step = path[0], next(step for step in path if step.type == "category.rename")
    computed = [
        dataclasses.replace(step, type=f"compute.{name}", params=params, sentence=f"Ran {name}")
        for name, params in [
            ("pca", {"random_state": 0}), ("qc-metrics", {"percent_top": [50]}), ("leiden", {"random_state": 0}),
            ("keep", {"seed": 0}), ("liana", {"seed": 1337}),
        ]
    ]
    text = methods_paragraph([root, *computed], dataset=DATASET, version=None)
    assert f"(5) ran liana. The random draws of steps 1 and 3–4 used the seed 0, those of step 5 the seed 1337. {COMPLETE}" in text
    assert "seed" not in methods_paragraph([root, computed[1]], dataset=DATASET, version=None)


def test_what_only_shows_is_counted_and_what_came_to_nothing_is_left_out(history) -> None:  # type: ignore[no-untyped-def]
    path = list(history.path_to("s14"))
    root, step = path[0], next(step for step in path if step.type == "category.rename")

    def listed(*did: tuple[str, str, str, str, str] | tuple[str, str, str, str, str, dict[str, object]]) -> tuple[list[str], str]:
        """The steps told, and the whole text: each step its action, its sentence, the domain it changed, and its value before and after."""
        steps = []
        for number, (action, sentence, domain, before, after, *more) in enumerate(did):
            changed = {"touches": (domain,), "before": {domain: before}, "after": {domain: after}, **(more[0] if more else {})}
            steps.append(dataclasses.replace(step, id=f"s{number + 1}", type=action, params={}, sentence=sentence, group=None, **changed))
        text = methods_paragraph([root, *steps], dataset=DATASET, version=None)
        return re.findall(r"\(\d+\) [^;.]+", text), text

    def hide(what: str, before: str, after: str) -> tuple[str, str, str, str, str]:
        return "filter.category.visibility", what, "filters", before, after

    def ranged(low: int, before: str, after: str, **more: object):  # type: ignore[no-untyped-def]
        return "filter.continuous.range", f"Showed n_genes from {low} to 9", "filters", before, after, {"coalesce_key": "filter.continuous.range:n_genes", **more}

    colored = ("color.by", "Colored by outlier", "active-field", "a", "b")
    told, text = listed(
        hide("Hid true of outlier", "all", "outlier"), colored, hide("Showed true of outlier", "outlier", "all"),
        ("analysis.open", "Opened Marker genes", "analysis", "x", "y"), hide("Hid true of outlier", "all", "outlier"),
        ("analysis.run", "Ran Marker genes", "analysis", "y", "ran"),
    )
    assert told == ["(1) hid true of outlier", "(2) ran Marker genes"]
    assert (
        " 2 further steps only changed what is shown (the camera, colors, panels, display settings) and are not listed."
        " 2 further steps were undone or set again by a later one and are not listed. "
    ) in text
    # A result computed in between, or a view kept, holds what was hidden then: every step is told.
    assert len(listed(hide("Hid A", "0", "A"), ("compute.pca", "Computed PCA", "computed", "c0", "c1"), hide("Showed A", "A", "0"))[0]) == 3
    assert len(listed(hide("Hid A", "0", "A"), ("view.keep", "Kept the view", "views", "v0", "v1"), hide("Showed A", "A", "0"))[0]) == 2
    assert listed(ranged(1, "0", "1"), colored, ranged(2, "1", "2"))[0] == ["(1) showed n_genes from 2 to 9"]
    assert len(listed(ranged(1, "0", "1", views=("View 1",)), ranged(2, "1", "2", views=("View 2",)))[0]) == 2
    # An action this version does not know is told: nothing says it only shows.
    assert len(listed(("shape.draw", "Drew a shape", "highlights", "0", "1"))[0]) == 1


def test_a_squashed_step_that_only_presented_is_counted(history) -> None:  # type: ignore[no-untyped-def]
    path = list(history.path_to("s14"))
    text = methods_paragraph(path, dataset=DATASET, version=None, groups=history.groups)
    assert "2 further steps only changed what is shown (the camera, colors, panels, display settings) and are not listed." in text
    assert "recording paused" not in text
    assert pseudocode_text(path, dataset_name=None, version=None, history="T", branch="B", groups=history.groups).endswith(
        "# Changes made with recording paused: Colors, Settings (values only)\n"
    )


@pytest.mark.parametrize(
    ("open_cells", "share"),
    [(2_000, "10%"), (1_100, "5.5%"), (19_999, "99%"), (3, "0.015%"), (19_900, "99%")],
)
def test_a_share_of_the_cells_is_written_as_the_web_app_writes_it(history, open_cells: int, share: str) -> None:  # type: ignore[no-untyped-def]
    # formatShare (cellucid/assets/js/utils/format-units.js): whole from 10%, never 100% short of
    # every cell; two significant figures below, so 5.5% reads "5.5%" here as in the web app.
    dataset = {**DATASET, "cells": 20_000, "open_cells": {"open": open_cells, "of": 20_000, "method": "uniform", "seed": 0}}
    text = methods_paragraph(list(history.path_to("s14"))[:1], dataset=dataset, version=None)
    assert f"was opened on {open_cells:,} of its 20,000 cells ({share})" in text
