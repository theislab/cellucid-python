"""The notes ``prepare()`` says, read as a script reads them: the records of
its logger (``prepare_data._data.NOTES_LOGGER``), each one's fields those of
a note. cellucid-r's tests read the same fields from its ``cellucid_note``
conditions (``tests/testthat/helper-notes.R``).
"""

from __future__ import annotations

import pytest

from cellucid.prepare_data._data import NOTES_LOGGER, Note


def notes_logged(caplog: pytest.LogCaptureFixture) -> list[Note]:
    """Each note ``prepare()`` logged since ``caplog`` was last cleared, in
    order, as the record it is; each record's message is its sentence."""
    notes = []
    for record in caplog.records:
        if record.name != NOTES_LOGGER:
            continue
        assert record.getMessage() == record.text
        notes.append(Note(record.component, record.reason, tuple(record.elements), record.text))
    return notes


def noted(caplog: pytest.LogCaptureFixture) -> set[tuple[str, tuple[str, ...]]]:
    """What the notes logged say, as data: each one's reason and the parts of ``data`` it names."""
    return {(note.reason, note.elements) for note in notes_logged(caplog)}
