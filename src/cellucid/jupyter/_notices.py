"""
What a viewer says when no code took it.

A command the viewer refuses is answered after the call that sent it has
returned: ``viewer.color_by(...)`` looks as if it had worked. A refusal is
therefore said exactly once:

- by the call that collects it: ``request.result()`` raises it, and nothing
  else says it;
- else, in IPython (a notebook, a terminal), by the next cell. A refusal held
  when a cell starts is printed as that cell ends, unless the cell collected
  it. The cell in which it arrived never says it: a notebook widget hears its
  viewer between cells, where what is printed belongs to no cell;
- else (a script, a console without cells) at once, unless a call waits for it.

Which refusals a hook took is the viewer's to know
(:meth:`.AnnDataViewer._report_unhandled_command_error`). cellucid-r says its
refusals by the same rule, with the next call that names the viewer in place
of the next cell's end.
"""

from __future__ import annotations

import sys
import threading
from collections.abc import Callable
from typing import Any

from .._console import console_print

#: The ``code`` of the one ``command_error`` whose command was carried out: a
#: fault of the viewer kept its answer from being sent. Every sentence of it
#: says what was done, never that nothing was.
ANSWER_NOT_SENT = "viewer-answer-not-sent"


class Notice:
    """One text to say, unless ``taken()`` says that a call collected what it tells."""

    __slots__ = ("due", "taken", "text")

    def __init__(self, text: str, taken: Callable[[], bool] = lambda: False) -> None:
        self.text = text
        self.taken = taken
        #: Whether a cell has started since the notice was held: the end of that cell says it.
        self.due = False


_held: list[Notice] = []
_lock = threading.Lock()


def _cell_starts(*_info: Any) -> None:
    """IPython's ``pre_run_cell``: what is held now is this cell's to collect, or to say."""
    with _lock:
        for notice in _held:
            notice.due = True


def _cell_ends(*_result: Any) -> None:
    """IPython's ``post_run_cell``: print what this cell was to say and nobody collected."""
    with _lock:
        due = [notice for notice in _held if notice.due]
        _held[:] = [notice for notice in _held if not notice.due]
    for notice in due:
        if not notice.taken():
            console_print(notice.text, file=sys.stderr)


def hold(notice: Notice) -> bool:
    """Hold ``notice`` for the next cell of this IPython shell; False when
    there is none (no IPython, or a shell without events)."""
    try:
        from IPython import get_ipython
    except ImportError:
        return False
    events = getattr(get_ipython(), "events", None)
    if events is None:
        return False
    with _lock:
        for event, callback in (("pre_run_cell", _cell_starts), ("post_run_cell", _cell_ends)):
            if callback not in events.callbacks.get(event, []):
                events.register(event, callback)
        _held.append(notice)
    return True


def say(notice: Notice) -> None:
    """Say ``notice`` by the rule above."""
    if not hold(notice) and not notice.taken():
        console_print(notice.text, file=sys.stderr)
