"""
What runs between a notebook's cells prints, shown under the viewer.

A notebook widget hears its viewer between cells, on the channel's thread: a
notebook gives what is printed there to no cell (JupyterLab lists it in its
log console, where nobody looks for it). :func:`printed_to` hands what this
thread writes to ``sys.stdout`` and ``sys.stderr`` to the widget, whose own
output shows it under the viewer, in every notebook that shows the viewer.

Only the thread that asks is heard: a cell running on another thread at the
same time prints where it always does.
"""

from __future__ import annotations

import sys
import threading
from collections.abc import Callable, Iterable, Iterator
from contextlib import contextmanager
from typing import Any

_STREAMS = ("stdout", "stderr")

#: Who takes what a thread writes, by the thread's id.
_takers: dict[int, _Lines] = {}
_lock = threading.Lock()


class _Lines:
    """Text written in any pieces, handed on whole lines at a time."""

    def __init__(self, take: Callable[[str], None]) -> None:
        self._take = take
        self._rest = ""

    def write(self, text: str) -> int:
        whole, newline, rest = (self._rest + text).rpartition("\n")
        self._rest = rest
        if newline:
            self._take(whole + newline)
        return len(text)

    def end(self) -> None:
        """Hand on a last line that ended without its line break."""
        if self._rest:
            self._take(self._rest + "\n")
            self._rest = ""


class _ByThread:
    """``sys.stdout`` (or ``sys.stderr``) while a thread is heard: what that
    thread writes goes to its taker, and everything else to ``stream``, the
    stream that stood here."""

    def __init__(self, stream: Any) -> None:
        self.stream = stream

    def write(self, text: str) -> int:
        taker = _takers.get(threading.get_ident())
        return self.stream.write(text) if taker is None else taker.write(text)

    def writelines(self, lines: Iterable[str]) -> None:
        for line in lines:
            self.write(line)

    def __getattr__(self, name: str) -> Any:
        return getattr(self.stream, name)


@contextmanager
def printed_to(take: Callable[[str], None]) -> Iterator[None]:
    """Hand ``take`` what this thread prints meanwhile, whole lines at a time."""
    thread = threading.get_ident()
    lines = _Lines(take)
    with _lock:
        before = _takers.get(thread)
        _takers[thread] = lines
        for name in _STREAMS:
            if not isinstance(getattr(sys, name), _ByThread):
                setattr(sys, name, _ByThread(getattr(sys, name)))
    try:
        yield
    finally:
        lines.end()
        with _lock:
            if before is None:
                del _takers[thread]
            else:
                _takers[thread] = before
            if not _takers:
                # A cell that redirected the stream meanwhile keeps its own.
                for name in _STREAMS:
                    stream = getattr(sys, name)
                    if isinstance(stream, _ByThread):
                        setattr(sys, name, stream.stream)


__all__ = ["printed_to"]
