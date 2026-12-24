"""A refusal told apart by the code of the rule it breaks.

The package's own refusals carry ``code`` (``test_refusal_codes_contract.py``):
a test names the class and the code, never the words of the message.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager

import pytest

import cellucid


@contextmanager
def refused(code: str, error: type[Exception] | None = None) -> Iterator[pytest.ExceptionInfo[Exception]]:
    """The body is refused with ``error`` by the rule ``code`` names; without
    ``error``, with the class of the code's family: ``ArgumentError`` for
    ``argument-…`` and for a file that is not what it should be (``file-…``,
    ``folder-…``), ``WebCacheError`` for ``web-…``, ``WriteError`` for
    ``write-…``, ``ViewerError`` for ``viewer-…``, else ``RoundTripError``."""
    families = {
        "argument": cellucid.ArgumentError,
        "file": cellucid.ArgumentError,
        "folder": cellucid.ArgumentError,
        "viewer": cellucid.ViewerError,
        "web": cellucid.WebCacheError,
        "write": cellucid.WriteError,
    }
    family = families.get(code.split("-", 1)[0], cellucid.RoundTripError)
    with pytest.raises(error or family) as refusal:
        yield refusal
    assert getattr(refusal.value, "code", None) == code, f"{code} expected, refused by {getattr(refusal.value, 'code', None)}: {refusal.value}"
