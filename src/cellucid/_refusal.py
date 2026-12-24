"""
The shape of a refusal.

:class:`CodedError` is what every error class of the package whose ``code``
names a rule is made of. It depends on nothing but the standard library: the
light modules (:mod:`cellucid._contracts`, the viewer channel) and the heavy
ones build theirs on it alike.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any


class Argument(str):
    """The name of an argument, as a part of a :class:`CodedError`'s
    sentence (``knn_key``, ``embedding_defaults['2d']``)."""

    __slots__ = ()


class CodedError(Exception):
    """An error whose ``code`` names the rule that refused, and whose message
    is for people.

    A subclass names a second base, the built-in class a caller may already
    catch (``ValueError``, ``RuntimeError``). A subclass whose ``__init__``
    takes other arguments says in :meth:`_arguments` what to call it with.
    """

    code: str

    # The sentence is given whole, or in parts whose Argument ones name an
    # argument: ``cellucid serve`` says the same sentence with its flags.
    def __init__(self, code: str, *parts: str) -> None:
        super().__init__("".join(parts))
        self.code = code
        self._parts = parts

    def _arguments(self) -> tuple[Any, ...]:
        """What the class is called with to make this error again."""
        return (self.code, *self._parts)

    def said(self, spelled: Callable[[str], str]) -> str:
        """The sentence with every argument named by ``spelled(name)``."""
        return "".join(spelled(part) if isinstance(part, Argument) else part for part in self._parts)

    def __reduce__(self) -> tuple[Any, ...]:
        """How the error is copied, and pickled out of a worker process.
        Python calls a class again with ``args`` alone, which hold the message
        without the code: the error would fail to unpickle, and a process pool
        breaks on a result it cannot read."""
        return type(self), self._arguments(), self.__dict__


class CodedOSError(CodedError, OSError):
    """A refusal by the operating system: an ``OSError`` with its ``errno``,
    said in one sentence without the ``[Errno n]`` prefix."""

    def __init__(self, code: str, errno: int | None, message: str) -> None:
        OSError.__init__(self, errno, message)
        self.code = code

    def _arguments(self) -> tuple[Any, ...]:
        return (self.code, *self.args)

    def __str__(self) -> str:
        return str(self.strerror)
