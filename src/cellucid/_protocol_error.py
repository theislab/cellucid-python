"""
The refusals of the viewer protocol.

:class:`ProtocolError` is what a command or an event that breaks one rule of
the viewer protocol raises, in either direction; :class:`ViewerProtocolError`
is the same refusal of what a viewer sent, which ends that viewer's channel.
They live in a module of their own, with the standard library (and :mod:`cellucid._refusal`) only, because
the channel (:mod:`cellucid._viewer_channel`) and the message checks
(:mod:`cellucid.jupyter._wire`) both raise them, and the server and the
notebook package load those two in either order.

Every code is the web app's for the same rule, one of those its viewer
protocol document lists (``viewer_protocol.json``, ``refusalCodes``), or,
for a rule only the packages check, one of theirs: ``refusal_codes.json``
among the tests' fixtures, which cellucid-r holds a copy of, says each with
what it means. The tests compare every code either package names with the
two lists, so a code cannot drift from the web app's.
"""

from __future__ import annotations

from ._refusal import CodedError


class ProtocolError(CodedError, ValueError):
    """A command or an event that breaks one rule of the viewer protocol.

    ``code`` names the rule: for a rule the web app holds too, the code it
    refuses the same frame by (``"protocol-action-type"``), so the two sides
    refuse it by the same name; for a rule only the packages check, theirs
    (``"protocol-hello"``). cellucid-r refuses the same frame with a
    condition of class ``cellucid_protocol_error`` and the same ``code``.
    """


class ViewerProtocolError(ProtocolError):
    """A frame or an event a viewer sent that breaks a rule: the channel
    closes the viewer's socket (1008) and delivers nothing of it.

    It tells the channel the viewer was wrong, where any other exception a
    delivery raises is a notebook hook's, logged with the channel kept open:
    a hook may raise a :class:`ProtocolError` of its own (a command it sends
    that breaks a rule), and that one must not close the channel.
    """
