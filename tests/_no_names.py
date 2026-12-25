"""Nobody tells the name of an address of this computer.

As on a Mac on a VPN, behind a firewall or without a network, only at once and
aloud: there the question ends unanswered after half a minute, for which a
viewer's start would stand still. ``conftest.py`` imports this file for the
tests' own process, and each ``cellucid mcp`` they start runs it first
(``_mcp_client.py``).
"""

import socket


class NameAsked(AssertionError):
    """The network was asked for the name of an address."""


def _asked(address, *_flags):
    raise NameAsked(address)


socket.getfqdn = _asked
socket.gethostbyaddr = _asked
socket.getnameinfo = _asked
