"""
Which process owns what it keeps on disk, and whether that process has ended.

A process that is killed cannot remove its own scratch folder, staging store
or viewer record, so the next process that looks removes it. Each names its
owner, and is removed only when its owner is known to have ended. A process
id says nothing on another computer, nor in another process-id namespace of
this one (a container's, on Linux), and the folder of temporary files, or the
one a dataset is written to, may be shared by several (a cluster's nodes,
containers of one host): so the name says whose it is, and what another's
process left stays until a process of its own computer and namespace looks,
or a person removes it. cellucid-r
names the staging of ``cellucid_prepare()`` and its viewers' records the same
way and judges them by the same rule (``.owner_tag()``, ``.owner_gone()``,
``R/output.R``), so each package removes what a killed process of the other left.
"""

from __future__ import annotations

import os
import re
import sys

__all__ = ["owner_gone", "owner_here", "owner_tag", "process_alive", "this_host"]


def this_host() -> str:
    """This computer's host name, as cellucid-r's ``Sys.info()[["nodename"]]`` gives it."""
    import socket

    return socket.gethostname()


def process_alive(pid: int) -> bool:
    """Whether process ``pid`` runs on this machine, never signaling it
    (``os.kill`` on Windows ends a process, whatever the signal). A process
    that runs but may not be asked (another user's) counts as running."""
    if pid <= 0:
        return False
    if sys.platform == "win32":  # pragma: no cover - Windows only
        import ctypes
        from ctypes import wintypes

        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
        kernel32.OpenProcess.restype = wintypes.HANDLE
        kernel32.GetExitCodeProcess.argtypes = (wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD))
        kernel32.GetExitCodeProcess.restype = wintypes.BOOL
        kernel32.CloseHandle.argtypes = (wintypes.HANDLE,)
        kernel32.CloseHandle.restype = wintypes.BOOL
        handle = kernel32.OpenProcess(0x1000, False, pid)  # PROCESS_QUERY_LIMITED_INFORMATION
        if not handle:
            return ctypes.get_last_error() == 5  # ERROR_ACCESS_DENIED: it runs; no such process otherwise
        try:
            code = wintypes.DWORD()
            return bool(kernel32.GetExitCodeProcess(handle, ctypes.byref(code))) and code.value == 259  # STILL_ACTIVE
        finally:
            kernel32.CloseHandle(handle)
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OverflowError:  # no process id is this large
        return False
    return True


def _namespace() -> str:
    """This process's process-id namespace, which numbers its processes (a
    container's own): the number of ``/proc/self/ns/pid`` on Linux, empty elsewhere."""
    if not sys.platform.startswith("linux"):
        return ""
    try:
        link = os.readlink("/proc/self/ns/pid")
    except OSError:
        return ""
    named = re.fullmatch(r"pid:\[([0-9]+)\]", link)
    return "" if named is None else named[1]


def _machine() -> str:
    """Where a process id names one process: ``<computer>.<namespace>``."""
    return f"{this_host()}.{_namespace()}"


def owner_tag() -> str:
    """This process as what it keeps on disk names it: ``<computer>.<namespace>.<process id>``."""
    return f"{_machine()}.{os.getpid()}"


def owner_here(tag: str) -> bool:
    """Whether ``tag`` (:func:`owner_tag`) names a process of this computer
    and namespace, which can be asked from here whether it runs."""
    machine, _, pid = tag.rpartition(".")
    return machine == _machine() and re.fullmatch("[0-9]+", pid) is not None


def owner_gone(tag: str) -> bool:
    """Whether the process ``tag`` (:func:`owner_tag`) names is known to have
    ended: False for one that runs, one of another computer or namespace, and
    a text that names none."""
    return owner_here(tag) and not process_alive(int(tag.rpartition(".")[2]))
