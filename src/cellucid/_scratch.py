"""
Scratch folders: where the package writes the arrays it lays out or decodes;
the memory this process may use, which sizes what is held beside them; and the
CPUs it may use, which size the threads its work runs on.

A served store (:mod:`cellucid._served_store`) writes its snapshots, its
gene-major layouts and the decoded copies of compressed source arrays here;
``prepare()`` decodes a compressed matrix it reads from a file
(``backed="r"``) here (:mod:`cellucid.prepare_data._gene_major`). Each folder
is made when first needed, in the temporary folder, and removed when its
owner closes it -- after every memory-mapped array kept in it is let go,
since Windows removes no file that is mapped. A mapped array has its whole
space on the disk from the start (:meth:`Scratch.array`). The folder's name says whose it is
(:func:`cellucid._owners.owner_tag`), so the next folder made removes those
of processes known to have died before removing their own (a killed kernel):
:func:`remove_stale_scratch`.

A process in a Slurm job or a container may use less than the machine has:
some of its cores (an affinity mask), a share of their time (a cgroup CPU
quota) and a part of its memory (a cgroup memory limit, which the kernel
enforces by killing the process). Every size taken from the machine starts
from what the process may use: :func:`usable_memory_bytes` and
:func:`usable_cpu_count`. cellucid-r's ``.usable_memory_bytes()`` and
``.usable_cores()`` (``R/native.R``) read them the same way.
"""

from __future__ import annotations

import contextlib
import errno
import math
import os
import shutil
import sys
import tempfile
import threading
import time
from pathlib import Path, PurePosixPath
from typing import TYPE_CHECKING, Any, Protocol

from ._contracts import ViewerError
from ._owners import owner_gone, owner_tag
from ._whole_file import NO_ROOM, WriteError

if TYPE_CHECKING:
    import numpy as np

__all__ = [
    "SCRATCH_PREFIX",
    "Scratch",
    "remove_stale_scratch",
    "usable_cpu_count",
    "usable_memory_bytes",
]

#: How the name of a scratch folder in the temporary folder starts; then come
#: its owner (:func:`cellucid._owners.owner_tag`), a dot and a random part.
SCRATCH_PREFIX = "cellucid-scratch-"

#: How often a folder another process still holds is tried again (:meth:`Scratch.close`).
_AGAIN_SECONDS = 0.05

#: Where Linux mounts the cgroup trees, and where a process's own cgroups are named.
_CGROUP_ROOT = Path("/sys/fs/cgroup")
_PROC_CGROUP = Path("/proc/self/cgroup")

#: A cgroup v1 memory limit at or above this is none: the kernel writes "no
#: limit" as the largest multiple of the page size below 2^63.
_CGROUP_V1_NO_LIMIT = 2**62


def _cgroup_memory_limit(text: str) -> int | None:
    """The bytes a cgroup memory limit file allows (``memory.max`` of cgroup
    v2, ``memory.limit_in_bytes`` of v1), or None for no limit or text this
    does not read."""
    value = text.strip()
    if not value.isdigit():
        return None  # "max" (v2: no limit), or not a count
    limit = int(value)
    return limit if 0 < limit < _CGROUP_V1_NO_LIMIT else None


def _cgroup_cpu_limit(quota: str, period: str) -> int | None:
    """The CPUs a cgroup CPU quota allows: ``quota`` of CPU time every
    ``period`` (the two fields of v2's ``cpu.max``; v1's ``cpu.cfs_quota_us``
    and ``cpu.cfs_period_us``), rounded up and at least 1; None for no quota
    ("max" in v2, -1 in v1) or text this does not read."""
    quota, period = quota.strip(), period.strip()
    if not (quota.isdigit() and period.isdigit()) or int(period) == 0:
        return None
    return max(1, math.ceil(int(quota) / int(period)))


def _cgroup_folders(cgroups: str, root: Path, controller: str) -> list[Path]:
    """The folders of the cgroups ``controller`` ("memory", "cpu") limits this
    process by, its own and every one above it up to ``root``: from the lines
    of ``/proc/self/cgroup`` (``cgroups``), the unified tree of cgroup v2
    (``0::/path``) and the controller's own tree in v1 (``4:cpu,cpuacct:/path``,
    under ``root/cpu,cpuacct`` or ``root/cpu``). A container sees its own
    cgroup at ``root`` itself (a path of its own outside it is skipped, its
    ancestors read)."""
    folders: list[Path] = []
    for line in cgroups.splitlines():
        fields = line.split(":", 2)
        if len(fields) != 3:
            continue
        _, controllers, path = fields
        if controllers == "":
            bases = [root]
        elif controller in controllers.split(","):
            bases = [root / controllers, root / controller]
        else:
            continue
        parts = PurePosixPath(path).parts[1:]
        if ".." in parts:
            parts = ()  # a cgroup outside this namespace's tree: only its root is read
        for base in bases:
            folders.extend(base.joinpath(*parts[:depth]) for depth in range(len(parts), -1, -1))
    return folders


def _read_text(path: Path) -> str | None:
    try:
        return path.read_text()
    except (OSError, UnicodeDecodeError):
        return None


def _cgroup_memory_bytes(cgroups: str, root: Path) -> int | None:
    """The smallest memory limit on this process's cgroups and their ancestors
    (:func:`_cgroup_folders`), or None where none is set."""
    limits = [
        _cgroup_memory_limit(text)
        for folder in _cgroup_folders(cgroups, root, "memory")
        for name in ("memory.max", "memory.limit_in_bytes")
        if (text := _read_text(folder / name)) is not None
    ]
    return min((limit for limit in limits if limit is not None), default=None)


def _cgroup_cpus(cgroups: str, root: Path) -> int | None:
    """The fewest CPUs a quota on this process's cgroups and their ancestors
    allows (:func:`_cgroup_folders`), or None where none is set."""
    limits: list[int | None] = []
    for folder in _cgroup_folders(cgroups, root, "cpu"):
        if (both := _read_text(folder / "cpu.max")) is not None:
            fields = both.split()
            limits.append(_cgroup_cpu_limit(*fields) if len(fields) == 2 else None)
        quota, period = _read_text(folder / "cpu.cfs_quota_us"), _read_text(folder / "cpu.cfs_period_us")
        if quota is not None and period is not None:
            limits.append(_cgroup_cpu_limit(quota, period))
    return min((limit for limit in limits if limit is not None), default=None)


def _process_cgroups() -> str:
    """The lines of ``/proc/self/cgroup`` on Linux; nothing elsewhere or where it cannot be read."""
    if not sys.platform.startswith("linux"):
        return ""
    return _read_text(_PROC_CGROUP) or ""


def _physical_memory_bytes() -> int | None:
    """The physical memory of this machine, in bytes: ``sysconf`` on Linux
    and macOS, ``GlobalMemoryStatusEx`` on Windows; None where neither answers."""
    try:
        if sys.platform == "win32":
            import ctypes

            class _Status(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            status = _Status()
            status.dwLength = ctypes.sizeof(_Status)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):  # type: ignore[attr-defined]
                return int(status.ullTotalPhys)
        else:
            pages = os.sysconf("SC_PHYS_PAGES")
            size = os.sysconf("SC_PAGE_SIZE")
            if pages > 0 and size > 0:
                return int(pages * size)
    except (OSError, ValueError, AttributeError):
        pass
    return None


def usable_memory_bytes() -> int:
    """The memory this process may use, in bytes: the machine's physical
    memory, or less where a cgroup on the process or above it limits it (a
    Slurm job's ``--mem``, a container's ``--memory``; Linux, cgroup v1 and
    v2); 8 GiB where neither is known (the device the web app takes a
    browser that reports nothing to be)."""
    known = [
        size
        for size in (_physical_memory_bytes(), _cgroup_memory_bytes(_process_cgroups(), _CGROUP_ROOT))
        if size is not None
    ]
    return min(known, default=8 * 2**30)


def usable_cpu_count() -> int:
    """The CPUs this process may run on, at least 1.

    A process confined to some of the machine's cores (a Slurm job's cpuset,
    a container's, ``taskset``) or to a share of their time (a cgroup CPU
    quota, a container's ``--cpus``) that started a thread for every core
    would run many threads a core, each holding its own buffers. This counts
    the cores the process may use: ``os.process_cpu_count()`` on Python 3.13+
    (which also honours ``PYTHON_CPU_COUNT``), the affinity mask
    (``os.sched_getaffinity``) where the platform has one (Linux), else every
    core (``os.cpu_count()``: macOS and Windows confine no process to some
    cores by default); and at most the CPUs a cgroup quota on the process or
    above it allows, rounded up.
    """
    count: int | None
    process_cpu_count = getattr(os, "process_cpu_count", None)
    if process_cpu_count is not None:
        count = process_cpu_count()
    else:
        affinity = getattr(os, "sched_getaffinity", None)
        count = len(affinity(0)) if affinity is not None else os.cpu_count()
    count = max(1, count or 1)
    quota = _cgroup_cpus(_process_cgroups(), _CGROUP_ROOT)
    return count if quota is None else min(count, quota)


class Mapped(Protocol):
    """Something holding a memory-mapped file of a scratch folder, let go on :meth:`release`."""

    def release(self) -> None: ...


def remove_stale_scratch(temporary: Path | None = None) -> list[Path]:
    """Remove the scratch folders whose process has ended (a kernel killed
    before it closed them), and return them. A folder whose owner runs, runs
    where it cannot be asked about (another node sharing this temporary
    folder: :func:`cellucid._owners.owner_gone`), or names none, is left
    alone. Nothing in a folder is opened: Windows removes no file another
    process has open, so its owner could not remove it meanwhile."""
    removed = []
    for folder in Path(temporary or tempfile.gettempdir()).glob(f"{SCRATCH_PREFIX}*"):
        if owner_gone(folder.name.removeprefix(SCRATCH_PREFIX).rpartition(".")[0]):
            shutil.rmtree(folder, ignore_errors=True)
            removed.append(folder)
    return removed


def _no_room(size: int, error: OSError) -> WriteError:
    """The error of ``size`` bytes the temporary folder has no room for, saying what to do."""
    return WriteError(
        "write-cut",
        error.errno,
        f"{size / 1e6:,.1f} MB are needed in the temporary folder {tempfile.gettempdir()}, which has no room for them. "
        "Free some space there, or set TMPDIR to a folder with more and start Python again.",
    )


def _require_room(folder: Path, size: int) -> None:
    """Refuse ``size`` bytes the disk ``folder`` is on has not free now."""
    if shutil.disk_usage(folder).free < size:
        raise OSError(errno.ENOSPC, os.strerror(errno.ENOSPC), str(folder))


def _take_space(path: Path) -> None:
    """Give the file at ``path`` its whole length on the disk now, or say
    there is no room for it.

    A file made longer than what was written to it takes its blocks as they
    are written, and a write through a memory map that finds no block left is
    no error: the system ends the process (SIGBUS), and a notebook's kernel
    with everything it holds."""
    size = path.stat().st_size
    reserve = getattr(os, "posix_fallocate", None)  # neither macOS nor Windows has it
    if reserve is not None:
        try:
            with open(path, "r+b") as file:
                reserve(file.fileno(), 0, size)
            return
        except OSError as error:
            if error.errno in NO_ROOM:
                raise
            # A file system that cannot reserve: its free space is asked.
    _require_room(path.parent, size)


class Scratch:
    """One scratch folder, made when first needed and removed by :meth:`close`.

    ``stop``, when set, refuses a new folder (its owner is closing). What maps
    a file of the folder is kept (:meth:`keep`) and let go first on close.
    """

    def __init__(self, stop: threading.Event | None = None) -> None:
        self._stop = stop
        self._lock = threading.Lock()
        self._kept: list[Mapped] = []
        self.folder: Path | None = None

    def path(self) -> Path:
        """The folder, made now if it was not."""
        with self._lock:
            if self._stop is not None and self._stop.is_set():
                raise ViewerError("viewer-store-closed", "The served store is closed.")
            if self.folder is None:
                remove_stale_scratch()
                self.folder = Path(tempfile.mkdtemp(prefix=f"{SCRATCH_PREFIX}{owner_tag()}."))
            return self.folder

    def array(self, name: str, dtype: np.dtype[Any], shape: tuple[int, ...]) -> np.memmap:
        """A new array of zeros in the folder, memory-mapped from ``name.npy``,
        whose space on the disk is taken now (:func:`_take_space`): one there
        is no room for is refused here, by an ``OSError`` saying what to do."""
        import numpy as np

        path = self.path() / f"{name}.npy"
        mapped: np.memmap | None = None
        try:
            mapped = np.lib.format.open_memmap(path, mode="w+", dtype=dtype, shape=shape)
            _take_space(path)
            return mapped
        except OSError as error:
            mapped = None  # Windows removes no file that is mapped
            path.unlink(missing_ok=True)
            if error.errno in NO_ROOM:
                raise _no_room(math.prod(shape) * dtype.itemsize, error) from error
            raise

    def require_room(self, size: int) -> None:
        """Refuse now arrays of ``size`` bytes there is no room for, which a
        worker would make later (:meth:`array`): the call that shows an object
        then says so, not a viewer that has it open."""
        try:
            _require_room(self.path(), size)
        except OSError as error:
            raise _no_room(size, error) from error

    def remove(self, path: Path) -> None:
        """Remove the file at ``path`` of an :meth:`array` let go already, and
        give its space on the disk back: by its path, since an array given
        here would map the file still, and Windows removes no file that is
        mapped. One that cannot be removed goes with the folder."""
        with contextlib.suppress(OSError):
            path.unlink(missing_ok=True)

    def keep(self, mapped: Mapped) -> None:
        """Let ``mapped``'s memory-mapped file go when the folder is closed."""
        with self._lock:
            self._kept.append(mapped)

    def release(self) -> None:
        """Let every memory-mapped array kept here go (each one's own lock taken
        outside this one, which it may take inside its own)."""
        with self._lock:
            kept = list(self._kept)
        for mapped in kept:
            mapped.release()

    def close(self, wait: float = 0.0) -> None:
        """Let every mapped array go, then remove the folder. Where processes
        that are ending may still use it, ``wait`` is the longest (in seconds)
        their end is waited for: Windows removes no file one of them has open.
        What is held even then goes with the next folder made once this
        process has ended (:func:`remove_stale_scratch`)."""
        self.release()
        with self._lock:
            folder, self.folder = self.folder, None
        if folder is None:
            return
        until = time.monotonic() + wait
        while True:
            shutil.rmtree(folder, ignore_errors=True)
            if not folder.exists() or time.monotonic() >= until:
                return
            time.sleep(_AGAIN_SECONDS)
