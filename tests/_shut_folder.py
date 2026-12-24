"""A folder nobody may write in, on every system (:func:`shut_folder`)."""

from __future__ import annotations

import contextlib
import os
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

#: Whether there is such a folder for this process: none is shut to root.
CAN_BE_SHUT = sys.platform == "win32" or os.geteuid() != 0

#: Everyone, as Windows names them in every language.
_EVERYONE = "*S-1-1-0"


@contextlib.contextmanager
def shut_folder(folder: Path) -> Iterator[Path]:
    """Make ``folder``, in which nobody may make a file or a folder, and
    remove it. Windows knows no mode: there the right to add either is denied
    to everyone."""
    folder.mkdir()
    if sys.platform == "win32":
        subprocess.run(["icacls", str(folder), "/deny", f"{_EVERYONE}:(WD,AD)"], check=True, capture_output=True)
    else:
        folder.chmod(0o500)
    try:
        yield folder
    finally:
        if sys.platform == "win32":
            subprocess.run(["icacls", str(folder), "/remove:d", _EVERYONE], check=True, capture_output=True)
        else:
            folder.chmod(0o700)
        folder.rmdir()
