"""Start Cellucid in Claude Desktop: its newest release or, where that cannot be fetched, the one that is here.

Nobody updates an installed extension, while the viewer's page is always today's. So each start looks for a newer
release of the package, for as long as the index answers, and says nothing when it does not: the page is told apart from
an older package when it opens.
"""

import os
import subprocess
import sys
from pathlib import Path

folder = Path(__file__).resolve().parents[1]
lock = folder / "uv.lock"
here = lock.read_bytes()


def sync(*how: str) -> bool:
    """Bring the packages to what the lock file says. The app speaks to this process on its input and output, so uv is given
    neither, and uv is never stopped midway, for it may be writing the packages: a silent network costs one wait."""
    try:
        done = subprocess.run(
            [os.environ.get("UV", "uv"), "sync", "--quiet", "--directory", str(folder), *how],
            env={**os.environ, "UV_HTTP_TIMEOUT": "10", "UV_HTTP_RETRIES": "0"},
            stdin=subprocess.DEVNULL,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    except OSError:
        return False
    return done.returncode == 0


if not sync("--upgrade-package", "cellucid"):
    # The lock file may name a release that did not come, and the packages may be half replaced.
    lock.write_bytes(here)
    sync("--offline")

from cellucid.cli import main  # noqa: E402 - imported once its files are in place

sys.exit(main())
