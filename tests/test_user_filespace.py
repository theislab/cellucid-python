"""A viewer started with its defaults writes nothing in the user's home.

Nothing of the user's is touched until they ask for it: the agents folder is
made only by ``cellucid mcp`` (turning agent access on), never by a viewer.
The viewer runs in a child interpreter whose ``HOME`` (and Windows profile
folders) is an empty folder of the test's, with the XDG folders and
``CELLUCID_AGENTS_DIR`` unset, so every default path of every platform's
user cache resolves into it; whatever is left there fails the test, named.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from _repository_source import CHILD_PROCESS_FENCE, repository_source_environment

_SERVE_AND_STOP = """
import anndata as ad
import numpy as np
from cellucid import AnnDataServer

adata = ad.AnnData(X=np.zeros((2, 1), np.float32), obsm={"X_umap": np.array([[0, 0], [1, 1]], np.float32)})
server = AnnDataServer(adata, host="127.0.0.1", port=0, quiet=True, serve_web_ui=False)
# Its page holds a viewer channel, as cellucid serve's and serve_anndata()'s do.
server.viewer_channel = True
server.start_background()
assert server._host_viewer is not None, "the server holds a viewer, which is what would be published"
server.stop()
print("served and stopped")
"""


def test_a_viewer_started_with_its_defaults_writes_nothing_in_the_users_home(tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    environment = repository_source_environment(
        HOME=str(home),
        USERPROFILE=str(home),
        LOCALAPPDATA=str(home / "AppData" / "Local"),
        APPDATA=str(home / "AppData" / "Roaming"),
        MPLCONFIGDIR=str(tmp_path / "matplotlib"),
    )
    for name in ("XDG_CACHE_HOME", "XDG_DATA_HOME", "XDG_CONFIG_HOME", "XDG_STATE_HOME", "CELLUCID_AGENTS_DIR"):
        environment.pop(name, None)
    run = subprocess.run(
        [sys.executable, "-c", _SERVE_AND_STOP],
        env=environment,
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=CHILD_PROCESS_FENCE,
        check=False,
    )
    assert run.returncode == 0, run.stdout + run.stderr
    assert "served and stopped" in run.stdout
    left = sorted(str(path.relative_to(home)) for path in home.rglob("*"))
    assert left == [], f"written in the user's home: {left}"
