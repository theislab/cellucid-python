"""The developer documentation names what is there.

The pages a maintainer finds the code by (the web app's, the Python
package's and the R package's developer docs, and the contributing guide)
give files, folders and symbols in backticks. Each must exist where the page
says: a file in this repository or a sibling checkout, a symbol in the file a
page names beside it. The web app's ``scripts/check-map-names.mjs`` reads the
pages; its header says how a name is found. The sections of a decision record
on what was decided, tried and measured, and a table row that starts with a
date, name the past and are not read.

``NO_FILES`` lists the names these pages give that are no file of any
repository on purpose, each with the reason. A name that goes stale is
corrected on its page, never added there.
"""

from __future__ import annotations

import json
import os
import subprocess

from _web_root import REPOSITORY, node_executable, web_file

PAGES = (
    "docs/user_guide/web_app/p_developer_docs",
    "docs/user_guide/python_package/h_developer_docs",
    "docs/user_guide/r_package/h_developer_docs",
    "docs/contributing",
    "CONTRIBUTING.md",
)

#: Names the pages give that are no file of any repository, and what each is.
NO_FILES = {
    "_cellucid/anndata/": "the served store's route, not a file",
    ".zarr/": "the ending of a Zarr store's folder",
    "manifest.json": "the record of a kept directory in the browser's storage",
    "W/": "the prefix of a weak validator (ETag)",
    ".environments/bootstrap.sh": "the development workspace's entry point that builds the environments, beside the repositories",
    "conversation.md": "the file the app exports a conversation as",
    "history.branch.lock": "an action's name",
    "cellucid/assets/js/app/ui/modules/my-feature-controls.js": "the module the guide has its reader write",
    "build.json": "the record of the web app a package keeps, in a person's cache folder",
    "deployed.json": "the file each deployment adds to www.cellucid.com, saying which commit it serves",
    "filelist.txt": "a file of NCBI GEO's server",
    "geo/README.txt": "a file of NCBI GEO's server",
    "NetworkObserver.js": "a file of Chromium's developer tools",
    "[eks]_*.c": "FreeBSD's msun sources, read from a copy and never kept",
    "palantir/*.py": "Palantir's sources, read as a reference",
    "utils.py": "Palantir's source, read as a reference",
    "core.py": "Palantir's source, read as a reference",
    "_paga.py": "scanpy's source, read as a reference",
    "openTSNE/affinity.py": "openTSNE's source, read as a reference",
    "scib/metrics/lisi.py": "scib's source, read as a reference",
}


def test_every_name_the_developer_pages_give_is_there() -> None:
    script = web_file("scripts/check-map-names.mjs")
    node = node_executable("the check of the developer pages' names")
    result = subprocess.run(
        [node, str(script), "--in", "cellucid-python", "--no-files", json.dumps(NO_FILES), *PAGES],
        cwd=REPOSITORY,
        env={**os.environ, "CELLUCID_PYTHON_ROOT": str(REPOSITORY)},
        capture_output=True,
        text=True,
        timeout=300,
        check=False,
    )
    assert result.returncode == 0, (
        "Correct each name on its page, or add it to NO_FILES with the reason it is no file:\n"
        + result.stdout
        + result.stderr
    )
