"""cellucid-r's side of the tests that compare this package with it: R itself, asked.

A value both packages must agree on (a function's arguments, an export, a
text, an answer to a request) is read from R running cellucid-r, never from
the text of its source. R loads the package from the cellucid-r checkout the
other comparisons read (``_web_root.sibling_root``, ``CELLUCID_R_ROOT``) with
``pkgload::load_all``, so what is compared is the checkout, not a build of it
installed earlier. The R is ``CELLUCID_RSCRIPT``, else the workspace's
(``.environments/r/bin``, found above this checkout, put first on the path:
its Rscript activates that environment), else the ``Rscript`` on the path,
and its library must hold pkgload and cellucid-r's imports. Where there is
none the test is skipped, unless ``CELLUCID_REQUIRE_R`` is 1: then it fails.
This repository's CI installs R in one cell of its test matrix and sets it
there; the other cells skip, and cellucid-r's own checks hold its side.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from functools import cache
from pathlib import Path
from typing import Any

import pytest
from _repository_source import CHILD_PROCESS_FENCE
from _web_root import sibling_root

#: Loads the checkout named by its first argument and evaluates its second in
#: cellucid's namespace (so an internal value reads as the package reads it),
#: printing the value as JSON, every vector a list.
_EVALUATE = (
    "arguments <- commandArgs(TRUE);"
    "suppressMessages(pkgload::load_all(arguments[[1L]], export_all = FALSE, helpers = FALSE, quiet = TRUE));"
    "value <- eval(parse(text = arguments[[2L]]), envir = asNamespace('cellucid'));"
    "cat(jsonlite::toJSON(value, auto_unbox = FALSE, null = 'null', digits = NA))"
)


def _workspace_r() -> Path | None:
    for folder in Path(__file__).resolve().parents:
        if (folder / ".environments" / "r" / "bin" / "Rscript").exists():
            return folder / ".environments" / "r" / "bin"
    return None


@cache
def _rscript() -> tuple[str, dict[str, str]] | None:
    """An Rscript whose library has pkgload, with the environment it runs in, or None."""
    workspace = _workspace_r()
    environment = dict(os.environ)
    if workspace is not None:
        environment["PATH"] = f"{workspace}{os.pathsep}{environment.get('PATH', '')}"
    candidates = [
        os.environ.get("CELLUCID_RSCRIPT"),
        None if workspace is None else str(workspace / "Rscript"),
        shutil.which("Rscript"),
    ]
    for candidate in candidates:
        if not candidate or not Path(candidate).exists():
            continue
        found = subprocess.run(
            [candidate, "-e", "quit(status = if (requireNamespace('pkgload', quietly = TRUE)) 0 else 1)"],
            capture_output=True, env=environment, check=False, timeout=CHILD_PROCESS_FENCE,
        )
        if found.returncode == 0:
            return candidate, environment
    return None


@cache
def evaluated_by_r(expression: str) -> Any:
    """The value of the R ``expression``, evaluated in the namespace of
    cellucid-r as its checkout holds it, as JSON reads it (every R vector a
    list, a named list an object). Skipped where no R can load it, or without
    the checkout (unless R or the siblings are required)."""
    found = _rscript()
    if found is None:
        missing = "No Rscript with pkgload on this machine (CELLUCID_RSCRIPT names one)."
        if os.environ.get("CELLUCID_REQUIRE_R") == "1":
            pytest.fail(f"CELLUCID_REQUIRE_R is 1, and R cannot be asked: {missing}")
        pytest.skip(missing)
    root = sibling_root("cellucid-r")
    if root is None:
        pytest.skip("cellucid-r is not checked out beside this repository (set CELLUCID_R_ROOT to name its checkout).")
    rscript, environment = found
    completed = subprocess.run(
        [rscript, "-e", _EVALUATE, str(root), expression],
        capture_output=True, text=True, encoding="utf-8", env=environment, check=False, timeout=CHILD_PROCESS_FENCE,
    )
    if completed.returncode != 0:
        pytest.fail(f"R could not evaluate {expression}: {completed.stderr}")
    return json.loads(completed.stdout)
