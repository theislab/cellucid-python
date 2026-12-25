"""The sibling repositories' checkouts, for the tests that compare with them or run their readers.

``CELLUCID_WEB_ROOT`` names the web app's checkout (a worktree of the
``cellucid`` repository) and ``CELLUCID_R_ROOT`` cellucid-r's; without them,
the checkout beside this repository is used. A checkout that is there must
hold what a test reads from it: a file it lacks fails the test (a shared file
renamed or deleted on one side is a divergence, never a skip), and a named
folder that is not a checkout of that repository fails it too.

Where a sibling is not there (this repository checked out alone, an sdist, an
installed package, a variable naming a folder that does not exist) the test is
skipped, saying where it looked, unless ``CELLUCID_REQUIRE_SIBLINGS`` is
``1``: this repository's CI checks out both siblings at ``main`` and sets it,
so there a missing checkout fails the test instead of turning the comparison
into a skip. CI fetches only a part of the web app: a test that reads a path
outside that part fails beside a whole checkout too, naming the workflow to
add it to.

A shared file is held to its other copy byte for byte by
:func:`assert_shared_file`. The web repository is the home of every file the
three repositories share; this repository is the home of the files only the
two packages share, which cellucid-r copies, each listed in the web
repository's ``scripts/shared-files.mjs`` (``PACKAGE_SHARED_FILES``). No
digest is written anywhere: when two copies differ, one command in the web
repository makes every copy of every shared file agree again
(:data:`SYNC_SHARED_FILES`).
"""

from __future__ import annotations

import os
from functools import cache
from pathlib import Path, PurePosixPath
from typing import Any

import pytest
import yaml
from _repository_source import CHILD_PROCESS_FENCE

REPOSITORY = Path(__file__).resolve().parents[1]

#: Each sibling repository: the variable that names its checkout, and the
#: entry a checkout of it must hold.
_SIBLINGS = {
    "cellucid": ("CELLUCID_WEB_ROOT", Path("assets") / "js"),
    "cellucid-r": ("CELLUCID_R_ROOT", Path("DESCRIPTION")),
}


def siblings_required() -> bool:
    """Whether a missing sibling checkout (or Node) fails a test instead of skipping it."""
    return os.environ.get("CELLUCID_REQUIRE_SIBLINGS") == "1"


def _not_there(repository: str) -> str:
    """Where ``repository`` was looked for and not found, as one sentence."""
    variable, _ = _SIBLINGS[repository]
    named = os.environ.get(variable)
    if named:
        return f"{repository} is not there: {variable} names {named}, which does not exist."
    return f"{repository} is not checked out beside this repository (set {variable} to name its checkout)."


def sibling_root(repository: str) -> Path | None:
    """The checkout of ``repository`` (``cellucid`` for the web app, or
    ``cellucid-r``), or None when it is not there and none is required."""
    variable, marker = _SIBLINGS[repository]
    named = os.environ.get(variable)
    root = Path(named) if named else REPOSITORY.parent / repository
    if (root / marker).exists():
        return root
    if named and root.exists():
        pytest.fail(f"{variable} ({root}) is not a checkout of {repository} (it has no {marker.as_posix()}).")
    if siblings_required():
        pytest.fail(f"CELLUCID_REQUIRE_SIBLINGS is 1, and {_not_there(repository)}")
    return None


@cache
def _sparse_checkouts(repository: str) -> dict[str, list[str]]:
    """The patterns of ``repository`` each workflow here fetches for the
    tests, by the workflow's file name: only those that fetch a part of it."""
    fetched: dict[str, list[str]] = {}
    for workflow in sorted((REPOSITORY / ".github" / "workflows").glob("*.yml")):
        for job in yaml.safe_load(workflow.read_text(encoding="utf-8"))["jobs"].values():
            if not any("python -m pytest" in str(step.get("run")) for step in job.get("steps", ())):
                continue
            for step in job.get("steps", ()):
                given = step.get("with") or {}
                if given.get("repository") == f"theislab/{repository}" and "sparse-checkout" in given:
                    fetched[workflow.name] = given["sparse-checkout"].split()
    return fetched


def _require_fetched_by_the_workflows(repository: str, relative: str) -> None:
    """Fail the test that reads a path of a sibling the workflows do not
    fetch: beside a whole checkout it would pass, and fail only on CI."""
    for workflow, patterns in _sparse_checkouts(repository).items():
        whole = [f"/{pattern.removeprefix('/')}" for pattern in patterns]
        if not any(
            f"/{relative}".startswith(pattern) if pattern.endswith("/") else PurePosixPath(f"/{relative}").match(pattern)
            for pattern in whole
        ):
            pytest.fail(f"{workflow} does not fetch {repository}'s {relative}: add it to the sparse-checkout there.")


def sibling_file(repository: str, relative: str) -> Path:
    """A file of a sibling repository's checkout: skipped without that
    checkout (unless one is required), failed when the checkout lacks it."""
    root = sibling_root(repository)
    if root is None:
        pytest.skip(_not_there(repository))
    path = root / relative
    if not path.is_file():
        pytest.fail(f"The {repository} checkout ({root}) has no {relative}.")
    _require_fetched_by_the_workflows(repository, relative)
    return path


def sibling_dir(repository: str, relative: str) -> Path:
    """A directory of a sibling repository's checkout, as :func:`sibling_file`."""
    root = sibling_root(repository)
    if root is None:
        pytest.skip(_not_there(repository))
    path = root / relative
    if not path.is_dir():
        pytest.fail(f"The {repository} checkout ({root}) has no {relative}/.")
    _require_fetched_by_the_workflows(repository, f"{relative}/")
    return path


def node_executable(purpose: str) -> str:
    """The ``node`` that runs the web app's code for ``purpose``: skipped
    without Node, unless the siblings are required (as in this repository's
    CI), where its absence fails the test."""
    import shutil

    node = shutil.which("node")
    if node is not None:
        return node
    if siblings_required():
        pytest.fail(f"CELLUCID_REQUIRE_SIBLINGS is 1 but Node is not installed: {purpose} cannot run.")
    pytest.skip(f"Node is not installed: {purpose} cannot run.")


def web_file(relative: str) -> Path:
    """A file of the web app's checkout, as :func:`sibling_file`."""
    return sibling_file("cellucid", relative)


#: The one command that makes every copy of every shared file agree, run in
#: the web repository: it writes the generated files again and copies every
#: home into the packages.
SYNC_SHARED_FILES = "node scripts/sync-shared-files.mjs"


def assert_shared_file(ours: str, theirs: str, *, repository: str = "cellucid", then: str = "") -> None:
    """This repository's ``ours`` is byte for byte ``repository``'s ``theirs``
    (both relative to their repository's root): the web app's file for a file
    whose home is the web repository, cellucid-r's copy for one whose home is
    here. Skipped without that checkout, unless the siblings are required
    (:func:`sibling_file`). ``then`` names what to run after the copies agree
    again, for a file generated code is written from.

    A pair whose home is here is also one the web repository's list of the
    files only the two packages share names, so :data:`SYNC_SHARED_FILES`
    writes that copy: the command the failure names is the one that makes the
    two agree. That part needs the web checkout and Node, and is skipped
    without them as :func:`web_file` is."""
    other = sibling_file(repository, theirs)
    if (REPOSITORY / ours).read_bytes() != other.read_bytes():
        pytest.fail(
            f"{ours} is not byte for byte {repository}'s {theirs}. Run `{SYNC_SHARED_FILES}` in the web "
            f"repository (cellucid): it makes every copy of every shared file agree{then}."
        )
    if repository == "cellucid-r" and (ours, theirs) not in _package_shared_pairs():
        pytest.fail(
            f"{ours} and cellucid-r's copy {theirs} are not listed in the web repository's "
            f"scripts/shared-files.mjs (PACKAGE_SHARED_FILES), so `{SYNC_SHARED_FILES}` does not write that copy. "
            "Add the pair to that list."
        )


@cache
def _package_shared_pairs() -> frozenset[tuple[str, str]]:
    """Each file only the two packages share and its copy, ``(home here,
    copy in cellucid-r)``, as the web repository's sync script lists them."""
    listed = exported_by_web_script("scripts/shared-files.mjs", "PACKAGE_SHARED_FILES")["PACKAGE_SHARED_FILES"]
    return frozenset(
        (entry["home"], copy["file"]) for entry in listed if entry["repository"] == "cellucid-python"
        for copy in entry["copies"] if copy["repository"] == "cellucid-r"
    )


#: Runs one export of a web generator script and prints what it returns.
_RENDER = (
    "import { pathToFileURL } from 'node:url';"
    # argv[1] is a word, never the script: the script runs its own main()
    # when argv[1] names it.
    "const [script, name] = process.argv.slice(2);"
    "const module = await import(pathToFileURL(script).href);"
    "process.stdout.write(module[name]());"
)


def rendered_by_web(script: str, function: str) -> str:
    """What the web app's generator ``script`` renders now from its source
    (``renderHistoryModel`` from ``app/history/model.js``,
    ``renderActionCatalog`` from the action definitions): a shared file this
    package holds is compared with the source itself, not only with the web
    app's committed copy, so a source changed without regenerating the copies
    fails here too. Skipped without a web checkout or Node, unless the
    siblings are required."""
    import subprocess

    path = web_file(script)
    node = node_executable("the web app's generator")
    completed = subprocess.run(
        [node, "--input-type=module", "-e", _RENDER, "render", str(path), function],
        capture_output=True, text=True, encoding="utf-8", check=False, timeout=CHILD_PROCESS_FENCE,
    )
    if completed.returncode != 0:
        pytest.fail(f"{script} {function}() failed: {completed.stderr}")
    return completed.stdout


#: Prints the named exports of one web module as JSON.
_EXPORTS = (
    "import { pathToFileURL } from 'node:url';"
    # argv[1] is a word, as in _RENDER.
    "const [module, ...names] = process.argv.slice(2);"
    "const loaded = await import(pathToFileURL(module).href);"
    # A class (a typed array's constructor) is written as its name.
    "const named = (key, value) => (typeof value === 'function' ? value.name : value);"
    "process.stdout.write(JSON.stringify(Object.fromEntries(names.map(name => [name, loaded[name]])), named));"
)


def exported_by_web(module: str, *names: str) -> dict[str, Any]:
    """The values the web app's ``module`` (under ``assets/js``) exports as
    ``names``, as the module itself makes them (a class as its name): a value this package must
    share with the web app is compared with the web app's own, never with
    the text of its source. Skipped without a web checkout or Node, unless
    the siblings are required."""
    return exported_by_web_script(f"assets/js/{module}", *names)


def exported_by_web_script(relative: str, *names: str) -> dict[str, Any]:
    """The values the web repository's module ``relative`` (a path of its
    checkout) exports as ``names``, as :func:`exported_by_web`."""
    import json
    import subprocess

    path = web_file(relative)
    node = node_executable("the web app's module")
    completed = subprocess.run(
        [node, "--input-type=module", "-e", _EXPORTS, "exports", str(path), *names],
        capture_output=True, text=True, encoding="utf-8", check=False, timeout=CHILD_PROCESS_FENCE,
    )
    if completed.returncode != 0:
        pytest.fail(f"{relative} could not be imported: {completed.stderr}")
    exported: dict[str, Any] = json.loads(completed.stdout)
    missing = [name for name in names if exported.get(name) is None]
    if missing:
        pytest.fail(f"{relative} exports no {', '.join(missing)}.")
    return exported
