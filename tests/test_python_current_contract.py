from __future__ import annotations

import ast
import itertools
import json
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest
import yaml
from _refusals import refused

from cellucid._viewer_channel import (
    register_event_callback,
    route_event,
    unregister_event_callback,
)
from cellucid.anndata_server import AnnDataServer
from cellucid.jupyter import HOOK_EVENTS, AnnDataViewer, HookRegistry

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
RETIRED_PATH_LANGUAGE = re.compile(
    r"\bfallback\b|fall(?:ing)?[\s-]+back|best[\s_-]*effort|"
    r"\blegacy\b|\bdeprecated\b|deprecation|backwards?[\s_-]*compat|"
    r"\bshim\b",
    re.IGNORECASE,
)
# What others call a thing: their word, not ours (an argument of limma's `eBayes`, the address of a page).
NAMES_OF_OTHERS = re.compile(r"\blegacy = TRUE\b|https?://[^\s)>\"']+")
CURRENT_TEXT_SUFFIXES = {
    ".json",
    ".md",
    ".py",
    ".rst",
    ".sh",
    ".toml",
    ".yaml",
    ".yml",
}


def test_shipped_python_repository_surfaces_contain_only_current_contract_language() -> None:
    roots = [
        REPOSITORY_ROOT / "src",
        REPOSITORY_ROOT / "docs",
        REPOSITORY_ROOT / "scripts",
        REPOSITORY_ROOT / ".github",
    ]
    files = [
        REPOSITORY_ROOT / "README.md",
        REPOSITORY_ROOT / "CHANGELOG.md",
        REPOSITORY_ROOT / "pyproject.toml",
    ]
    for root in roots:
        files.extend(
            path
            for path in root.rglob("*")
            if path.is_file()
            and path.suffix in CURRENT_TEXT_SUFFIXES
            and "_build" not in path.parts
            and ".cellucid-maintenance" not in path.parts
        )

    violations: list[str] = []
    for path in files:
        for line_number, line in enumerate(
            path.read_text(encoding="utf-8").splitlines(),
            start=1,
        ):
            if RETIRED_PATH_LANGUAGE.search(NAMES_OF_OTHERS.sub("", line)):
                violations.append(
                    f"{path.relative_to(REPOSITORY_ROOT)}:{line_number}: {line.strip()}"
                )

    assert violations == []


def test_readme_renders_completely_outside_the_repository() -> None:
    """PyPI serves the long description with no repository to resolve against."""
    readme = (REPOSITORY_ROOT / "README.md").read_text(encoding="utf-8")
    relative_targets = [
        target
        for target in re.findall(r"\]\(([^)\s]+)\)", readme)
        if not target.startswith(("https://", "http://", "#", "mailto:"))
    ]
    assert relative_targets == []


def test_mypy_uses_each_ci_interpreter_and_ci_keeps_the_supported_boundaries() -> None:
    pyproject = (REPOSITORY_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    mypy_section = pyproject.split("[tool.mypy]", maxsplit=1)[1].split(
        "\n[",
        maxsplit=1,
    )[0]
    assert re.search(r"(?m)^\s*python_version\s*=", mypy_section) is None

    _, steps = _workflow_steps("test.yml")
    assert any(step.get("run") == "python -m mypy src/cellucid" for step in steps)
    supported = sorted(re.findall(r'"Programming Language :: Python :: (3\.\d+)"', pyproject), key=lambda version: int(version[2:]))
    ends = {supported[0], supported[-1]}
    for event in ("push", "pull_request", "schedule", "workflow_dispatch"):
        cells = _matrix_cells("test.yml", "test", event)
        assert {cell["python"] for cell in cells if cell["os"] == "ubuntu-latest"} == set(supported), event
        assert ends <= {cell["python"] for cell in cells if cell["os"] == "windows-latest"} <= set(supported), event


def _in_workflow(value: Any, event: str) -> Any:
    """``value`` of a workflow as a run of ``event`` has it. ``&&`` and ``||`` give an operand, as ``and`` and ``or`` do."""
    expression = re.fullmatch(r"\$\{\{ (.*) \}\}", value) if isinstance(value, str) else None
    if expression is None:
        return value
    github = SimpleNamespace(event_name=event, ref="refs/heads/main", run_id="7")
    return eval(expression[1].replace("&&", " and ").replace("||", " or "), {"fromJSON": json.loads, "github": github})


def _matrix_cells(name: str, job: str, event: str) -> list[dict[str, Any]]:
    """The cells GitHub makes of a job's matrix for ``event``: the product of its lists without what ``exclude`` matches;
    an ``include`` entry adds to the cells whose values it keeps, and is a cell of its own where it keeps none's."""
    workflow, _ = _workflow_steps(name)
    matrix = {key: _in_workflow(value, event) for key, value in workflow["jobs"][job]["strategy"]["matrix"].items()}
    include, exclude = matrix.pop("include", []), matrix.pop("exclude", [])
    # A matrix of `include` alone has no product.
    product = [dict(zip(matrix, values, strict=True)) for values in itertools.product(*matrix.values())] if matrix else []
    cells = [cell for cell in product if not any(entry.items() <= cell.items() for entry in exclude)]
    made = len(cells)
    for entry in include:
        kept = [cell for cell in cells[:made] if all(cell[key] == entry[key] for key in entry.keys() & matrix.keys())]
        for cell in kept:
            cell.update(entry)
        if not kept:
            cells.append(dict(entry))
    return cells


def test_a_push_asks_for_one_mac_and_leaves_out_nothing_else() -> None:
    """GitHub gives the organization five Macs at once, and a push of the web
    app needs them; the other events run every cell."""
    whole = _matrix_cells("test.yml", "test", "workflow_dispatch")
    assert {cell["python"] for cell in whole if cell["os"] == "macos-latest"} == {"3.11", "3.12", "3.14"}
    assert len({(cell["os"], cell["python"]) for cell in whole}) == len(whole), "no cell twice"
    for event in ("pull_request", "schedule"):
        assert _matrix_cells("test.yml", "test", event) == whole, event
    push = _matrix_cells("test.yml", "test", "push")
    assert [cell["python"] for cell in push if cell["os"] == "macos-latest"] == ["3.12"]
    assert [cell for cell in push if cell["os"] != "macos-latest"] == [cell for cell in whole if cell["os"] != "macos-latest"]


def test_a_newer_push_ends_the_older_run_and_nothing_ends_the_nightly() -> None:
    concurrency = _workflow_steps("test.yml")[0]["concurrency"]
    for event, ends in {"push": True, "pull_request": True, "schedule": False, "workflow_dispatch": False}.items():
        assert _in_workflow(concurrency["cancel-in-progress"], event) is ends, event
        name = concurrency["group"]
        assert _in_workflow(name[name.index("${{") :], event) == ("refs/heads/main" if ends else "7"), event


def _workflow_steps(name: str) -> tuple[dict, list[dict]]:
    """The parsed workflow ``name`` and every step of every job in it."""
    workflow = yaml.safe_load((REPOSITORY_ROOT / ".github" / "workflows" / name).read_text(encoding="utf-8"))
    return workflow, [step for job in workflow["jobs"].values() for step in job["steps"]]


def _string_prefix(node: ast.expr) -> tuple[str, bool] | None:
    """The text of a string literal or f-string up to its first substitution,
    and whether the whole of it is known."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value, True
    if isinstance(node, ast.JoinedStr):
        prefix = ""
        for part in node.values:
            if not (isinstance(part, ast.Constant) and isinstance(part.value, str)):
                return prefix, False
            prefix += part.value
        return prefix, True
    return None


def _web_paths_the_tests_name() -> list[tuple[str, bool]]:
    """Each path of the web app's checkout a test names (``web_file()``, the
    ``theirs`` of ``assert_shared_file()``, the script of ``rendered_by_web()``
    and ``exported_by_web_script()``),
    as its known leading text and whether that is the whole path."""
    named: list[tuple[str, bool]] = []
    for test_file in sorted((REPOSITORY_ROOT / "tests").glob("*.py")):
        for call in ast.walk(ast.parse(test_file.read_text(encoding="utf-8"))):
            if not (isinstance(call, ast.Call) and isinstance(call.func, ast.Name)):
                continue
            keywords = {keyword.arg: keyword.value for keyword in call.keywords}
            argument: ast.expr | None = None
            if call.func.id in {"web_file", "rendered_by_web", "exported_by_web_script"} and call.args:
                argument = call.args[0]
            elif call.func.id == "assert_shared_file":
                repository = keywords.get("repository")
                if repository is None or (isinstance(repository, ast.Constant) and repository.value == "cellucid"):
                    argument = call.args[1] if len(call.args) > 1 else keywords.get("theirs")
            text = None if argument is None else _string_prefix(argument)
            if text is not None:
                named.append(text)
    return named


def _sparse_pattern_holds(pattern: str, path: str, *, whole: bool) -> bool:
    """Whether the no-cone sparse-checkout ``pattern`` (``*`` within one name) holds ``path``,
    or, where only the start of the path is known, could hold a file under it."""
    pattern = pattern.removeprefix("/")
    if pattern.endswith("/"):
        return path.startswith(pattern) or (not whole and pattern.startswith(path))
    expression = "[^/]*".join(re.escape(part) for part in pattern.split("*"))
    if re.fullmatch(expression, path):
        return True
    return not whole and pattern.startswith(path)


def test_ci_checks_out_every_sibling_the_tests_compare_with() -> None:
    """The cross-repository tests (tests/_web_root.py) skip only where a
    sibling is not checked out; CI checks out each one beside this repository,
    at ``main``, names it and requires it, so there they always run (a test
    reading a sibling that is not checked out would fail every job)."""
    from _web_root import _SIBLINGS

    job = _workflow_steps("test.yml")[0]["jobs"]["test"]
    steps = job["steps"]
    assert job["env"]["CELLUCID_REQUIRE_SIBLINGS"] == "1"
    checkouts = {
        step["with"]["repository"]: step["with"]
        for step in steps
        if str(step.get("uses", "")).startswith("actions/checkout@") and "repository" in step.get("with", {})
    }
    for repository, (variable, _) in _SIBLINGS.items():
        checkout = checkouts[f"theislab/{repository}"]
        assert checkout["ref"] == "main", repository
        assert job["env"][variable] == f"${{{{ github.workspace }}}}/{checkout['path']}", variable
    assert any(str(step.get("uses", "")).startswith("actions/setup-node@") for step in steps)



@pytest.mark.parametrize("name", ["test.yml", "pypi-publish.yml"])
def test_each_workflow_that_runs_the_tests_checks_out_what_they_read_of_the_web_app(name: str) -> None:
    jobs = _workflow_steps(name)[0]["jobs"].values()
    (steps,) = [job["steps"] for job in jobs if any("python -m pytest" in str(step.get("run")) for step in job["steps"])]
    checkout, _ = [step["with"] for step in steps if step.get("with", {}).get("repository") == "theislab/cellucid"]
    assert checkout["sparse-checkout-cone-mode"] is False
    sparse = checkout["sparse-checkout"].split()
    named = _web_paths_the_tests_name()
    assert len(named) > 10, "the tests name paths of the web app"
    left_out = [
        prefix for prefix, whole in named if not any(_sparse_pattern_holds(pattern, prefix, whole=whole) for pattern in sparse)
    ]
    assert left_out == [], "paths the tests read of the web app that its sparse checkout leaves out"


@pytest.mark.parametrize("name", ["test.yml", "pypi-publish.yml", "docs-check.yml"])
def test_every_checkout_is_asked_once_more_where_no_connection_came_about(name: str) -> None:
    """Git has no limit for a connection that never comes about: the first
    try's own limit ends it, and the step after it asks for the same."""
    asked = 0
    for job in _workflow_steps(name)[0]["jobs"].values():
        steps = [step for step in job.get("steps", []) if str(step.get("uses", "")).startswith("actions/checkout@")]
        for first, again in zip(steps[::2], steps[1::2], strict=True):
            assert first["continue-on-error"] is True and first["timeout-minutes"] <= 5, first["name"]
            assert again["if"] == f"steps.{first['id']}.outcome == 'failure'", first["name"]
            assert (again["uses"], again.get("with")) == (first["uses"], first.get("with")), first["name"]
            assert "continue-on-error" not in again, first["name"]
            asked += 1
    assert asked > 0


def test_ci_asks_r_in_one_cell_and_requires_it_there() -> None:
    """The tests that ask cellucid-r (tests/_r_package.py) run in one cell of
    the matrix, which installs R, pkgload and cellucid-r's imports from its
    checkout before the suite runs, and requires R there (a missing R fails
    instead of skipping)."""
    workflow, _ = _workflow_steps("test.yml")
    job = workflow["jobs"]["test"]
    for event in ("push", "schedule"):
        with_r = [cell for cell in _matrix_cells("test.yml", "test", event) if cell.get("r") is True]
        assert with_r == [{"os": "ubuntu-latest", "python": "3.13", "r": True}], event
    assert job["env"]["CELLUCID_REQUIRE_R"] == "${{ matrix.r && '1' || '' }}"
    steps = job["steps"]
    at = {str(step.get("uses", step.get("run", ""))).split("@")[0]: index for index, step in enumerate(steps)}
    setup, dependencies = steps[at["r-lib/actions/setup-r"]], steps[at["r-lib/actions/setup-r-dependencies"]]
    assert setup["if"] == dependencies["if"] == "matrix.r"
    checkout = next(index for index, step in enumerate(steps) if step.get("with", {}).get("repository") == "theislab/cellucid-r")
    suite = next(index for index, step in enumerate(steps) if str(step.get("run", "")).startswith("python -m pytest"))
    assert checkout < at["r-lib/actions/setup-r"] < at["r-lib/actions/setup-r-dependencies"] < suite
    assert dependencies["with"]["working-directory"] == steps[checkout]["with"]["path"]
    assert dependencies["with"]["dependencies"] == '"hard"'
    assert "any::pkgload" in dependencies["with"]["extra-packages"].split()


def test_the_release_validator_accepts_only_the_tag_of_this_version() -> None:
    pyproject = (REPOSITORY_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    version_match = re.search(
        r'(?m)^version = "([^"]+)"\s+# CELLUCID_VERSION$',
        pyproject,
    )
    assert version_match is not None
    version = version_match.group(1)

    validator = REPOSITORY_ROOT / "scripts" / "validate_release.py"
    valid = subprocess.run(
        [sys.executable, str(validator), "--tag", f"v{version}"],
        cwd=REPOSITORY_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    assert valid.returncode == 0, valid.stderr
    wrong = subprocess.run(
        [sys.executable, str(validator), "--tag", "v999.999.999"],
        cwd=REPOSITORY_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    assert wrong.returncode != 0
    assert f"must equal v{version}" in wrong.stderr


def test_pypi_release_requires_gated_artifacts_and_trusted_identity() -> None:
    workflow = (REPOSITORY_ROOT / ".github/workflows/pypi-publish.yml").read_text(encoding="utf-8")
    # One trigger: a published GitHub Release. A tag push publishes nothing.
    assert "\non:\n  release:\n    types: [published]\n\npermissions:" in workflow
    assert "push:" not in workflow
    assert "tags:" not in workflow
    assert "workflow_dispatch" not in workflow
    assert "github.ref_name" not in workflow
    assert '--release-event "${GITHUB_EVENT_PATH}"' in workflow
    assert '[[ "${GITHUB_REF}" == "refs/tags/${RELEASE_TAG}" ]]' in workflow
    assert "PYPI_API_TOKEN" not in workflow
    assert "password:" not in workflow
    assert "id-token: write" in workflow
    assert "name: pypi" in workflow
    assert "release-provenance:" in workflow
    assert workflow.count("needs: release-provenance") == 2
    assert workflow.count("fetch-depth: 0") == 1
    assert "refs/heads/main:refs/remotes/origin/main" in workflow
    assert (
        'git merge-base --is-ancestor \\\n            "${GITHUB_SHA}" "refs/remotes/origin/main"'
    ) in workflow
    assert '[[ "$(git rev-parse HEAD)" == "${GITHUB_SHA}" ]]' in workflow
    assert "needs: [quality-gates, artifact-gates]" in workflow
    assert '--tag "${RELEASE_TAG}" \\' in workflow
    assert "--verify-local-tags" in workflow
    assert "python -m pytest" in workflow
    assert "python scripts/normalize_sdist.py dist" in workflow
    assert "python scripts/validate_release.py --sdist dist" in workflow
    assert "python -m twine check --strict dist/*" in workflow
    assert "os: [ubuntu-latest, macos-latest, windows-latest]" in workflow
    assert "artifact: [wheel, sdist]" in workflow


def test_no_workflow_reacts_to_a_tag_push() -> None:
    for path in sorted((REPOSITORY_ROOT / ".github/workflows").glob("*.yml")):
        workflow = path.read_text(encoding="utf-8")
        assert "tags:" not in workflow, path.name


def test_event_callback_failure_propagates_to_the_http_boundary() -> None:
    viewer_id = "exact-callback"
    viewer_token = "exact-callback-token"

    failure = RuntimeError("callback failed")

    def fail(_event: dict[str, object]) -> None:
        raise failure

    register_event_callback(viewer_id, viewer_token, fail)
    try:
        with pytest.raises(RuntimeError) as raised:
            route_event(viewer_id, viewer_token, {"type": "selection"})
        assert raised.value is failure
    finally:
        unregister_event_callback(viewer_id, viewer_token)


def test_hook_registry_delivers_each_event_once_and_propagates_failure() -> None:
    hooks = HookRegistry()
    deliveries: list[dict[str, object]] = []
    hooks.register("message", deliveries.append)
    hooks.trigger("message", {"value": 7})
    assert deliveries == [{"event": "message", "value": 7}]

    failure = RuntimeError("hook failed")

    def fail(_event: dict[str, object]) -> None:
        raise failure

    hooks.register("selection", fail)
    with pytest.raises(RuntimeError) as raised:
        hooks.trigger("selection", {"cells": [1]})
    assert raised.value is failure

    # ``ready`` comes once per page load, usually before a notebook's later
    # cell registers for it: a ready callback registered after it is called
    # at once with it (and its failure reaches the registering call); no other
    # event, and no ``message`` callback, is replayed.
    hooks.trigger("ready", {"n_cells": 3, "n_obs": 3, "dimensions": 2})
    readies: list[dict[str, object]] = []
    hooks.register("ready", readies.append)
    assert readies == [{"n_cells": 3, "n_obs": 3, "dimensions": 2}]
    late: list[dict[str, object]] = []
    hooks.register("selection", late.append)
    hooks.register("message", late.append)
    assert late == []
    with pytest.raises(RuntimeError) as raised:
        hooks.register("ready", fail)
    assert raised.value is failure
    assert hooks.unregister("ready", fail)
    hooks.trigger("ready", {"n_cells": 3, "n_obs": 3, "dimensions": 3})
    assert [event["dimensions"] for event in readies] == [2, 3]


def test_hook_events_are_the_protocol_events_and_a_misspelt_one_is_refused() -> None:
    # Every event the viewer sends a notebook takes a hook, except an agent
    # app's own (delivered to its port) and an action's file (written where its
    # save_to says), plus the catch-all ``message``:
    # cellucid-r's cellucid_on() pins the same names to the same fixture
    # (test-viewer-protocol.R). A misspelt event, if taken, would never fire.
    protocol = json.loads((Path(__file__).parent / "fixtures" / "viewer_protocol.json").read_text(encoding="utf-8"))
    events = {*protocol["events"], *protocol["binaryEvents"]}
    assert set(HOOK_EVENTS) == {event for event in events if not event.startswith("agent_") and event != "action_file"} | {"message"}

    hooks = HookRegistry()
    for call in (
        lambda: hooks.register("selections", print),
        lambda: hooks.on("selections"),
        lambda: hooks.unregister("selections", print),
        lambda: hooks.clear("selections"),
        lambda: hooks.register("agent_result", print),
    ):
        with refused("argument-event"):
            call()
    viewer = object.__new__(AnnDataViewer)
    for event in ("selections", "message"):
        with refused("argument-event"):
            viewer.wait_for_event(event, timeout=0)


def test_send_message_after_stop_is_an_explicit_error() -> None:
    # Before the viewer connects a command waits for it; after the viewer
    # stopped there is nothing left to wait for.
    viewer = object.__new__(AnnDataViewer)
    viewer._message_routing_registered = False
    with refused("viewer-stopped"):
        viewer.send_message({"type": "ping", "requestId": "request-1"})


def test_starting_a_running_server_is_an_explicit_error() -> None:
    server = object.__new__(AnnDataServer)
    server._running = True
    with refused("viewer-running"):
        server.start()


@pytest.mark.parametrize(
    ("path_kind", "code"),
    [("wrong-file-extension", "argument-file-format"), ("incomplete-zarr-directory", "argument-folder-format")],
)
def test_anndata_file_loader_rejects_undeclared_formats_before_reader_dispatch(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    path_kind: str,
    code: str,
) -> None:
    import anndata

    calls: list[str] = []

    def forbidden_h5ad(*_args, **_kwargs):
        calls.append("h5ad")
        raise AssertionError("read_h5ad must not run")

    def forbidden_zarr(*_args, **_kwargs):
        calls.append("zarr")
        raise AssertionError("read_zarr must not run")

    monkeypatch.setattr(anndata, "read_h5ad", forbidden_h5ad)
    monkeypatch.setattr(anndata, "read_zarr", forbidden_zarr)

    if path_kind == "wrong-file-extension":
        path = tmp_path / "dataset.bin"
        path.write_bytes(b"not h5ad")
    else:
        path = tmp_path / "dataset.zarr"
        path.mkdir()
        (path / ".zattrs").write_text("{}", encoding="utf-8")

    with refused(code):
        AnnDataServer(
            path,
            quiet=True,
            serve_web_ui=False,
            dataset_name="Exact loader",
            dataset_id="exact-loader",
        )
    assert calls == []
