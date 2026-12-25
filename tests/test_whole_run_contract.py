"""A release tests its commit again unless GitHub has tested exactly that commit whole (``scripts/whole_run.py``)."""

from __future__ import annotations

import importlib.util
import json
import os
import re
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, urlsplit

import pytest
from _web_site import LocalServer
from test_python_current_contract import _matrix_cells, _workflow_steps

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "whole_run.py"
COMMIT, OTHER = "a" * 40, "b" * 40
DOCS = [("push", COMMIT, "success")]


AT_ONCE = ("second-tries-0", "whole-run-tests")


def _asked(tmp_path: Path, runs: dict[str, Any], left: tuple[str, ...] = AT_ONCE) -> tuple[str, str]:
    """What the script writes for the steps after it, and says, where GitHub has ``runs``: for each workflow its runs as
    ``(event, commit, conclusion)``, a status to answer with, or text that is no answer. Each run of the tests has ``left``
    these artifacts."""

    class GitHub(BaseHTTPRequestHandler):
        def do_GET(self) -> None:
            address = urlsplit(self.path)
            if address.path == "/repos/theislab/cellucid-python/actions/runs/7/artifacts":
                self.answer(200, json.dumps({"artifacts": [{"name": name} for name in left]}))
                return
            kept = runs[address.path.removeprefix("/repos/theislab/cellucid-python/actions/workflows/").removesuffix("/runs")]
            assert parse_qs(address.query)["head_sha"] == [COMMIT]
            status, body = 200, kept
            if isinstance(kept, int):
                status, body = kept, ""
            elif isinstance(kept, list):
                body = json.dumps({"workflow_runs": [
                    {"id": 7, "event": event, "head_sha": commit, "conclusion": conclusion, "html_url": f"https://github.com/{event}"}
                    for event, commit, conclusion in kept
                ]})
            self.answer(status, body)

        def answer(self, status: int, body: str) -> None:
            self.send_response(status)
            self.end_headers()
            self.wfile.write(body.encode())

        def log_message(self, *_: Any) -> None:
            pass

    with LocalServer(("127.0.0.1", 0), GitHub) as server:
        threading.Thread(target=server.serve_forever, daemon=True).start()
        output = tmp_path / "output"
        output.write_text("before=1\n")
        environment = {
            **os.environ, "GITHUB_API_URL": f"http://127.0.0.1:{server.server_port}", "GITHUB_REPOSITORY": "theislab/cellucid-python",
            "GITHUB_OUTPUT": str(output), "GH_TOKEN": "a-token", "no_proxy": "*",
        }
        answer = subprocess.run([sys.executable, str(SCRIPT), COMMIT], env=environment, capture_output=True, text=True, check=False)
        server.shutdown()
    assert answer.returncode == 0, answer.stderr
    first, written = output.read_text().splitlines()
    assert first == "before=1"
    return written, answer.stdout


@pytest.mark.parametrize("event", ["schedule", "workflow_dispatch"])
def test_a_green_whole_run_of_the_commit_is_enough(tmp_path: Path, event: str) -> None:
    written, said = _asked(tmp_path, {"test.yml": [("push", COMMIT, "success"), (event, COMMIT, "success")], "docs-check.yml": DOCS})
    assert written == "whole=true"
    assert f"https://github.com/{event}" in said


@pytest.mark.parametrize(
    "runs",
    [
        {"test.yml": [], "docs-check.yml": DOCS},
        {"test.yml": [("push", COMMIT, "success")], "docs-check.yml": DOCS},
        {"test.yml": [("pull_request", COMMIT, "success")], "docs-check.yml": DOCS},
        {"test.yml": [("schedule", COMMIT, "failure")], "docs-check.yml": DOCS},
        {"test.yml": [("schedule", COMMIT, "cancelled")], "docs-check.yml": DOCS},
        {"test.yml": [("schedule", OTHER, "success")], "docs-check.yml": DOCS},
        {"test.yml": [("schedule", COMMIT, "success")], "docs-check.yml": []},
        {"test.yml": [("schedule", COMMIT, "success")], "docs-check.yml": [("pull_request", COMMIT, "success")]},
        {"test.yml": 503, "docs-check.yml": DOCS},
        {"test.yml": "<html>", "docs-check.yml": DOCS},
        {"test.yml": "{}", "docs-check.yml": DOCS},
    ],
    ids=["no run", "a push alone", "a pull request", "red", "cancelled", "another commit", "no docs", "a pull request's docs", "no answer", "no JSON", "another answer"],
)
def test_without_one_the_release_tests_the_commit_itself(tmp_path: Path, runs: dict[str, Any]) -> None:
    written, said = _asked(tmp_path, runs)
    assert written == "whole=false"
    assert "The release runs the tests itself." in said


@pytest.mark.parametrize("left", [(*AT_ONCE, "unstable-tests"), ("second-tries-0",)], ids=["a test failed first", "no word of it"])
def test_a_green_run_with_a_test_that_failed_first_is_not_enough(tmp_path: Path, left: tuple[str, ...]) -> None:
    written, said = _asked(tmp_path, {"test.yml": [("schedule", COMMIT, "success")], "docs-check.yml": DOCS}, left)
    assert written == "whole=false"
    assert "not known to have passed at the first try: https://github.com/schedule" in said


def test_the_events_it_counts_are_those_whose_run_holds_every_cell_and_the_commit_itself() -> None:
    spec = importlib.util.spec_from_file_location("whole_run", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    WHOLE = module.WHOLE
    # PyYAML reads the key `on` as true.
    events = {name: list(_workflow_steps(name)[0][True]) for name in WHOLE}
    cells = {event: _matrix_cells("test.yml", "test", event) for event in events["test.yml"]}
    most = max(map(len, cells.values()))
    # GitHub checks out a pull request's commit merged with main.
    merged = {"pull_request"}
    assert {event for event, held in cells.items() if len(held) == most} - merged == set(WHOLE["test.yml"])
    # Docs Check has no matrix: each of its runs is whole.
    assert set(events["docs-check.yml"]) - merged == set(WHOLE["docs-check.yml"])
    assert all("strategy" not in job for job in _workflow_steps("docs-check.yml")[0]["jobs"].values())


def test_the_release_skips_only_what_the_whole_run_has_tested() -> None:
    jobs = _workflow_steps("pypi-publish.yml")[0]["jobs"]

    def asked(name: str) -> list[dict[str, Any]]:
        """The job's steps but a checkout's second try, which only a first one that failed asks for: where that is skipped, so is this."""
        return [step for step in jobs[name]["steps"] if not re.fullmatch(r"steps\.\S+\.outcome == 'failure'", step.get("if", ""))]

    checkout, look, *rest = asked("quality-gates")
    assert "if" not in checkout and "if" not in look
    assert look["run"] == 'python3 scripts/whole_run.py "${GITHUB_SHA}"'
    assert jobs["quality-gates"]["permissions"] == {"actions": "read", "contents": "read"}
    assert rest and all(step["if"] == f"steps.{look['id']}.outputs.whole != 'true'" for step in rest)
    # The run it relies on names what failed first by the artifacts the script asks for, and the release tries nothing again.
    named = {step["with"]["name"]: step.get("if") for step in _workflow_steps("test.yml")[0]["jobs"]["unstable-tests"]["steps"] if "upload-artifact" in step.get("uses", "")}
    assert named == {"whole-run-tests": None, "unstable-tests": "steps.joined.outputs.unstable != '0'"}
    assert "CELLUCID_SECOND_TRIES" not in json.dumps(jobs)
    # The files are built, installed and tried in every release, and nothing is published without both.
    for name in ("release-provenance", "build", "artifact-gates", "publish"):
        assert "if" not in jobs[name] and not any("if" in step for step in asked(name)), name
    assert jobs["publish"]["needs"] == ["quality-gates", "artifact-gates"]
    # The run it relies on lints and types what the release would.
    tested = [str(step.get("run", "")).strip() for step in _workflow_steps("test.yml")[1]]
    (gates,) = [step["run"].splitlines() for step in rest if "ruff" in step.get("run", "")]
    assert set(gates) <= set(tested)
