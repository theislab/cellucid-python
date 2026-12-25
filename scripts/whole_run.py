"""Whether GitHub has tested a commit whole: what a release asks before it tests the commit again.

``python scripts/whole_run.py COMMIT``, in a workflow. A commit is tested whole when both hold:

- a run of "Python package" (``test.yml``) of exactly this commit is green, and it is a night's or one started by hand. A
  push leaves out two of the three Pythons on macOS, so its green run is not enough. Nor is one in which a test failed and
  passed when it ran again alone: before a release the first failure is seen. The run's last job says that there was none;
- a run of "Docs Check" (``docs-check.yml``) of exactly this commit is green, a push's or one started by hand.

A pull request's run counts for neither: it tests the commit merged with ``main``, not the commit.

It says what it found, and writes ``whole=true`` or ``whole=false`` for the steps after it (``GITHUB_OUTPUT``). Where GitHub
does not answer, or answers something else, the commit counts as not tested: the release then runs the tests itself.
"""

from __future__ import annotations

import json
import os
import sys
import urllib.request
from typing import Any

# The workflows that test a commit, each with the events whose run holds all of its cells and the commit as it is.
WHOLE = {
    "test.yml": ("schedule", "workflow_dispatch"),
    "docs-check.yml": ("push", "workflow_dispatch"),
}
# Where a failed test runs again alone (`tests/_second_tries.py`), and its run stays green when it passes.
SAYS_WHAT_FAILED_FIRST = ("test.yml",)


def _ask(question: str) -> Any:
    """What GitHub says of this repository's workflows, runs and what they left."""
    api, repository = os.environ["GITHUB_API_URL"], os.environ["GITHUB_REPOSITORY"]
    request = urllib.request.Request(
        f"{api}/repos/{repository}/actions/{question}",
        headers={"Accept": "application/vnd.github+json"},
    )
    if token := os.environ.get("GH_TOKEN"):
        request.add_header("Authorization", f"Bearer {token}")
    with urllib.request.urlopen(request, timeout=60) as answer:
        return json.load(answer)


def green_run(workflow: str, commit: str) -> str | None:
    """The address of a green, whole run of ``workflow`` on ``commit``, or None."""
    for run in _ask(f"workflows/{workflow}/runs?head_sha={commit}&status=success&per_page=100")["workflow_runs"]:
        if run["head_sha"] == commit and run["conclusion"] == "success" and run["event"] in WHOLE[workflow]:
            if workflow not in SAYS_WHAT_FAILED_FIRST or _passed_at_once(run["id"]):
                return str(run["html_url"])
            print(f"{workflow}: green, but not known to have passed at the first try: {run['html_url']}")
    return None


def _passed_at_once(run: int) -> bool:
    """Whether the last job of ``run`` has left its record of the tests, and no word of one that failed first."""
    left = {artifact["name"] for artifact in _ask(f"runs/{run}/artifacts?per_page=100")["artifacts"]}
    return "whole-run-tests" in left and "unstable-tests" not in left


def main() -> None:
    (commit,) = sys.argv[1:]
    whole = True
    for workflow in WHOLE:
        try:
            run = green_run(workflow, commit)
            said = f"green and whole: {run}" if run else "no green, whole run of this commit"
        except (OSError, ValueError, KeyError, TypeError) as error:
            run, said = None, f"GitHub did not say ({type(error).__name__}: {error})"
        print(f"{workflow}: {said}")
        whole = whole and run is not None
    print("Nothing is tested again." if whole else "The release runs the tests itself.")
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as output:
        output.write(f"whole={'true' if whole else 'false'}\n")


if __name__ == "__main__":
    main()
