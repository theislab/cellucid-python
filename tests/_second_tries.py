"""A test that failed on a hosted machine runs again alone, and is red only if it fails every time.

A push runs some three thousand tests on small shared machines, and a red part
must mean that something is broken. So a run whose tests failed runs those
again, alone, in one new process, up to twice. One that passes then is
**unstable**: the part stays green, and the test is named with its first error
in the summary of the run on GitHub. One that never passes is red.

The workflow asks for it (``CELLUCID_SECOND_TRIES=1``, the web app's switch),
never a guess from ``CI``: everywhere else the first failure is red, because
there it can be looked into at once. Nothing but a failed test is tried again.
A process that ended amid a test, by a crash or by the suite's time limit, a
file that could not be collected, and a run that ended in any other way are red
at once, whatever else failed.

Each run leaves a record in ``test-results/second-tries``, in the format of the
web app's own (``cellucid/scripts/lib/second-tries.mjs``). Its script joins
them in the workflow's last job, and ``cellucid/scripts/list-unstable-tests.py``
reads them over the newest runs.
"""

from __future__ import annotations

import json
import os
import platform
import subprocess
import sys
import tempfile
from collections.abc import Generator
from pathlib import Path

import pytest

SWITCH = "CELLUCID_SECOND_TRIES"
#: What the workflow calls this part of the run.
PART = "CELLUCID_CI_PART"
RECORDS = Path("test-results", "second-tries")
#: How often a test runs before it is red.
TRIES = 3
SYSTEMS = {"Linux": "Linux", "Darwin": "macOS", "Windows": "Windows"}


class Outcomes:
    """What became of each test of a run, and whether anything else went wrong in it."""

    def __init__(self) -> None:
        self.ran: set[str] = set()
        self.passed: set[str] = set()
        #: The first error of each failed test, in short, and the line the test begins at. And of each file that could
        #: not be collected, which has no line.
        self.failed: dict[str, tuple[str, int | None]] = {}
        #: Why the run is red whatever its tests do when they run again; None where only tests failed.
        self.broken: str | None = None

    def pytest_runtest_logreport(self, report: pytest.TestReport) -> None:
        self.ran.add(report.nodeid)
        if report.failed:
            self.failed.setdefault(report.nodeid, (in_short(report), (report.location[1] or 0) + 1))
        elif report.when == "call" and report.passed:
            self.passed.add(report.nodeid)

    @pytest.hookimpl(optionalhook=True)
    def pytest_testnodedown(self, error: object) -> None:
        if error:
            self.broken = self.broken or f"a process of the suite ended amid its work ({error})"

    @pytest.hookimpl(optionalhook=True)
    def pytest_handlecrashitem(self, crashitem: str) -> None:
        self.broken = f"the process that ran {crashitem} ended amid it"

    def pytest_collectreport(self, report: pytest.CollectReport) -> None:
        if report.failed:
            self.failed.setdefault(report.nodeid, (in_short(report), None))
            self.broken = self.broken or f"{report.nodeid} could not be collected"

    def ended(self, status: int) -> None:
        """How the run ended: with failed tests alone (1), else it is no matter of a test."""
        if status not in (pytest.ExitCode.OK, pytest.ExitCode.TESTS_FAILED):
            self.broken = self.broken or f"pytest ended with {int(status)}"


class SecondTries(Outcomes):
    """The plugin of the whole suite's run, where the switch is on."""

    def __init__(self, config: pytest.Config) -> None:
        super().__init__()
        self._config = config

    @pytest.hookimpl(wrapper=True, tryfirst=True)
    def pytest_sessionfinish(self, session: pytest.Session, exitstatus: int) -> Generator[None, None, None]:
        # Around every other plugin's: the summary of the first run is written, and its processes have ended.
        yield
        if self.failed and self._config.option.maxfail:
            self.broken = self.broken or "it was to end at a failure (--maxfail), so not every test ran"
        self.ended(session.exitstatus)
        waiting = sorted(self.failed)
        tries = 1
        tried = dict.fromkeys(waiting, tries)
        while waiting and self.broken is None and tries < TRIES:
            tries += 1
            tried.update(dict.fromkeys(waiting, tries))
            self._say(f"run {tries} of the {len(waiting)} that failed, alone")
            again = run_again(waiting, self._config.rootpath)
            self._say("")  # what a process that ended wrote last may be half a line
            self.broken = again.broken
            waiting = [test for test in waiting if test not in again.passed or test in again.failed]
        self._write(waiting, tried)
        for test in self.failed:
            self._say(f"{'red, it passed in no run' if test in waiting else 'unstable, it passed alone'}: {test}")
        if self.broken:
            self._say(f"nothing more runs again, and the run is red: {self.broken}")
        elif self.failed and not waiting:
            session.exitstatus = pytest.ExitCode.OK

    def _say(self, text: str) -> None:
        reporter = self._config.pluginmanager.get_plugin("terminalreporter")
        if reporter is not None:
            reporter.write_line(f"second tries: {text}" if text else "")
            reporter.flush()

    def _write(self, red: list[str], tried: dict[str, int]) -> None:
        python = f"Python {sys.version_info.major}.{sys.version_info.minor}"
        # As GitHub writes them, which a Linux machine tells apart.
        image = f"{os.environ.get('ImageOS', '')} {os.environ.get('ImageVersion', '')}".strip()  # noqa: SIM112
        record = {
            "kind": "python",
            "system": os.environ.get("RUNNER_OS") or SYSTEMS.get(platform.system(), platform.system()),
            "machine": ", ".join([*([f"image {image}"] if image else []), f"Python {platform.python_version()}"]),
            "part": os.environ.get(PART) or None,
            "ran": [{"engine": python, "files": sorted({file_of(test) for test in self.ran}), "took": {}}],
            "tests": [
                {
                    "outcome": "red" if test in red else "unstable",
                    "file": file_of(test),
                    "line": line,
                    "spec": None,
                    "title": test.partition("::")[2] or "could not be collected",
                    "engine": python,
                    "error": error,
                    "tries": tried[test],
                    "why": self.broken if test in red else None,
                    "evidence": [],
                }
                for test, (error, line) in sorted(self.failed.items())
            ],
        }
        folder = self._config.rootpath / RECORDS
        folder.mkdir(parents=True, exist_ok=True)
        (folder / f"python-{os.getpid()}.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


def file_of(test: str) -> str:
    return test.partition("::")[0]


def in_short(report: pytest.TestReport | pytest.CollectReport) -> str:
    """The first lines of an error that say something, on one line."""
    crash = getattr(report.longrepr, "reprcrash", None)
    lines = (crash.message if crash is not None else report.longreprtext).splitlines()
    # Where pytest wrote a traceback, the error is in the lines it marks.
    marked = [line[1:] for line in lines if line.startswith("E ")]
    said = " | ".join([line.strip() for line in marked or lines if line.strip()][:4])
    return said if len(said) <= 300 else f"{said[:299]}…"


def run_again(tests: list[str], root: Path) -> Outcomes:
    """``tests``, by their node ids, in one new process and nothing else in it."""
    outcomes = Outcomes()
    with tempfile.TemporaryDirectory(prefix="cellucid-second-tries-") as folder:
        # In files: Windows takes no command line as long as many names are.
        asked, told = Path(folder, "tests.json"), Path(folder, "outcomes.json")
        asked.write_text(json.dumps(tests), encoding="utf-8")
        code = f"import sys; sys.path.append({str(Path(__file__).parent)!r}); import _second_tries; _second_tries.main(*sys.argv[1:])"
        ended = subprocess.run([sys.executable, "-c", code, str(asked), str(told)], cwd=root, stdin=subprocess.DEVNULL)
        if not told.exists():
            outcomes.broken = f"the process that ran them again ended amid a test ({ended.returncode})"
            return outcomes
        found = json.loads(told.read_text(encoding="utf-8"))
    outcomes.ran, outcomes.passed = set(found["ran"]), set(found["passed"])
    outcomes.failed = dict.fromkeys(found["failed"], ("", 0))
    outcomes.broken = found["broken"]
    return outcomes


def main(asked: str, told: str) -> None:
    """The new process: the tests of the file ``asked``, and what became of them in the file ``told``."""
    outcomes = Outcomes()
    tests = json.loads(Path(asked).read_text(encoding="utf-8"))
    options = ["-n", "0", "-o", "faulthandler_exit_on_timeout=true"]
    outcomes.ended(pytest.main([*options, *tests], plugins=[outcomes]))
    found = {"ran": sorted(outcomes.ran), "passed": sorted(outcomes.passed), "failed": sorted(outcomes.failed), "broken": outcomes.broken}
    Path(told).write_text(json.dumps(found), encoding="utf-8")
