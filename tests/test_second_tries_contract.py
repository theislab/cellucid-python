"""On a hosted machine a failed test runs again alone, and nothing but a failed test does.

Each case is a small suite under the real ``conftest.py``, run as the workflow
runs this one, in processes of its own: what the run ends with, what it says,
and the record it leaves for the summary on GitHub.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
from _mcp_client import PATIENCE
from _small_suite import small_suite
from _web_root import sibling_file

ONCE = """
from pathlib import Path

def times():
    with open(Path(__file__).with_name("times"), "a") as file:
        file.write("again ")
    return Path(__file__).with_name("times").read_text().count("again")
"""
FAILS_ONCE = """
def test_fails_once(tmp_path):
    assert times() > 1, "the machine stumbled"
"""
FAILS_ALWAYS = """
def test_fails_always():
    assert 1 + 1 == 3, "it is broken"
"""
CRASHES = """
import os

def test_ends_its_process():
    os._exit(3)
"""
CRASHES_LATER = """
import os

def test_ends_its_process_the_second_time():
    assert times() > 1, "first it only fails"
    os._exit(3)
"""
STANDS_STILL = """
import threading

def test_stands_still():
    threading.Event().wait()
"""
SKIPS_LATER = """
import pytest

def test_is_left_out_the_second_time():
    if times() > 1:
        pytest.skip("no answer")
    assert False, "no answer"
"""
PASSES = """
def test_passes():
    pass
"""


def run_suite(folder: Path, switch: str | None = "1", *options: str, **files: str) -> tuple[int, str, dict[str, object] | None]:
    """The exit code, the output, and the one record of a run of ``files``."""
    env = small_suite(folder, **files)
    env.update({"RUNNER_OS": "Windows", "CELLUCID_CI_PART": "windows-latest / Python 3.11"})
    env.pop("CELLUCID_SECOND_TRIES", None)
    if switch is not None:
        env["CELLUCID_SECOND_TRIES"] = switch
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-n", "2", "-o", "faulthandler_exit_on_timeout=true", *options], cwd=folder, env=env,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8", errors="replace", timeout=PATIENCE,
    )
    records = list(folder.glob("test-results/second-tries/*.json"))
    assert len(records) == (switch == "1"), run.stdout
    return run.returncode, run.stdout, json.loads(records[0].read_text(encoding="utf-8")) if records else None


def _ends_what_stands_still(config: pytest.Config) -> bool:
    """Whether the installed pytest has the option CI ends such a test by: an older one passes over it with a warning."""
    try:
        config.getini("faulthandler_exit_on_timeout")
    except ValueError:
        return False
    return True


def times_of(folder: Path) -> int:
    return (folder / "times").read_text().count("again")


def outcomes(record: dict[str, object] | None) -> dict[str, tuple[str, int]]:
    assert record is not None
    return {test["title"]: (test["outcome"], test["tries"]) for test in record["tests"]}


def test_a_test_that_passes_alone_keeps_the_run_green_and_is_named(tmp_path: Path) -> None:
    ended, said, record = run_suite(tmp_path, test_a=ONCE + FAILS_ONCE, test_b=PASSES)
    assert ended == 0, said
    assert "second tries: unstable, it passed alone: test_a.py::test_fails_once" in said
    assert outcomes(record) == {"test_fails_once": ("unstable", 2)}
    assert record["ran"][0]["files"] == ["test_a.py", "test_b.py"]
    # The record is one the web app's scripts read, which make the run's summary of it on GitHub.
    script = sibling_file("cellucid", "scripts/report-second-tries.mjs").as_uri()
    lib = sibling_file("cellucid", "scripts/lib/second-tries.mjs").as_uri()
    code = f"""
        import {{ joinedRecord, summaryOf }} from {json.dumps(script)};
        import {{ readRecords }} from {json.dumps(lib)};
        const records = readRecords({json.dumps(str(tmp_path / "test-results" / "second-tries"))});
        console.log(JSON.stringify({{ joined: joinedRecord(records), summary: summaryOf(records) }}));
    """
    read = subprocess.run(["node", "--input-type=module", "-e", code], capture_output=True, encoding="utf-8", timeout=PATIENCE)
    assert read.returncode == 0, read.stderr
    found = json.loads(read.stdout)
    where = f"Python {sys.version_info.major}.{sys.version_info.minor}, Windows"
    assert found["joined"]["ran"] == {where: ["test_a.py", "test_b.py"]}
    assert [(test["outcome"], test["file"], test["title"], test["met"]) for test in found["joined"]["tests"]] == [
        ("unstable", "test_a.py", "test_fails_once", [{"part": "windows-latest / Python 3.11", "where": where, "tries": 2}])
    ]
    for word in ("Unstable tests: 1", "the machine stumbled", "windows-latest / Python 3.11"):
        assert word in found["summary"], found["summary"]


def test_a_test_that_never_passes_is_red_whatever_the_others_do(tmp_path: Path) -> None:
    ended, said, record = run_suite(tmp_path, test_a=ONCE + FAILS_ONCE, test_b=FAILS_ALWAYS, test_c=PASSES)
    assert ended == 1, said
    assert outcomes(record) == {"test_fails_once": ("unstable", 2), "test_fails_always": ("red", 3)}
    assert "second tries: red, it passed in no run: test_b.py::test_fails_always" in said


@pytest.mark.parametrize(
    ("files", "options", "why", "title"),
    [
        ({"test_b": CRASHES}, (), "the process that ran test_b.py::test_ends_its_process ended amid it", "test_ends_its_process"),
        ({"test_b": STANDS_STILL}, ("-o", "faulthandler_timeout=5"), "ended amid it", "test_stands_still"),
        ({"test_b": "import no_such_module"}, (), "test_b.py could not be collected", "could not be collected"),
        ({}, ("--maxfail", "1"), "not every test ran", None),
    ],
    ids=["a process that ended", "the time limit", "a file that is not collected", "a run that ends early"],
)
def test_what_is_no_failed_test_is_red_at_once(
    tmp_path: Path, pytestconfig: pytest.Config, files: dict[str, str], options: tuple[str, ...], why: str, title: str | None
) -> None:
    if STANDS_STILL in files.values() and not _ends_what_stands_still(pytestconfig):
        pytest.skip("this pytest ends no test that stands still: it does not know faulthandler_exit_on_timeout")
    ended, said, record = run_suite(tmp_path, "1", *options, test_a=ONCE + FAILS_ONCE, **files)
    assert ended != 0, said
    assert why in said.partition("second tries: nothing more runs again, and the run is red: ")[2], said
    named = outcomes(record)
    assert {outcome for outcome, _ in named.values()} == {"red"}
    # The run's summary names what ended it, too: the crashed test, or the file.
    assert named.keys() >= {title} - {None}, record
    # The test beside it, which would pass now, does not run again.
    assert times_of(tmp_path) == 1


def test_a_second_try_that_ends_its_process_or_passes_nothing_is_red(tmp_path: Path) -> None:
    for name, file, why in (("crash", CRASHES_LATER, "ended amid a test (3)"), ("skip", SKIPS_LATER, "passed in no run")):
        folder = tmp_path / name
        folder.mkdir()
        ended, said, record = run_suite(folder, test_a=ONCE + file)
        assert ended == 1, said
        assert why in said, said
        assert {outcome for outcome, _ in outcomes(record).values()} == {"red"}


def test_without_the_switch_the_first_failure_is_red(tmp_path: Path) -> None:
    ended, said, _ = run_suite(tmp_path, None, test_a=ONCE + FAILS_ONCE)
    assert ended == 1, said
    assert "second tries" not in said
    assert times_of(tmp_path) == 1
