"""On CI a test's failure is in the log while the tests after it still run, and is no longer than elsewhere.

A job that is cancelled leaves what its log held by then. This runs a small
suite under the real ``conftest.py`` in a process of its own, whose second test
goes on only once the first one's failure was read from its output. The first
one compares two long values, of which pytest shows on CI the whole difference.
"""

from __future__ import annotations

import subprocess
import sys
import threading
from pathlib import Path

import pytest
from _mcp_client import PATIENCE
from _small_suite import small_suite


@pytest.mark.parametrize("workers", ["0", "1"])
def test_a_failure_is_written_before_the_next_test_ends(tmp_path: Path, workers: str) -> None:
    env = small_suite(
        tmp_path,
        test_two="""
        import time
        from pathlib import Path

        def test_that_fails():
            print("said by the test")
            assert ["heard", "until then", *(f"item {n}." for n in range(5000))] == [], "and what to do"

        def test_that_waits():
            while not Path(__file__).with_name("read").exists():
                time.sleep(0.01)
        """,
    )
    run = subprocess.Popen(
        [sys.executable, "-m", "pytest", "-n", workers, "test_two.py"],
        cwd=tmp_path, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8", errors="replace",
    )
    assert run.stdout is not None
    late = threading.Timer(PATIENCE, run.kill)
    late.start()
    lines: list[str] = []
    for line in run.stdout:
        lines.append(line)
        text = "".join(lines)
        if "until then" in text and "said by the test" in text:
            (tmp_path / "read").touch()
    late.cancel()
    assert run.wait(PATIENCE) == 1, "".join(lines)
    assert "1 failed, 1 passed" in lines[-1]
    assert "and what to do" in text
    # One from the middle of the list: its short form shows both ends of it.
    assert "item 2500." not in text, text
