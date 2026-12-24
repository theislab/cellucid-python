"""On CI a test's failure is in the log while the tests after it still run.

A job that is cancelled leaves what its log held by then. This runs a small
suite under the real ``conftest.py`` in a process of its own, whose second test
goes on only once the first one's failure was read from its output.
"""

from __future__ import annotations

import os
import subprocess
import sys
import textwrap
import threading
from pathlib import Path

import pytest
from _mcp_client import PATIENCE

TESTS = Path(__file__).resolve().parent


@pytest.mark.parametrize("workers", ["0", "1"])
def test_a_failure_is_written_before_the_next_test_ends(tmp_path: Path, workers: str) -> None:
    # Its own configuration file: the run's root, and where it looks for files and conftests, is this folder alone.
    (tmp_path / "pytest.ini").write_text("[pytest]\n")
    (tmp_path / "conftest.py").write_text(
        textwrap.dedent(
            f"""
            import sys
            sys.path.insert(0, {str(TESTS)!r})
            _path = {str(TESTS / "conftest.py")!r}
            exec(compile(open(_path, encoding="utf-8").read(), _path, "exec"))
            """
        )
    )
    (tmp_path / "test_two.py").write_text(
        textwrap.dedent(
            """
            import time
            from pathlib import Path

            def test_that_fails():
                print("said by the test")
                assert ["heard", "until then"] == []

            def test_that_waits():
                while not Path(__file__).with_name("read").exists():
                    time.sleep(0.01)
            """
        )
    )
    env = {name: value for name, value in os.environ.items() if not name.startswith("PYTEST_")}
    env.update(CI="true", PYTHONPATH=os.pathsep.join([str(TESTS.parent / "src"), env.get("PYTHONPATH", "")]))
    env.pop("PYTHONUNBUFFERED", None)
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
