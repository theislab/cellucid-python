"""The suite's workers hold their share of the CPUs from their first line.

``conftest.py`` gives each pytest-xdist worker its share of the CPUs for the
numerical libraries' thread pools. A plugin can import numba and start its
threads before the suite's own code runs in a worker, and numba then refuses
any later change of ``NUMBA_NUM_THREADS``: the next function it compiles
fails. So the share is set by the process that starts the workers, before it
starts them. This runs a small suite under the real ``conftest.py`` with such
a plugin, in a process of its own.
"""

from __future__ import annotations

import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from cellucid._scratch import usable_cpu_count

TESTS = Path(__file__).resolve().parent

pytest.importorskip("numba")
pytest.importorskip("xdist")


def test_a_worker_whose_plugin_started_numba_first_compiles_at_its_share(tmp_path: Path) -> None:
    if usable_cpu_count() < 2:
        pytest.skip("one CPU: a worker's share is every CPU, the count numba starts with")
    # The plugin starts numba's threads as it is imported, in the controller and in each worker.
    (tmp_path / "numba_first.py").write_text(
        textwrap.dedent(
            """
            import numba

            @numba.njit(parallel=True)
            def _total(n):
                total = 0
                for i in numba.prange(n):
                    total += i
                return total

            _total(10)
            """
        )
    )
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
    (tmp_path / "test_compiles.py").write_text(
        textwrap.dedent(
            """
            import os

            import numba


            def test_numba_compiles_at_the_share():
                @numba.njit
                def plus_one(x):
                    return x + 1

                assert plus_one(1) == 2
                assert numba.config.NUMBA_NUM_THREADS == int(os.environ["NUMBA_NUM_THREADS"])
            """
        )
    )
    environment = {
        name: value
        for name, value in os.environ.items()
        if not name.endswith(("_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")) and not name.startswith("PYTEST_")
    }
    environment["PYTHONPATH"] = os.pathsep.join(filter(None, [str(tmp_path), environment.get("PYTHONPATH")]))
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-n", "2", "-p", "numba_first", "-p", "no:cacheprovider", "-q", "test_compiles.py"],
        cwd=tmp_path, env=environment, capture_output=True, text=True, timeout=600,
    )
    assert run.returncode == 0, run.stdout[-3000:] + run.stderr[-2000:]
