"""A small suite under this suite's own ``conftest.py``, run by a pytest of its own: for the tests of what conftest.py does."""

from __future__ import annotations

import os
import textwrap
from pathlib import Path

TESTS = Path(__file__).resolve().parent


def small_suite(folder: Path, **files: str) -> dict[str, str]:
    """Write the test files (``test_two="..."``) into ``folder``; the environment of a hosted machine to run them in."""
    # Its own configuration file: the run's root, and where it looks for files and conftests, is this folder alone.
    (folder / "pytest.ini").write_text("[pytest]\n")
    (folder / "conftest.py").write_text(
        textwrap.dedent(
            f"""
            import sys
            sys.path.insert(0, {str(TESTS)!r})
            _path = {str(TESTS / "conftest.py")!r}
            exec(compile(open(_path, encoding="utf-8").read(), _path, "exec"))
            """
        )
    )
    for name, content in files.items():
        (folder / f"{name}.py").write_text(textwrap.dedent(content))
    env = {name: value for name, value in os.environ.items() if not name.startswith("PYTEST_")}
    env.update(CI="true", PYTHONPATH=os.pathsep.join([str(TESTS.parent / "src"), env.get("PYTHONPATH", "")]))
    env.pop("PYTHONUNBUFFERED", None)
    return env
