"""Configuration every test in this suite runs under."""

from __future__ import annotations

import os
import sys
from collections.abc import Generator, Iterator

import _no_names  # noqa: F401 - no test is told the name of an address
import _second_tries
import pytest

# The suite draws (scanpy's plotting functions) and shows nothing. Without a
# backend named, matplotlib takes the platform's window toolkit (Tk on
# Windows), whose start fails where it is not set up; Agg draws without one,
# here and in every process a test starts.
os.environ["MPLBACKEND"] = "Agg"
if "matplotlib" in sys.modules:  # imported by a plugin before this file
    sys.modules["matplotlib"].use("Agg")

# The thread pools of the numerical libraries the suite and its child
# processes (the readers of the round trip, R) start, each sized by its
# variable when it first runs.
_THREAD_POOL_VARIABLES = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NUMBA_NUM_THREADS",
)


# What the suite holds in memory: this process and the libraries' files every
# worker maps, and each worker in its largest tests (the scanpy ones), which the
# workers can reach together. Where a Slurm job or a container may use less, the
# kernel kills a worker that passes it, and pytest-xdist reports its test as
# crashed; with room for the workers and none for the files, every worker waits
# for its libraries to be read again and the run does not end. The measurements:
# developer docs 38, "What the test runners hold".
_SUITE_MEMORY = 1.0 * 2**30
_WORKER_MEMORY = 0.6 * 2**30
#: The line that says the memory, not the CPUs, set the number of workers.
_MEMORY_LINE = pytest.StashKey[str]()


def pytest_xdist_auto_num_workers(config: pytest.Config) -> int:
    """How many processes ``-n auto`` runs the suite in (pytest-xdist): one
    for each CPU this process may use (``usable_cpu_count``: its affinity
    mask, a cgroup's quota), where pytest-xdist would count every core of the
    machine, of which a Slurm job or a container holds a part; fewer where the
    memory it may use (``usable_memory_bytes``) holds fewer, and none, with a
    usage error, where it cannot hold one.

    A run that names each of its tests (every argument ``file::test``) runs
    in this process (0): starting the workers, each importing the package and
    its dependencies, would take longer than the tests it names."""
    from cellucid._scratch import usable_cpu_count, usable_memory_bytes

    if config.args and all("::" in argument for argument in config.args):
        return 0
    cpus, memory = usable_cpu_count(), usable_memory_bytes()
    fitting = int((memory - _SUITE_MEMORY) // _WORKER_MEMORY)
    if fitting < 1:
        raise pytest.UsageError(
            f"not enough memory: the suite needs {(_SUITE_MEMORY + _WORKER_MEMORY) / 2**30:.1f} GB to run in one "
            f"process beside this one, and this process may use {memory / 2**30:.1f} GB"
        )
    if fitting < cpus:
        config.stash[_MEMORY_LINE] = (
            f"memory: {memory / 2**30:.1f} GB allows {fitting} workers at once, of {cpus} CPUs"
        )
    return min(cpus, fitting)


def pytest_report_header(config: pytest.Config) -> str | None:
    """The line of :func:`pytest_xdist_auto_num_workers`, where memory set the workers."""
    return config.stash.get(_MEMORY_LINE, None)


def pytest_configure(config: pytest.Config) -> None:
    """On CI, write each failure at once (:class:`_FailuresAtOnce`), and where
    the workflow asks for it, run a failed test again (``_second_tries.py``).
    And give each pytest-xdist worker its share of the CPUs for its thread
    pools.

    Every library sizes its pool by the CPUs it sees, so each of n workers
    would start one thread per CPU: n times as many threads as CPUs, each test
    that computes waiting on the others'. The process that starts the workers
    sets the variables to each one's share (the CPUs over the workers, at
    least 1) before it starts them, so every library of a worker, and every
    process its tests start, sees the share from the worker's first line: a
    plugin may import a library and start its pool before this suite's code
    runs in the worker, and numba refuses a ``NUMBA_NUM_THREADS`` that changes
    once its threads run. A run without workers keeps every CPU."""
    if os.environ.get("PYTEST_XDIST_WORKER") is not None:
        return
    if os.environ.get("CI"):
        config.pluginmanager.register(_FailuresAtOnce(config))
    # Taken out of the environment: no worker, and no pytest a test starts, runs anything again.
    asked = os.environ.pop(_second_tries.SWITCH, "")
    if asked not in ("", "1"):
        raise pytest.UsageError(f'{_second_tries.SWITCH} is "1" or unset, not "{asked}"')
    if asked:
        config.pluginmanager.register(_second_tries.SecondTries(config))
    workers = len(getattr(config.option, "tx", None) or ())
    if workers == 0:
        return
    from cellucid._scratch import usable_cpu_count

    share = str(max(1, usable_cpu_count() // workers))
    for variable in _THREAD_POOL_VARIABLES:
        os.environ[variable] = share


@pytest.hookimpl(wrapper=True)
def pytest_assertrepr_compare() -> Generator[None, list[list[str]], list[list[str]]]:
    """Explain two unequal values within ``truncation_limit_lines`` and
    ``truncation_limit_chars`` (``pyproject.toml``) on CI as well.

    There pytest leaves its limits out and compares the two whole, in a time
    that grows with the cube of their lines: with two files of a few ten KB a
    test reaches its time limit, and its worker ends without a word of what
    was unequal. ``-vv`` asks for the whole of it, here as there."""
    with pytest.MonkeyPatch.context() as patch:
        for variable in ("CI", "BUILD_NUMBER"):  # what pytest knows CI by
            patch.delenv(variable, raising=False)
        return (yield)


class _FailuresAtOnce:
    """Write why a test failed as soon as it has, and hold no line back.

    pytest writes it after the last test, and a pipe holds the last lines of
    the process that writes into it: of a CI job that is cancelled, the log
    would show neither."""

    def __init__(self, config: pytest.Config) -> None:
        self._config = config

    @pytest.hookimpl(trylast=True)
    def pytest_runtest_logreport(self, report: pytest.TestReport) -> None:
        reporter = self._config.pluginmanager.get_plugin("terminalreporter")
        if reporter is None:
            return
        if report.failed:
            reporter.ensure_newline()
            reporter.write_sep("_", f"{report.nodeid} ({report.when})", red=True)
            for title, text in [("", report.longreprtext), *report.sections]:
                if title:
                    reporter.write_sep("-", title)
                reporter.write_line(text.rstrip("\n"))
        reporter.flush()


@pytest.fixture(autouse=True, scope="session")
def _mudata_keeps_modality_columns_in_the_modality() -> Iterator[None]:
    """Hold every MuData the suite builds or reads to one behavior.

    The ``mudata`` extra admits mudata 0.3 and 0.4, and pip installs 0.3 on
    Python 3.11 (mudata 0.4 needs Python 3.12). mudata 0.4 keeps each
    modality's obs and var columns in the modality. mudata 0.3, unless told
    otherwise, copies them into the global obs and var whenever a MuData is
    built or read, and warns ``FutureWarning`` each time that this is about to
    change. Setting ``pull_on_update=False``, the switch mudata 0.3 names in
    that warning, gives 0.3 the 0.4 behavior, so a read-back is compared with
    one expectation and checked for warnings on every supported mudata.
    mudata 0.4 has that behavior only, and no ``set_options``.
    """
    try:
        import mudata
    except ImportError:
        yield
        return
    set_options = getattr(mudata, "set_options", None)
    if set_options is None:
        yield
        return
    with set_options(pull_on_update=False):
        yield


@pytest.fixture(autouse=True)
def _a_scratch_folder_is_removed_with_nothing_mapped(monkeypatch: pytest.MonkeyPatch) -> Iterator[None]:
    """Fail any test in which a served store removes its scratch folder while
    a file in it is still memory-mapped, and refuse to remove one such file.

    Windows removes no mapped file, so there the folder would stay behind;
    other systems remove it without complaint. Checked when the folder is
    removed (a store's close swallows its closers' errors, so it is recorded
    and asserted after the test), it fails on every system where Windows would.
    A file removed on its own is refused as Windows refuses it, so it stays
    where it is and keeps its space on the disk.
    """
    import errno
    import shutil
    from pathlib import Path

    from _mapped_files import mapped_files

    from cellucid._scratch import SCRATCH_PREFIX

    remove = shutil.rmtree
    unlink = Path.unlink
    still_mapped: list[Path] = []

    def checked(path, *args, **kwargs):  # type: ignore[no-untyped-def]
        if Path(path).name.startswith(SCRATCH_PREFIX):
            still_mapped.extend(mapped_files(Path(path)))
        return remove(path, *args, **kwargs)

    def refused_while_mapped(path: Path, *args, **kwargs):  # type: ignore[no-untyped-def]
        if path.parent.name.startswith(SCRATCH_PREFIX) and mapped_files(path):
            raise PermissionError(errno.EACCES, "The file is being used by another process", str(path))
        return unlink(path, *args, **kwargs)

    monkeypatch.setattr(shutil, "rmtree", checked)
    monkeypatch.setattr(Path, "unlink", refused_while_mapped)
    yield
    assert still_mapped == [], f"removed while still memory-mapped: {still_mapped}"


@pytest.fixture(autouse=True)
def _a_served_chunk_is_held_until_it_is_made(monkeypatch: pytest.MonkeyPatch) -> None:
    """Hold a request for a served chunk until the chunk is made, however busy
    the machine is: answering "still being made" meanwhile is what the tests of
    that answer ask for, and no other test waits and asks again."""
    from cellucid import _served_store

    monkeypatch.setattr(_served_store, "HELD_SECONDS", 600)


@pytest.fixture(autouse=True, scope="session")
def _viewers_are_published_to_a_folder_of_the_suite(tmp_path_factory: pytest.TempPathFactory) -> Iterator[None]:
    """Publish the suite's viewers to agents (``cellucid mcp``) in a folder of
    its own, never in the user's agents folder: an agent app on this
    computer must not find a test's viewer."""
    import os

    folder = tmp_path_factory.mktemp("agents")
    previous = os.environ.get("CELLUCID_AGENTS_DIR")
    os.environ["CELLUCID_AGENTS_DIR"] = str(folder)
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop("CELLUCID_AGENTS_DIR", None)
        else:
            os.environ["CELLUCID_AGENTS_DIR"] = previous
