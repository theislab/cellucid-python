# Testing and CI

This page documents how to test `cellucid-python` locally and what CI currently enforces.

---

## What tests exist

Tests live under:
- `cellucid-python/tests/`

The suite covers input-format classification and serving every registry
format (`test_input_formats.py`, `test_serve_input_formats.py`), the
Cellucid-ready AnnData and MuData writers, exact scientific value and identity
contracts, HTTP routes and server lifecycle, the viewer channel
(`test_viewer_channel_contract.py`) and Jupyter messaging, session files,
the history and the apply (`test_sessions.py`, against the golden history in
`tests/fixtures/history_golden/` that the web app and cellucid-r read too;
`test_session_layout.py`, the chunk layout the web app's writer makes: parts
shared, cyclic, expanding past what a page holds, unreferenced or renamed,
steps and values in many pieces, chunks stored as they are, parameters naming
lazy arrays;
`test_history_words.py`, the methods text and pseudocode rules the golden
branches do not reach, string for string with cellucid-r;
`test_history_model.py`, the generated model against
`history_model.schema.json`), what is written read back
(`test_anndata_round_trip.py`: the cases of the shared table
`fixtures/anndata_round_trip.json` this package drives, `cellucid`'s apply of
each entry of a golden session and `prepare()` of each input, written as
`.h5ad`, Zarr v2 and v3 and `.h5mu`, and read by anndata, mudata, zarr-python
and scanpy; {ref}`what every writer guarantees <anndata-round-trip>`), the unseen page of `cellucid mcp --headless` and `cellucid replay` (`test_hidden_page.py`: a real Chrome, Edge or
Chromium with the web app's checkout, skipped on a computer without a browser; where a person's results folder
must hold their files and nothing else, that browser keeps each file's unfinished name too (`_KEEPS_UNFINISHED`), as Chrome
on Windows can; `test_agent_viewer.py`: what a call waits for, and what is said of a file that could not be written;
`test_agent_files.py`: which paths are allowed, and that a result is written whole and takes no other's place),
the local MCP server (`test_mcp.py`: the
shared `mcp_tools.json`, `local_agents.json` and `find_tools.json`, the agent
messages of the viewer channel, a viewer's publication (nothing written until
`cellucid mcp` turned agent access on) and loopback endpoint and its refusals,
and `cellucid mcp` over stdio against a fake page: initialize, lists, calls,
errors, cancellation, elicitation, a list that never changes, a viewer
stopping), the protocol itself (`test_mcp_wire.py`: the conversation Python and R
answer alike, a message of many megabytes, a call given up, what a library prints
meanwhile, and which modules a start may load), the AI apps' plugin, the Claude Desktop extension and the setup page
(`test_agent_apps.py`: each is what `scripts/generate_agent_apps.py` writes and
starts this package, and the skill names tools that exist), the user's files (`test_user_filespace.py`: a viewer started with
its defaults in a Python whose home folder is empty leaves nothing there),
vector fields, cache and path confinement, documentation, cross-platform repository
paths, and release artifacts. `CELLUCID_ROUND_TRIP_TIER` (`core`, `full`, the
default, or `heavy`) chooses which round-trip cases run; `pytest -m core` runs
the core case. The MuData tests need `mudata`, and the round-trip tests
`scanpy`, which the `dev` extra brings with it (the MuData tests are skipped
without mudata). On Python 3.11 pip
installs mudata 0.3 (mudata 0.4 needs Python 3.12); `tests/conftest.py` sets its
`pull_on_update=False`, so every MuData the suite builds or reads keeps each
modality's columns in the modality, as mudata 0.4 does.
`test_minimum_python_grammar.py` parses every Python file with the grammar of
the oldest Python `requires-python` admits, including the f-strings only Python
3.12 accepts. Changes to a public contract require a focused regression test at
the owning boundary.

Some tests compare with the web app or run its readers. Every file this
package shares with the web app is compared byte for byte with the web
repository's file, its home (`assert_shared_file()` in `tests/_web_root.py`):
the action catalog, `mcp_tools.json`, the history model schema, the input
formats, the viewer protocol, the data-mapping, subsampling and latent-outlier
conformance fixtures, the category colors, the golden
history, the round-trip fixtures and the older-layout AnnData files. Others
read the session README's and codecs' constants (`test_sessions.py`,
`test_session_layout.py`) and run the web app's AnnData and priority readers
on what `prepare()` writes (`test_prepare_data_and_mudata_contract.py`,
`test_prepare_priority_order_contract.py`). Others compare with cellucid-r's
sources: every public name's R twin, `prepare()`'s arguments, the launch
defaults and the offline texts (`test_r_python_parity_contract.py`), the R
tutorials' calls (`test_round_trip_tutorials_contract.py`), the MuData
cross-writer stores (`test_prepare_data_and_mudata_contract.py`), and
cellucid-r's copy of each file only the two packages share, whose home is
here: the notebook widget's front end, `local_agents.json`, the
transition-drift fixture, the isolation-headers conformance
(`isolation_headers_conformance.json`: which answers of the two servers carry
the cross-origin isolation headers), the MuData cross-writer harness and the
note reasons of `prepare()` and `cellucid_prepare()`
(`src/cellucid/prepare_note_reasons.json`, `inst/` in cellucid-r). Each of
these pairs is one the web repository's `scripts/shared-files.mjs` lists
(`PACKAGE_SHARED_FILES`), which the comparison checks too. No test holds a
digest of a shared file: a difference names the one command that makes every
copy agree, `node scripts/sync-shared-files.mjs` in the web repository, which
writes cellucid-r's copies of these files as well
({ref}`the shared files <shared-files>`).

They find the web app at `CELLUCID_WEB_ROOT` (a checkout or worktree of the
`cellucid` repository) and cellucid-r at `CELLUCID_R_ROOT`, else in the
checkouts beside this repository (`tests/_web_root.py`). A checkout that is
there must hold the file a test reads: one it lacks fails the test, and so does
a named folder that is not a checkout of that repository. Only where a sibling
is not there at all (this repository alone, an sdist, an installed package, a
variable naming a folder that does not exist) are its tests skipped, saying
where they looked, and only when
`CELLUCID_REQUIRE_SIBLINGS` is not `1`: this repository's CI checks out
cellucid-r and the web app's code (each at `main`, after the package is
installed, so the day's pushes of the three repositories have landed) beside
this one, names them with the two variables, installs Node, and sets it, so
there a missing checkout or Node fails.

```bash
CELLUCID_WEB_ROOT=/path/to/cellucid CELLUCID_R_ROOT=/path/to/cellucid-r python -m pytest
```

---

## Running tests locally

From the `cellucid-python/` folder:

```bash
python -m pytest
```

The tests run in a process for each CPU this one may use (pytest-xdist, from
`addopts` in `pyproject.toml`, each worker taking the next test as it ends
one). `tests/conftest.py` counts the CPUs a Slurm job's or a container's
limits allow, where pytest-xdist would count every core of the machine, starts
no more workers than their memory holds (the report's header then says
`memory: 8.0 GB allows 11 workers at once, of 32 CPUs`; with room for none the
run stops and says so; `-n 4` sets a count whatever the memory), and
gives each worker's thread pools (BLAS, OpenMP, numba) its share of them, in
its own process and in the processes its tests start: the process that starts
the workers sets the variables before it starts them, since a plugin may start
numba's threads before the suite's code runs in a worker, and numba refuses a
`NUMBA_NUM_THREADS` that changes after that (`test_worker_thread_share_contract.py`).
The suite and the processes its tests start draw with matplotlib's Agg backend
(`MPLBACKEND`), so a test that plots reaches no window toolkit: left to choose,
matplotlib takes Tk on Windows, whose start can fail on a runner. A run that names each of
its tests (`tests/test_x.py::test_y`) runs in this process, and `-n0` runs any
selection in it, as a debugger needs (`--pdb` does so by itself). A test holds
nothing in a place another worker's test uses at the same time: its files in
`tmp_path`, its ports from the system (port 0), and the one compile of
cellucid-r's checkout behind a lock (`tests/_r_package.py`).

No test waits for ever. What waits for another process gives up after
`PATIENCE` (`tests/_mcp_client.py`) and fails with what it heard until then,
and a test of any kind that still runs after ten minutes has the stack of each
of its threads written (`faulthandler_timeout` in `pyproject.toml`). CI ends it
then, too (`faulthandler_exit_on_timeout`), and the run goes on. On CI
(`CI` is set) `tests/conftest.py` also writes why a test failed as soon as it
has, beside pytest's own report at the end: the log of a job that was cancelled
says it as well. Of two unequal values a failed `assert` shows a hundred lines at
most (`truncation_limit_lines` in `pyproject.toml`), and so it does on CI, where
pytest by itself compares them whole: for two files of a few ten KB that takes
longer than a test may run. `-vv` shows everything.

(python-second-tries)=
**In `test.yml` a failed test runs again.** Its runner sets `CELLUCID_SECOND_TRIES=1`,
and `tests/_second_tries.py` then runs the tests that failed again, alone, in one new
process, up to twice. The part is red if one of them passed in none of its runs. One
that did pass is **unstable**: the part stays green, and the run's last job names the
test with its first error in the summary. Nothing but a failed test is tried again. A
process that ended amid a test, by a crash or by the time limit, a file that could not be
collected, and a run that ended early are red at once, and the failed tests beside them
stay red. Without the variable, on your own computer and in a release, the first failure
is red. An unstable test is a defect that a slow moment shows, so before a push read
`python3 scripts/list-unstable-tests.py --repository cellucid-python` (in `cellucid`),
which lists them over the newest runs.

No test reads a clock. A machine that runs other jobs takes any time for
anything, so a test waits for a thing with `until()` (`tests/_mcp_client.py`),
which has the one patience of the suite, and shows that work is little by
counting it: calls, reads, bytes. Where the code under test measures a time, the
test gives it a clock of its own. `tests/ruff.toml` refuses `time.monotonic()`,
`time.perf_counter()` and `time.time()` in every other file of `tests/`.

No test needs another computer: the web app, its samples and its library come
from the folder beside, served by the test itself. The suite passes with no
network at all. Nor is a test told the name of an address of its own computer:
`tests/_no_names.py` refuses the question, in the tests' process and in each
`cellucid mcp` they start, because on some computers it takes half a minute to
stay unanswered. A test that needs a server of its own takes `LocalServer`
(`tests/_web_site.py`), which does not ask.

After a change, run the core tests first: the tests marked `core` cover each
part of the package once, in about half a minute on an idle machine. The full
run remains the check before a change is done.

```bash
python -m pytest -m core
```

Useful variants:

```bash
python -m pytest -k sessions
python -m pytest -k vector_fields
```

Coverage (if installed):

```bash
python -m pytest --cov=cellucid
```

---

## Linting, formatting, and types

### Ruff

Format the Python files you intentionally changed, then lint the surfaces CI
lints (`src`, `tests` and the scripts of a release):

```bash
python -m ruff format path/to/changed_file.py
python -m ruff check src tests scripts/validate_release.py scripts/normalize_sdist.py scripts/whole_run.py
```

To check an intentionally formatted file without changing it:

```bash
python -m ruff format --check path/to/changed_file.py
```

### mypy

```bash
python -m mypy src/cellucid
```

Note: mypy is configured pragmatically (`ignore_missing_imports = true`).

---

## CI workflows (GitHub Actions)

Workflows live under:
- `cellucid-python/.github/workflows/`

Current workflows:

- `docs-check.yml`: builds Sphinx docs with warnings as errors
  (`sphinx-build -W --keep-going`) on PRs and pushes to `main`
- `test.yml`: installs `.[dev]` (which brings `mudata` and `scanpy`), checks out cellucid-r and
  the web app's code beside this repository, and runs the complete pytest suite
  (the cross-repository tests required, `CELLUCID_REQUIRE_SIBLINGS=1`), Ruff,
  mypy, and distribution checks on Python 3.11–3.14 on Ubuntu, and on 3.11,
  3.12 and 3.14 on macOS and on Windows. A push to `main` asks for one Mac, on
  Python 3.12; a pull request, the nightly (01:37 UTC) and **Actions** →
  **Python package** → **Run workflow** run every job. GitHub gives the
  organization five Macs at once, and the web app, pushed with the packages,
  needs them ([the web app's decision
  record](../../web_app/p_developer_docs/38_decisions_testing_and_hosted_runners/04_build_code_cache_and_tools.md#testing-siblings-one-mac-a-push)).
  A newer push ends the older one's run (`cancelled`, not passed). The Ubuntu
  job on Python 3.13 also
  installs R: the tests that compare with cellucid-r by asking R load its
  checkout (`tests/_r_package.py`, through pkgload), and skip in the other jobs
  and wherever no Rscript has pkgload
- `pypi-publish.yml`: runs when a GitHub Release is published (and on
  nothing else); proves the release and tag provenance, validates source and
  docs, normalizes the source distribution, installs both
  artifacts on all three operating systems, and publishes through trusted
  identity ({doc}`14_release_process`)
- `readthedocs.yml`: triggers the Read the Docs `latest` build via API on a
  push to `main`

---

## Writing new tests (recommended patterns)

General principles:

- Prefer small, synthetic inputs over real datasets (speed + privacy).
- Test behavior and error messages for edge cases (shape mismatch, NaN handling, dtype selection).
- Avoid tests that need a browser, and write none that needs the network.
- Wait with `until()`, count work, and read no clock ("Running tests locally").

Core test categories:

1) The Cellucid-ready AnnData writer (`tests/test_prepare_anndata_contract.py`,
   and `tests/test_prepare_data_and_mudata_contract.py` for `data=` and MuData):
   - every output (`.h5ad`, Zarr v2/v3, `.zarr.zip`, `.h5mu`) reads back exactly with anndata or mudata
   - chunks, codecs, consolidated metadata, and `uns['cellucid']` match the specification; Zarr v3 metadata names only codecs of the v3 specification
   - every refusal happens before anything is written
2) Server routes:
   - health/info endpoints
   - the server answers store routes with exact `Range`/`206`/`HEAD`/`ETag` bytes
3) The viewer channel and notebook event plumbing:
   - the WebSocket upgrade, `Origin` and token checks, `hello`/`welcome`,
     the outbox and binary frames (`tests/_viewer_channel_client.py` is a
     minimal channel client)
   - `_handle_frontend_message` correctly updates `viewer.state`
   - hook registry triggers expected callbacks

---

## Troubleshooting

### Symptom: “Tests pass locally but docs-check fails”

Docs-check installs only the docs extra and builds Sphinx.

Common causes:
- broken MyST syntax (unclosed fences),
- bad `{doc}` links,
- missing files referenced by toctrees.

Fix: run the exact CI command, which treats warnings as errors:

```bash
sphinx-build -W --keep-going -b html docs docs/_build/html
```

### Symptom: “Ruff complains but formatting looks fine”

Run both checks on the files you changed:

```bash
python -m ruff format path/to/changed_file.py
python -m ruff check path/to/changed_file.py
```

Any rule suppression must be narrow and justified in the review description.

## Decisions and why

| Date | Decision | Why | Rules out |
|---|---|---|---|
| by 2026-11-12 | CI checks out every sibling repository the tests compare with, at `main`, names it and requires it (`test_ci_checks_out_every_sibling_the_tests_compare_with`) | A test reading cellucid-r without its checkout failed every job of a run | A comparison that skips in CI |
| 2026-12-25 | On a hosted machine a failed test runs again alone, up to twice, and only a failed test does ({ref}`the rule <python-second-tries>`). A release asks for a run in which no test failed first | One test of 3,185 that had 0.6 s for an answer turned `main` red on a busy Windows machine; the web app's suite has the same rule and the same record | pytest-rerunfailures, which runs a test again beside the others and in the same process, and also tries a crashed one again; a second try in a release |
| by 2026-11-12, 2026-12-21 | One stand-in server for every test that opens a viewer without serving (`tests/_stand_in_server.py`): the real `AnnDataServer` over a three-cell AnnData, its serving replaced, so it has every attribute the viewers read by construction | The server gained `declared_dataset_id`, and three of four hand-written stand-ins lacked it; then a test that read the viewers' source by regex to list what they read | A stand-in written by hand in each test; a check of the stand-in against the viewers' source |
