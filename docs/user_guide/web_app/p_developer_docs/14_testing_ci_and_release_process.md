# Testing, CI, and release process

This page is the reference for **running and writing tests** of the Cellucid
web app: the commands, what CI runs, the rules a contract test and a browser
spec follow, the device every spec runs on, and the checklists before a
change is shared. Why each rule exists (which run showed what, what was
tried, the numbers) is in {doc}`38_decisions_testing_and_hosted_runners/index`.

Cellucid is a high-performance interactive app; many regressions are not caught by “does it run?” checks.
The goal here is to make validation repeatable.

## At a glance

**Audience**
- Contributors: run the suites, write a test that holds on every runner, and follow the manual checklist before opening PRs or sharing builds.
- Maintainers: use the release checklist to avoid “it worked locally” deployments.

**Time**
- An hour to read once; then a page to come back to.

**Prerequisites**
- {doc}`02_local_development_setup`.

---

## Validation contract

- The web app is shipped as static files (no required bundler build).
- `npm run check` type-checks every module of `assets/js` from its JSDoc
  (TypeScript's compiler as a development tool: `checkJs`, nothing emitted,
  about 12 s). It fails on the kinds of diagnostic that mean a defect
  whatever the typing style (an unknown name, a wrong argument count, a
  comparison that can never be true, a `@private` member reached from
  outside, an unused name), on any diagnostic in a folder declared fully
  checked, and on a directive comment that silences the checker. The codes
  and the fully checked folders are listed in `scripts/check-types.mjs`;
  `tests/type-check-contract.test.mjs` runs it inside `npm test`, so CI runs
  it with no step of its own.
- `npm test` runs the complete Node contract suite.
- `npm run test:browser` runs the Playwright browser suite.
- `npm run test:core` runs the core contract tests: for each layer of the
  application, the files that run that layer's modules and say the most for
  their time (under 20 seconds on 32 CPUs of the development server, with at
  least 1 s to spare). It is what to run after a change, while working.
- `npm run test:browser:smoke` runs the smoke specs, one walk from start to
  export (start, open each format, color, filter, select, analyze, undo,
  save, export, an agent's turn), in every engine or the one named
  (`-- --project=chromium`).
- The two short sets only answer first: `npm test` and the full browser
  suite remain the gate. Both are lists in `scripts/test-suites.mjs`, held
  to the tree by `tests/test-suites-contract.test.mjs`; the table "What to
  run when" in the web repository's `CONTRIBUTING.md` (Testing & validation)
  says which to run at each point.
- A browser test that compares a time with a price declares the
  tag `@alone` (`BROWSER_ALONE_TAG` in `scripts/test-suites.mjs`). A time
  taken beside other work measures that work too, so no other run holds it,
  CI's included: `CELLUCID_BROWSER_SET=alone npm run test:browser --
  --project=chromium` runs only those tests, one engine a run, on a machine
  running nothing else, and each says the machine's load beside its numbers
  (`compute-scale.spec.mjs`; the price tests of
  `compute-workflow-counts.spec.mjs` and `compute-workflow-trajectory.spec.mjs`,
  whose walks other runs hold). The maintainers run them as a row of their
  own, apart from every other test. A time is held to its price on any machine
  (`tests/browser/helpers/compute-run-measure.mjs` `timeHeldToPrice`), never to
  a fixed number of seconds; the page's frames are judged only where it draws
  on a GPU, and recorded elsewhere.
  `tests/test-suites-contract.test.mjs` holds each set to Playwright's own
  listing.
- `npm run test:browser:repeat` runs the browser specs a change touches many
  times in every engine; see
  [Browser specs that wait for state, not time](#browser-spec-stability).
- `npm run test:worker-bundle` checks that the community-annotation worker
  (a Cloudflare Worker, not a web worker) bundles (a `wrangler deploy --dry-run`).
- `npm test` also refuses web worker bundles (`assets/workers/`) that are not
  exactly what `node scripts/generate-web-asset-inventory.mjs` builds from the
  sources. The browser suite opens the test server's page at `127.0.0.1`,
  which that server marks as the working tree's
  ({doc}`03_build_run_and_deployment`): it runs its sources, and its workers
  start from theirs. A page a package serves runs the bundles
  (`r-viewer-channel.spec.mjs`, `mcp-local.spec.mjs`);
  `tests/browser/deploy-skew.spec.mjs` opens the app as a deployed site, and
  `CELLUCID_BROWSER_TEST_APP_HOST=deployed.localhost npm run test:browser -- <specs>`
  runs specs that way, every worker started from its bundle (a spec that
  holds a module a worker imports, such as `dataset-load-supersede`, needs
  the sources, and runs from `127.0.0.1`).
- `npm test` refuses in the same way a code fingerprints module
  (`assets/js/data/anndata/transcode/kept-code-fingerprints.js`, which the
  generator writes before the bundles) that is not what the code gives
  (`tests/kept-code-fingerprints-contract.test.mjs`;
  {doc}`09_data_loading_pipeline_and_caching`).
- UI and state changes also require the manual smoke checks below.

`npm test` runs `scripts/run-web-tests.mjs`, which discovers every
`tests/*.test.mjs` file, so a new contract file is picked up by adding it.
It runs one file fewer at once than the CPUs it may use, at least one
(`CELLUCID_TEST_FILES_AT_ONCE` sets another count), and no more than fit in the
memory it may use: a Slurm job's or a container's limit, or the machine's memory,
less what is in use as each file starts. It keeps room for each file by the
memory that file held in the last run, so fewer run at once while large ones
do, and more later; the first time memory is what holds a file back it says so
(`# 8 GB of memory allows 7 test files at once, of up to 31`), and when the
largest file cannot fit alone it names it and starts none
(`CELLUCID_TEST_MEMORY_MB` states the memory instead, as a test of the runner does).
Each file runs as the entry module of a worker thread of the runner's process,
with the network guard and `scripts/test-thread-preload.cjs` preloaded (not
under `node --test`, which starts a second process for each file). A file that
starts a child process, changes the working directory, the environment or a
signal handler, reads the process's resident memory, or needs a failed
allocation to throw, imports
`tests/helpers/process-of-its-own.mjs` (saying why beside it) and runs as the
entry module of a Node process of its own, in a process group of its own, so an
interrupted run (Ctrl-C, a canceled CI job) stops every process it started. In
a thread those fail at once, naming the helper; a `BroadcastChannel` and a Web
Lock stay within the file. A file that fails outside its tests, at import or
after a test has ended, fails, and so does one that ends before node:test has
said its summary; the summary counts it as one failure. A test runs a
synchronous child process with `tests/helpers/sync-child.mjs` `runChild` only,
which stops it at half the stall bound (`scripts/test-stall.mjs`) and names the
command. A file is bounded by its progress, not its duration: it is stopped only
after finishing no test for 5 minutes (`CELLUCID_TEST_STALL_MS` sets another
bound), and then fails naming the last test it finished. The runner starts the
longest files first: each run records each file's time and memory in a table
(`scripts/lib/test-durations.mjs`, `node_modules/.cache/cellucid/test-durations.json`
or the file `CELLUCID_TEST_DURATIONS` names), and the next run starts the files
it has no time for first, then the others longest first. A file whose own tests
outlast the rest of a run is split into sibling files over one shared module,
each running a part of its tests ({doc}`38_decisions_testing_and_hosted_runners/01_contract_suite`).

In CI (the workflow "Web app tests", `cellucid/.github/workflows/test.yml`),
`npm test` runs on Ubuntu, macOS, and Windows on Node 26
(Node.js 26 or newer is required), each job bounded at 45 minutes. Every push and pull request runs the
browser suite in Chromium, Firefox, and WebKit on Ubuntu, plus WebKit on
macOS, in the shards the browser job's matrix lists; every engine on every operating system runs
nightly and on manual dispatch, except WebKit on Windows (Playwright's
Windows WebKit is the WinCairo port, not Safari). A failed browser job
uploads its Playwright screenshots and error context as a workflow artifact.
A further job, `viewers`, runs the Python and R viewer specs against the
packages installed from their checkouts ({ref}`sibling-repositories-and-environment-variables`).

Each browser job runs one shard through `scripts/run-browser-shard-bounded.mjs`,
which refuses a shard whose files need more browser processes than its
runner allows. A test belongs to the spec file whose top-level suite holds
it, not to the file its `test()` call is written in (the control walk's six
files declare theirs through `helpers/control-walk.mjs`), and before each
batch runs the runner lists exactly what it will pass to Playwright and
refuses a selection other than the plan.
`tests/browser-shard-capacity-contract.test.mjs` plans every shard of the
matrix for every engine and runner from one Playwright listing:
`tests/helpers/shard-plan-reporter.mjs` replicates Playwright 1.65.0's
`createTestGroups` and `filterForShard` (a group weighed by its tests not
expected to be skipped), refuses another version, and is compared test for
test with real `--shard` listings of every other shard and the last, which
hold every boundary. The browser job's shard count follows the specs by a rule: it is
the fewest at which every shard of every engine fits its bounded processes on
every runner. Playwright splits a run by test count, so a shard of many small
spec files is what overflows the 48 files a shard holds (six a process). The
contract plans every count from one to a few past the matrix's in the same
listing (`CELLUCID_SHARD_PLAN_TOTALS`) and fails, naming the count and the
workflow lines to change (the matrix's `shard`, the macOS WebKit `include`
rows, the steps' `matrix.shard == '1/<n>'`), when the matrix is not that
count.

**A hang in CI is named.** Every browser run in the workflow passes Playwright's
`--global-timeout`, 5 minutes under its step's `timeout-minutes`: the test that
holds the run is then failed by name with its trace and page, and the failure
upload keeps them. The bounded runner takes the same option for a whole shard
and gives each browser process what is left of it; the files it no longer has
time for are listed as not run. A job's own bound is the sum of its steps'
limits, with 5 minutes for the steps that have none, because a job stopped there
is cancelled and uploads nothing (`browser-workflow-sharding-contract`).

(contract-test-rules)=
### Contract tests that hold on every operating system and runner

The contract suite runs on three operating systems and on runners of very
different speed. A contract test follows these rules; the
failure behind each is in
{ref}`the record <testing-decisions-contract-suite>`.

- **A file path from a module URL** is
  `fileURLToPath(new URL('…', import.meta.url))`, never `.pathname`: on
  Windows that is `/D:/a/…`, which Node opens as `D:\D:\a\…`.
- **Every `.js` of the repository is an ES module** (`package.json` declares
  `"type": "module"`), the token validators in `scripts/` included.
- **A test tells a refusal apart by its `code`**, never by the words of its
  message (`tests/refusal-codes-contract.test.mjs`): a check of the code's own
  contracts throws a `ContractError` (`assets/js/utils/errors.js`) whose `code`
  names the rule broken, the test asserts `{ code }`, and a rule has one code
  wherever it is checked. The words a person reads are checked once, where they
  are written.
- **No test reads a product file's text** to stand in for what it does
  (`tests/source-reads-contract.test.mjs`): assert what a call returns or a page
  draws.
- **An exact power of ten** is parsed from its literal, ``Number(`1e${n}`)``:
  `Math.pow(10, n)` is not exact on every Node version.
- **A test waits for the event it needs**, never a fixed pause: timers and
  message delivery are slower and coarser on Windows than on Linux and
  macOS. Every wait in the suite is one of four kinds:
  - *For delivery or settling* (a message crossing a `MessageChannel` or
    `BroadcastChannel`, a worker's answer, a file written, work the code
    starts on its own): wait for what proves it — an event, a promise the
    code returns, or the state it changes, asked again until it holds
    (`until(condition, what)` in `tests/helpers/until.mjs`). A port delivers in order, so a question
    asked after a message is answered after it: a test that must read the
    receiving side's state once everything sent before has been handled
    sends one and awaits the answer (`pageHandled` in
    `formats-io-contract`, `quiet()` in `notebook-widget-requests-contract`).
  - *A turn after work that is only promise continuations* (fakes, no I/O,
    timers or channels), or after a timer the code set first with an equal
    or shorter delay: Node runs these in a fixed order, so
    `setTimeout(resolve, 0)` is exact there.
  - *A passage of time the test is about* (a debounce, an interval, an idle
    timeout, a token's expiry, a simulated round trip): kept, with its
    assertion bounded only as the product's contract is.
  - *"Nothing happens"*: no event proves an absence, so the test first waits
    for what ends the work that could do it (the answer to a later message,
    the read that settles it, past the product's own delay), then asserts.
- **A test waits for the work, not for a number of turns of the event loop.**
  Crypto, zlib and file work run on other threads, so no count of `setImmediate`
  turns is enough for them. A fake schedule hands the write's own promise back
  (`manualSchedule` in `tests/helpers/memory-history-database.mjs`); a test with
  mocked timers ticks them once the code has set the timer it means to end.
  Virtual time (`tests/helpers/virtual-time.mjs`) counts zlib's thread-pool
  work, so its clock does not move while a chunk is still inflating.
- **A link the test gives a reader is priced as the test means it**, the
  silence its host is allowed included (`responses.timeoutMs`): the page's
  byte cache is waited for that long, so a few milliseconds there let the
  runner's own speed decide what is read again. Price bytes dear on a slow
  link instead.
- **A test whose assertions follow from a plan holds this machine's speed.**
  An opening's plan weighs the speed of the machine besides the link: how
  fast chunks decode (`progressive-open.js` `decodingRate`, over what the
  process decoded last), how long making every cell's order takes
  (`subsample-plan.js` `geneSampleOf`), how fast a kept gene index was read
  and what a gene index pass's work cost. Measured, each follows how busy
  the machine is. Every such rate is read through one module,
  `assets/js/utils/machine.js` (`measureOf`), and held there by a test
  (`holdMachine`). Such a test file imports
  `tests/helpers/machine-at-rest.mjs` for its effect (`MACHINE_AT_REST`):
  decoding held at `DECODE_BYTES_PER_MS_AT_REST` (1 GB/s, fast enough never
  to bind these small stores' plans), the order made in no time worth
  pricing, no kept read and no index pass measured yet. A test of a
  measurement itself leaves it measured
  (`holdMachineAtRest({decodeBytesPerMs: undefined})`) and puts the rest back
  when it ends. The link is not held by that import: those files model
  their links themselves (a clock of their own, a rate set on the meter,
  answers delayed). A test whose host is a function in the test's own
  process, with no time of its own, measures only how busy the machine is,
  and holds the link too (`holdMachineAtRest({link: LINK_AT_REST})`). A byte
  reader whose requests a test holds at a gate takes a clock of its own
  (`createByteReader(source, {clock: virtualTime().now})`): timed, a request
  held for as long as a busy machine takes to open the gate is a slow link's.
  A test file whose readers hold gap bytes between reads imports
  `tests/helpers/readers-at-rest.mjs` for its effect (the fixture openers,
  `compute-reads.mjs` and `anndata-reader-in-process.mjs`, do): the idle
  hold (`SURPLUS_IDLE_MS`) of every reader of its realm given no timers of
  its own runs on timers that never fire (`holdReaderIdle`), so work between
  two reads never lets the bytes go. A test of the hold gives its reader
  timers (`createByteReader(source, {after})`).
- **A test undoes what it set up in reverse order.** `node:test` runs a
  test's `after` hooks first registered first, so a test that fakes
  `fetch` (or `Worker`, `window`, `document`) and then makes a source with
  it would put the real global back before the source is torn down. Such a
  test registers its undoings with `undoLater(t, undo)`
  (`tests/helpers/teardown.mjs`), which runs them last registered first,
  each awaited.
- **No contract test reaches the network.** `npm test` preloads
  `scripts/network-guard-preload.mjs` into every test file's process: a
  request to any host but this machine's loopback (`fetch`, and every TCP
  connection beneath it) is refused before a DNS lookup, written to stderr
  with the stack that asked, and the file that made it fails when its
  process exits, naming each URL -- also when the code caught the refusal
  and retried, or asked after its test had ended. A test fakes every host it
  reads. The one opt-in is for a test whose subject is a real host (none is
  today): `allowRealHost(t, host)` (`tests/helpers/real-network.mjs`) lets
  that host through for that test only. A file run on its own takes the
  guard with `node --import ./scripts/network-guard-preload.mjs --test
  tests/<file>.test.mjs`; with the slow-delivery preload, `NODE_OPTIONS`
  adds to it (`network-guard-contract` checks the guard itself).
- **A contract about cost counts, it does not time.** A threshold on a clock
  is flaky by construction on a shared runner. `blocksRun`
  (`tests/helpers/block-counts.mjs`) counts the blocks of JavaScript a piece of
  work runs, with V8's precise coverage: a count the machine's speed does not
  change, and a loop per item adds a count per item. Code V8 has optimized may
  count fewer blocks than it ran, never more, so a contract bounds a count from
  above with room, and a ratio of two counts takes its divisor first. A contract says how that
  count grows with the input (a thousand times the bytes adds a few blocks per
  chunk; four times the steps, about four times the blocks). A native pass runs
  no block, so what matters of one is counted too: the input lengths native
  functions were given (`community-annotation-worker-cpu-contract`), ranges
  shifted (`kept-parts-contract`), questions asked and the length of the timer
  each set (`formats-io-contract`). A test's own `timeout` is a fence for a hang,
  never a budget.
- **Starting a process is measured, never assumed**: a test of a time bound
  times a short run first and scales from it
  (`tests/web-test-runner-contract.test.mjs`). **A rate is judged only on a
  watchdog tick that came on time** (`scripts/install-linux-engine-libraries.mjs`).
  **A process started in a group of its own** (`detached`) does not hear the
  terminal's Ctrl-C or a canceled job's SIGTERM: whoever started it forwards
  them.

Two runs find a test that breaks these rules before CI does:

- **Slow delivery and coarse timers.**
  `NODE_OPTIONS="--import ./scripts/slow-delivery-preload.mjs" npm test`:
  every port and channel message arrives up to 25 ms late, never before one
  that reached the thread before it on any port, and every timer runs on a
  16 ms tick, in order. A worker's end stays the
  platform's: every message its ports still hold, its standard output
  included, is handed over before its `exit`. A file that sends tens of
  thousands of messages one after another (`computed-store-contract`,
  `compute-methods-contract`, `compute-kernel-examples`,
  `numerics-held-memory-contract`) takes longer
  than the runner's stall bound under the full delay: run it again with
  `SLOW_DELIVERY_MS=2 SLOW_TIMER_TICK_MS=2`.
- **A slow clock.** Run the suite with every measured interval made longer:
  preload a module that replaces `performance.now` by
  `base + (now - base) * N` (that module given to `node --import` before `--test`, N =
  40 and 400). A test that passes at 1 and fails at 40 asserts something the
  machine's speed decides. (A deadline a test measures on the same clock
  expires N times sooner: read the failure before believing it.)

### Running two browser suites at once

The browser suite binds two loopback ports: `4173` for the application and
`4174` for the same tree with permissive CORS. A second run on the same machine
collides, reports the taken address, and stops rather than waiting on it. Move
it instead:

```bash
CELLUCID_BROWSER_TEST_PORT=4183 npm run test:browser
```

`CELLUCID_BROWSER_TEST_SAMPLE_PORT` defaults to `CELLUCID_BROWSER_TEST_PORT + 1`
and can be set separately. The servers and the specs resolve the address from
the same module, so a moved run also fetches its fixtures from the port it was
moved to, and failure artifacts land in `test-results/<port>/<run>/`, where
neither a concurrent run nor the next run in the same slot can delete them; a
run clears what earlier runs left but their failures, in the folders named as
runs and nowhere else (`tests/browser/helpers/run-results.mjs`), which stay until removed by hand. A
failed test also names every notification its pages showed, on screen or gone,
and their console and page errors (`tests/browser/helpers/what-pages-said.mjs`);
a spec that asserts what was said reads the same record (`notificationsShown`,
`notificationsMark`, `whenNotified`), never a recorder of its own. A test whose
pages said that the WebAssembly kernels' warm-up failed fails
(`expectNoFailedWarmUp`): the run it was in went on without it, so nothing
else would show it.

(browser-suite-served-either-way)=
### The browser suite served either way

A host decides whether Cellucid's pages are cross-origin isolated: it sends
the isolation headers on every answer, or none
({ref}`isolation-headers`), and the app runs either way. So the browser
specs run with the application served either way, the same files:

```bash
CELLUCID_BROWSER_TEST_ISOLATED=1 npm run test:browser -- --project=chromium   # under the headers
CELLUCID_BROWSER_TEST_ISOLATED=0 npm run test:browser -- --project=chromium   # without them
npm run test:browser:smoke:other                                              # the smoke specs, the way a plain run is not served
```

- A run that says nothing is served as one constant decides
  (`ISOLATED_BY_DEFAULT` in `scripts/browser-test-ports.mjs`), for the server,
  the config and the specs alike (`tests/browser/helpers/origins.mjs`
  `RUN_ISOLATED`). The full suite is the gate in that way; the smoke specs
  are run the other way before a change is called done, and in CI by the
  job `smoke-served-the-other-way` of `.github/workflows/test.yml` (every
  engine on Linux), beside the `browsers` job that runs every spec.
- The test server (`scripts/serve-browser-tests.mjs`) then adds the three
  headers to every answer of the application port: a file, a part of one, a
  `HEAD`, an error. Never to a page the web asset inventory names in
  `pages_without_isolation_headers`, and never on the CORS port, which
  stands for a dataset host.
- A spec about the headers themselves does not depend on the run. It asks
  for its own browser to be served one way with
  `serveIsolated(context, true|false)` (`tests/browser/helpers/isolation.mjs`),
  which sets a cookie the test server reads; setting it again with the
  other value is the day a host turns the headers on for a browser that has
  already visited (`tests/browser/code-cache.spec.mjs`,
  `tests/browser/cross-origin-isolation.spec.mjs`).
- A fixture that answers for a host of another site answers as that host
  does: a script or image a page loads without CORS carries the
  `Cross-Origin-Resource-Policy: cross-origin` the real host sends, or a
  page under the embedder policy refuses it. Firefox applies the policy to
  an answer a spec fulfils; Chromium and WebKit do not, so only Firefox
  shows a fixture that forgot it.

(sibling-repositories-and-environment-variables)=
### Sibling repositories and environment variables

Several contract tests and specs read the other repositories of the workspace:
a shared fixture, a mirrored catalog, the documentation tree, a starting
view. Each finds its sibling beside this checkout
(`../cellucid-python`, `../cellucid-r`, `../cellucid-datasets`,
`../cellucid-annotation`, `../cellucid-library`) unless an
environment variable names another place (a worktree, a CI checkout
elsewhere):

| Variable | Default | Read by | When the sibling is absent |
|---|---|---|---|
| `CELLUCID_PYTHON_ROOT` | `../cellucid-python` | `scripts/sync-shared-files.mjs`, the generators and `tests/shared-files-contract.test.mjs` (cellucid-python's copy of every shared file, {ref}`shared-files`), `tests/notebook-widget-requests-contract.test.mjs` (the Python widget copy), the Python viewer specs (`viewer-channel`, `viewer-history`, `viewer-round-trip`, `mcp-local`, `notebook-widget-jupyterlab`: the source they run, named by `PYTHONPATH`), `tests/anndata-round-trip-cross-language.test.mjs` (the package that reads the web app's copies) | the copies are named and skipped (`t.diagnostic`); a failure under `CELLUCID_REQUIRE_SIBLINGS=1` |
| `CELLUCID_R_ROOT` | `../cellucid-r` | `scripts/sync-shared-files.mjs`, the generators and `tests/shared-files-contract.test.mjs` (cellucid-r's copy of every shared file), `tests/notebook-widget-requests-contract.test.mjs` (the R widget copy), `tests/browser/notebook-widget-jupyterlab.spec.mjs` (the R package source), `tests/anndata-round-trip-cross-language.test.mjs` (the package that writes and reads the matrix's files), `scripts/efficiency-floor/served.R` | the copies are named and skipped; a failure under `CELLUCID_REQUIRE_SIBLINGS=1` |
| `CELLUCID_ANNOTATION_ROOT` | `../cellucid-annotation` | `scripts/shared-files.mjs` and `tests/shared-files-contract.test.mjs`: the community-annotation contract corpus, whose home is that repository (`tests/fixtures/contract-corpus.json` there; held here as `tests/fixtures/community-annotation-contract-corpus.json`) | the copy is named and skipped; a failure under `CELLUCID_REQUIRE_SIBLINGS=1` |
| `CELLUCID_REQUIRE_SIBLINGS` | unset | `scripts/shared-files.mjs` (`siblingsRequired()`; `absentSibling(present, what)`, which fails where siblings are required and otherwise says the contract may go without; `skipAbsentSibling(t, present, what)`, which then skips the running test; `pythonDocsRoot()`, the documentation tree), and the packages' test helpers: `1` makes a sibling repository (or what a contract reads of it) that is not there a failure where it would be a skip | — (each repository's CI sets it; in this one the Node job) |
| `CELLUCID_DATASETS_ROOT` | `../cellucid-datasets` | `tests/session-preset-control-inventory-contract.test.mjs`: the starting views the sample catalog advertises (`anndata/datasets.json`), read the way the viewer reads them, held to the control inventory, `tests/state-record-added-keys.test.mjs`, and the validation tests that read a dataset folder as the app reads it (`tests/helpers/dataset-folder.mjs`: the folders a test may read are `DATASET_FOLDERS`, which the Node job's sparse checkout holds, compared by `tests/ci-sibling-checkouts-contract.test.mjs`) | skipped when the sibling, or the folder, is not checked out (through `skipAbsentSibling`), a failure under `CELLUCID_REQUIRE_SIBLINGS=1`; a directory named by the variable that is not a `cellucid-datasets` checkout fails |
| `CELLUCID_LIBRARY_ROOT` | `../cellucid-library` | `scripts/check-map-names.mjs`: a file of the library that a map names is looked for there | a name found in no repository is let through, for it may be a file of the library |
| `CELLUCID_PYTHON_DOCS` | `../cellucid-python/docs` | `pythonDocsRoot()` (`scripts/shared-files.mjs`), which `tests/info-tips-contract.test.mjs` (every info tip's link resolves to a heading of these docs), `tests/citation-contract.test.mjs`, `tests/analysis-options-schema-contract.test.mjs`, `tests/action-reference-contract.test.mjs`, `tests/keyboard-shortcut-table-contract.test.mjs`, `tests/category-palette-color-vision-contract.test.mjs`, `tests/seo-head-contract.test.mjs`, `tests/shared-files-contract.test.mjs` and the generators of the action and shortcut reference pages call | the documentation checks skip, saying so; a failure under `CELLUCID_REQUIRE_SIBLINGS=1` |
| `CELLUCID_PYTHON` | none | the Python viewer specs (`viewer-channel`, `viewer-history`, `viewer-round-trip`, `mcp-local`, `notebook-widget-jupyterlab`) through `viewerInterpreter()` (`tests/browser/helpers/viewer-interpreters.mjs`): an interpreter with cellucid's dependencies (JupyterLab and anywidget too for `notebook-widget-jupyterlab`); the package itself comes from `CELLUCID_PYTHON_ROOT`, never an installed copy. `tests/anndata-round-trip-cross-language.test.mjs` uses it, or the workspace's environment, or `python3`, if it has anndata, mudata and zarr | the spec skips; a failure under `CELLUCID_REQUIRE_VIEWERS=1` |
| `CELLUCID_RSCRIPT` | none | `tests/browser/r-viewer-channel.spec.mjs` and `tests/browser/r-viewer-history.spec.mjs`, through `viewerInterpreter()`: an `Rscript` whose library has the package (installed from the checkout in CI) and its dependencies | the spec skips; a failure under `CELLUCID_REQUIRE_VIEWERS=1` |
| `CELLUCID_REQUIRE_VIEWERS` | unset | `tests/browser/helpers/viewer-interpreters.mjs` and `tests/helpers/anndata-copy-python.mjs`: `1` makes an interpreter that is not named, or a Python that cannot run the copy checks, a failure where it would be a skip | — (only the CI job `viewers` sets it) |
| `CELLUCID_R` | none | `tests/browser/notebook-widget-jupyterlab.spec.mjs`, R part: an R with IRkernel, cellucid-r's dependencies and pkgload | that test skips; a failure under `CELLUCID_REQUIRE_VIEWERS=1`, through `viewerInterpreter()` (the `viewers` job names the `R` it installed) |

In CI the Node job names no place: it checks out, beside this one and at their
default branch, only the files of each sibling its contracts read
(`.github/workflows/test.yml`, sparse: the two widget copies; both packages'
copies of every shared file; this site's Markdown pages; the sample
catalog `anndata/datasets.json` with its starting views; and the annotation
repository's contract corpus), and sets
`CELLUCID_REQUIRE_SIBLINGS=1`.
`tests/ci-sibling-checkouts-contract.test.mjs` holds those lists to the list of
shared files (`scripts/shared-files.mjs`), so a new shared file cannot pass on
a whole checkout and fail on every CI job. What a contract reads of a sibling
and does not find is a failure there (`absentSibling()`), never a skip, so a
path left out of a list is a red job. Only the
`tests/anndata-round-trip-cross-language*.test.mjs` files read more (a whole package and a
Python with its dependencies); they run in the `viewers` job, never in the Node
job.

The `viewers` job (`.github/workflows/test.yml`; Ubuntu, Chromium) runs what
needs the real packages. The viewer specs of Python (`viewer-channel`,
`viewer-history`, `viewer-round-trip`, `mcp-local`,
`notebook-widget-jupyterlab`) and of R (`r-viewer-channel`,
`r-viewer-history`) skip on a machine that names no interpreter, so the browser
shards never run them. The job installs cellucid-python (with the `mcp` and
`mudata` extras) and JupyterLab with its kernel from the checkout, installs
cellucid-r from its checkout with every package its `DESCRIPTION` names,
Suggests included (the R objects' packages, anndataR with Rarr, Seurat,
IRkernel), and pkgload, names the interpreters (`CELLUCID_PYTHON`,
`CELLUCID_RSCRIPT`, and `CELLUCID_R` for the R kernel of the notebook widget
spec, whose kernel the spec registers for its own JupyterLab), points
`CELLUCID_PYTHON_ROOT` and `CELLUCID_R_ROOT` at the checkouts inside its
workspace, and sets `CELLUCID_REQUIRE_VIEWERS=1`: a missing interpreter is a
failure there, not a skip. Before its first apt call (the engine libraries,
then R) it keeps apt to the distribution's own sources (`/etc/apt/sources.list`
and `sources.list.d/ubuntu.sources`), as every Linux job that runs apt does:
the engine-library script, setup-r and pak run `apt-get update`, which fails
when any source fails, and the runner image carries third-party sources
nothing here installs from. It runs in four parts side by side, `1/2`, `2/2`,
`files` and `suo`, each with the same setup and a budget of its own. The two
halves run those seven specs, the R half of `notebook-widget-jupyterlab` included, every spec
that opens a sample of the datasets' catalog but Suo at full size: the three
Compute workflow walks (`compute-workflow-counts`, whose
last part reads its copy with scanpy and applies its session with both
packages, `compute-workflow-trajectory` and `compute-workflow-embeddings`),
`compute-first-class-embeddings`, `compute-first-class-clustering` (whose
Pancreas part reads its copy with scanpy, `scripts/check-scanpy-reads-copy.py`),
`compute-first-class-quality` (the quality checks and graph tools on
`compute-quality-first-class.h5ad`, made by
`scripts/generate-quality-fixtures.py`; its Pancreas part reads its copy with
scanpy, `check-scanpy-reads-copy.py --scrublet`), `compute-long-day`,
`obsm-column-fields`, `anndata-in-place`, `compute-gestures`,
`analysis-signature-run` and `compute-quality` (lane B's methods on He, PBMC
and Pancreas). The part `files` runs the contract tests that read the web app's
files with Python and R, and the round-trip matrix's cases across the three
repositories (below), and no browser. The part `suo` runs the tests that open Suo at full size (560,646
cells; a walk of the gestures, doublets of every sample and a save of the whole
compute for many minutes on a runner's few cores): those of `compute-scale`,
`compute-never-blocking`, `compute-clustering-suo`, `compute-workflow-refine`
(workflow 3: the cut, doublets by sample, the save into the folder, scanpy's
plots and both packages' applies) and `analysis-picture`'s pictures of Suo. Each
such test carries the tag `@suo` (`scripts/test-suites.mjs` `SUO_TAG`), and
Suo's opener (`tests/browser/helpers/suo-sample.mjs`) fails a test that opens
Suo without it. The three browser parts run the same spec files, one browser run
each: `suo` with `--grep @suo`, the halves with `--grep-invert @suo` and
Playwright's `--shard`, so every test runs in exactly one part
(`browser-workflow-sharding-contract` reads the workflow as YAML and holds it).
A spec of any of them opens its sample
through `tests/browser/helpers/datasets-host.mjs` `skipWithoutSample`: a skip on
a machine without it (the browser shards have none), a failure where siblings
are required. That failure comes as each test that opens the sample starts,
never while the specs are listed (a listing loads every spec and runs none); a
skip is decided as the file loads, so a skipped test weighs nothing in
Playwright's sharding. This job sets `CELLUCID_REQUIRE_SIBLINGS=1` and
checks the sample catalog of cellucid-datasets (`anndata/`) out whole: the
picker lists the catalog as one unit, and one entry it cannot read leaves it
with no dataset at all. `browser-workflow-sharding-contract` finds the specs that
open a sample by their import and holds this job's list to them, and
`ci-sibling-checkouts-contract` holds its checkout to every entry `datasets.json`
names and every sample of `SAMPLES` (Pancreas, Suo, He, Garcia, the PBMC) with
its session preset. The two
specs whose every test is held to a price or to frames drawn on a GPU (`compute-scale`, `compute-never-blocking`)
are in the list and run none of their tests there. The specs' step takes at most
60 minutes.

After the specs, `packages` runs `tests/anndata-round-trip-cross-language.test.mjs`
and its siblings (`-copies`, `-folders-<k>-of-3`)
with `CELLUCID_ROUND_TRIP_TIER=full`, and `suo` runs
`tests/anndata-round-trip-heavy.test.mjs` with `CELLUCID_ROUND_TRIP_TIER=heavy`,
each at most 45 minutes. The first runs every case of the round-trip matrix that
Python or R writes or reads, what a save into a folder leaves read by both
among them; the second copies Suo's store and saves into it. The matrix's
writers are the web app's copy, its save into a folder, its `.h5ad` of the
highlighted cells, and each package's apply and prepare
({ref}`compute-record-round-trip`).

cellucid-python's own tests that compare with cellucid-r
(`test_r_python_parity_contract.py`, the R tutorials' calls, the server's
preflight) ask R: `tests/_r_package.py` `evaluated_by_r` loads the cellucid-r
checkout with `pkgload::load_all` and evaluates in its namespace (its exports,
`formals()`, its internal values, its request routing). Without an Rscript that
has pkgload they skip; one cell of cellucid-python's test matrix installs R for
them.

(shared-files)=
### Shared files: one home, copies compared byte for byte

What the web app, the Python package and the R package must agree on is one
file with one home and a copy in each repository that reads it. Nothing writes
down a digest of such a file, or a commit of a sibling repository: the copies
are compared, byte for byte, and nobody updates a number.

- **A file the three repositories share has its home in the web repository.**
  `scripts/shared-files.mjs` lists each one, the script that makes it when one
  does, and each copy's place: the action catalog, `mcp-tools.json`, the
  history model, the input formats, the viewer protocol, the category colors,
  the data-mapping, subsampling, latent-outlier and cell-totals conformance fixtures, the
  `gene-sets.gmt`, `obs-columns.csv`, `find-tools.json` and the three golden
  history files (all in `tests/fixtures/`, hyphenated there and underscored in
  the packages; cellucid-r also ships the golden session as its help pages'
  example, `inst/extdata/`), and the nine AnnData files in older layouts
  among `tests/browser/fixtures/` (cellucid-python's
  `tests/fixtures/older_anndata/`).
- **A file only the two packages share has its home in cellucid-python**, and
  cellucid-r holds the copy (`PACKAGE_SHARED_FILES` in
  `scripts/shared-files.mjs` lists each pair): the notebook widget's front end
  (`src/cellucid/jupyter/static/widget.js` and `widget.css`; `inst/widget/` in
  cellucid-r), `tests/fixtures/local_agents.json`,
  `tests/fixtures/isolation_headers_conformance.json` (which answer of a
  package's server carries the isolation headers; both suites run it),
  `tests/fixtures/transition_drift_conformance.json` (written by
  cellucid-python's `scripts/generate_transition_drift_conformance.py`) and
  the MuData cross-writer harness `tests/cross_writer_mudata.py`
  (`tests/testthat/python/` in cellucid-r) and the reason codes of the notes
  `prepare()` and `cellucid_prepare()` say, `src/cellucid/prepare_note_reasons.json`
  (`inst/` in cellucid-r).
- **A file held here whose home is another repository** is listed beside
  them (`HELD_COPIES` in `scripts/shared-files.mjs`): the community-annotation
  contract corpus has its home in cellucid-annotation
  (`tests/fixtures/contract-corpus.json`, written there by
  `python scripts/generate_contract_corpus.py --copy <the web repository's file>`),
  and the web repository holds the copy
  (`tests/fixtures/community-annotation-contract-corpus.json`).
- **Every side compares.** The web suite compares what a generator makes
  with the home it writes, and every copy with its home
  (`tests/shared-files-contract.test.mjs`). Each package's suite compares its
  copy with the home's file through one helper: `assert_shared_file()` in
  cellucid-python's `tests/_web_root.py`, `expect_shared_file()` in
  cellucid-r's `tests/testthat/helper-repository.R`. cellucid-python, as the
  home of the files the two packages share, compares cellucid-r's copies too,
  and holds each pair it compares to `PACKAGE_SHARED_FILES`, so the command
  below writes every copy a comparison can find stale.
- **One command makes them agree.** `node scripts/sync-shared-files.mjs`, run
  in the web repository, makes every home that has a generator and writes
  every copy: the packages' copies of the web repository's files, and
  cellucid-r's copies of the files whose home is cellucid-python, each home as
  it stands there (`--check` writes nothing and names what is stale). A home
  in cellucid-python made by a script there (the transition-drift fixture,
  `scripts/generate_transition_drift_conformance.py`) is made by running that
  script there first; the sync copies the home as it stands. The packages
  then write what they build from the copies:
  `python scripts/generate_actions.py` and
  `python scripts/generate_history_model.py` in cellucid-python,
  `Rscript tools/generate-actions.R` and
  `Rscript tools/generate-history-model.R` in cellucid-r. A comparison that
  fails names the command.
- **Where a sibling is.** `CELLUCID_WEB_ROOT`, `CELLUCID_PYTHON_ROOT`,
  `CELLUCID_R_ROOT` or `CELLUCID_ANNOTATION_ROOT`, else the checkout beside
  this one. Where it is not there
  (an installed package, an sdist, a CRAN check) the comparison is skipped and
  says why. Each repository's CI checks its siblings out at `main` and sets
  `CELLUCID_REQUIRE_SIBLINGS=1`, which makes a missing sibling a failure.

A reference fixture an outside tool made (scanpy, edgeR and limma) is the file
in git, with no digest beside it. What does keep a digest does a job with it:
the SHA-256 test vectors, the downloaded compiler and codec sources and the
module they build, the web asset list the packages cache the app by, the
sample datasets' build records, the content hashes a session file is made of,
the conda recipe's source, and the image digest in a documentation
screenshot's record.

(browser-spec-stability)=
### Browser specs that wait for state, not time

A spec that pauses a fixed time for work it cannot see (a redraw, a read, a
notification, a toggle event) passes where that work is quick and fails where
it is not: a hosted runner draws a frame of software GL in a second, macOS
Firefox in seconds. The browser suite keeps `retries: 0`, because a retry
would hide exactly these failures. A spec follows these rules; the failure
behind each is in {ref}`the record <testing-decisions-waits>`.

- **Wait for the product's own state.** A locator's state
  (`toBeVisible`, `toHaveText`, `toHaveAttribute`), `expect.poll` on what the
  page publishes (`getFrameScheduleState()`, `data-startup-phase`, a count the
  state holds), or an event or promise the product exposes. A test that checks
  that something does *not* happen first waits for what ends the work that
  could do it (the opening done, the read settled, a page timer of the
  product's delay armed after the product's own, `outlastPageTimers` in
  `ui-keyboard-lifecycle.spec.mjs`), then asserts. A held request is held on
  a deferred the test releases (`holdOpening` or `holdRequests`, and `releaseAndDrain`, in
  `tests/browser/helpers/dataset-loading.mjs`), not for a set time.
- **No fixed sleeps.** `tests/fixed-waits-contract.test.mjs`
  (`npm test`) finds every `page.waitForTimeout(…)` and every promise a timer
  resolves (`new Promise(resolve => setTimeout(resolve, ms))`, and a timer
  callback that resolves its promise) under `tests/`, contract tests and their
  helpers as well as browser specs, page code in template literals included; a
  core file holds none. Each must be listed in the contract by file and
  source line. `ALLOWED_FIXED_WAITS` holds only waits whose length is not
  standing in for a state, each with its kind and reason: `time` when time is
  the subject (an observation window in which nothing may be drawn, an
  auto-hide countdown, a press held past a threshold, a simulated slow link),
  `poll` for the interval of a loop that asks the product's state again and
  fails at its deadline, and `deadline` for a bound on waiting for an event
  whose expiry fails the test. `PENDING_RACE_FIXES` is empty and only ever
  removed from: a sleep is never added to it, and its `todo` test reports it
  whenever it is not empty. A timer of no delay (a turn of
  the event loop) and a timer that rejects are not fixed waits.
- **A contract test waits for the state it names**: the event or the promise
  the code gives (a handler that signals it began, a writer's hand-over), the
  state it changes asked again (`tests/helpers/until.mjs`, whose 1 ms poll sets
  only how soon it notices), or the process gone idle
  (`tests/helpers/virtual-time.mjs` `settle`), after which code that waits on
  nothing but this thread's promises, macrotasks and zlib has done all it can.
  A test of something that must not happen waits for that, then asserts.
  Where time itself is the subject, the test runs it on a virtual clock that
  moves only when the process is idle, so a grace of 30 ms, a link of 4 MB/s or
  a debounce of 20 ms is exactly what the test set on any machine:
  `virtualTime()` for the test's sleeps and timers, `onTimers` to put the
  code's `setTimeout` on the same clock, `onClock` for code that measures with
  `performance.now`, `onVirtualTime` (or `onVirtualTimeEach` for a whole
  file) for code that builds its timers and clocks from the platform's (a
  link's back-off and stall timeouts, the realm's book of hosts), its body
  given the clock for the test's own sleeps, and
  `t.mock.timers` where the code's timer alone is the subject. A code path
  that takes a clock takes its timers with it (`createByteReader(source,
  {clock, after})`), so nothing it waits for runs on the real clock while its
  measurements run on the test's. A sweep that once cancelled at real moments now cancels at virtual
  moments, or after 0, 1, 2, 4, … turns of the event loop until the work had
  ended, which meets every stage the same way on every machine
  ({doc}`38_decisions_testing_and_hosted_runners/01_contract_suite`).
- **A wait is as long as the machine, and the test's timeout is its fence.**
  A loop that asks the product's state once an animation frame does not count
  its frames, and sets itself no clock.
  `tests/browser-spec-counted-waits-contract.test.mjs`
  (`npm test`) finds every `for` loop that counts to a number, awaits a frame
  or a timer and leaves early, and every loop bounded by a deadline of its
  own; each must be listed with why its count is the subject. The same test
  holds the time a spec gives an assertion or a wait: the suite's own is a
  minute for an assertion and the test's timeout for everything else, and a
  spec that gives one less says how fast the machine must be.
- **No spec reaches the network.** `tests/browser/helpers/outside-requests.mjs`
  watches every context of every spec: a response that names a server address
  outside this machine fails the test, naming it (a route's answer names none).
  It only watches, because a catch-all route would turn off the HTTP cache for
  every spec. The test server serves `index.html` with the suite's own sample
  catalog in place of the published one (`scripts/serve-browser-tests.mjs`), so
  opening the app never depends on the published site, whatever the spec's
  address. A spec plays the hosts it reads from with `page.route`
  (`playAnthropic` for the AI provider).
- **A page is at rest before a spec acts on it.** One helper waits for all the
  work a page starts on its own after an opening, `waitForPageAtRest`
  (`tests/browser/helpers/dataset-ready.mjs`): startup `ready`, the gene list
  read, the history of the dataset shown begun (also for a dataset opened later,
  from the picker or by an agent), the frame loop settled (the opening's
  frame-cost measurement
  included; a scene drawing for a highlight's pulse alone is at rest too) and
  every view on its final geometry. A spec that sets the camera or the GPU
  waits for it first. What that work is:
  - The cell info card asks for a large pane's lookup tree once the page is
    idle, so "no tree before the first hover" holds only while the card is
    off (`cell-info.spec.mjs` turns it off while 300,000 cells open, then
    switches it on and hovers in one task).
  - The gene list is read after the first view, and listing it refreshes the
    interface, which publishes the active view again: a spec that counts
    publications starts once `data-startup-phase` is `ready` and
    `state.whenGenesListed()` has settled.
  - The opening's frame-cost measurement asks for its next sample frame once
    the last one's fence passes: `getFrameScheduleState().settled` is false
    while a sample's fence is awaited or a measurement is armed
    (`frameCostPhase` names the measurement's phase).
  - A store or target made is checked once the GPU has run it (a deferred
    WebGL check), and a refusal found then changes what is drawn:
    `getFrameScheduleState().settled` is false while a check is unread.

  A wait that runs out names each term that holds `settled` (`invalidated`,
  `canvasResized`, `animationCause`, `frameCostOwesFrames`, the labels of the
  unread checks and whether a poll of theirs is armed) and whether the loop is
  armed or paused, so the message says which one never cleared.

  `waitForDatasetReady` ends at the same point for a dataset just opened: its
  cells open, its genes listed and its history begun, since an action taken
  before the history begins is applied and not recorded
  (`app/history/dataset-history.js`); both read `state-history.mjs`
  `waitForHistory`.
- **A helper's script runs once where it acts.** A script a helper runs in every
  document of a context (`addInitScript`) goes through `addInitScriptOnce`
  (`tests/browser/helpers/init-scripts.mjs`): once a window for what patches the
  window, once a document for what watches the document. A popup on the page's
  own site keeps the window of its empty first document, and WebKit runs the
  context's scripts for both.
- **A payload a spec hands the viewer itself** (the live cells, a kept view, an
  edge graph) is made by `tests/browser/helpers/viewer-payloads.mjs`, in the
  page, and checked with the viewer's own contract, so a key the viewer comes to
  require is one edit.
- **A change made through the interface is done when the dispatcher says
  so.** A control's change is an action, applied when those before it have
  finished and with what it reads on the way. A spec that goes on through
  the page's internals (a domain restored directly, a pick) waits for
  `getActions().idle()` first (`whenActionsDone`, `dataset-ready.mjs`).
- **A change the history observes is recorded on its turn.** A section opened
  or closed, an analysis row shown and the theme chosen are recorded after
  their event, each read when its turn comes, which the dispatcher's `idle`
  does not wait for. A helper that changes by script what a recorded domain
  reads and puts it back (the walk's sidebar width) waits for the history first
  and again after (`whenRecorded`, `dataset-ready.mjs`), and the panels a spec
  opens are opened once no opening is under way (`openCollapsedPanels`,
  `panels.mjs`; a spec that holds an opening says so, `opening: 'held'`, or
  `'waits-on-person'` for a sign-in), so every engine records the same
  history. Workflow 1's spec holds that its saved session has no "Changed
  outside the history" step (`session-files.mjs` `outsideChangeSteps`).
- **A wait for CSS transitions waits for rendered elements only**
  (`style-transitions.mjs` `settleStyleTransitions`): content an ancestor's
  `content-visibility: auto` skips is not rendered, and Firefox starts no
  transition there until it is shown.
- **A synchronous child process is bounded.** A browser spec or helper starts
  one only through `tests/helpers/sync-child.mjs` `runChild`: a synchronous
  child holds Playwright's worker, whose test timeout then cannot stop it.
- **A selection gesture is made once, when the page can take it.** A press on
  the plot is read by the tool in use against the frame on screen; the tool's
  mode is switched by an action, and a pick is of the frame that was drawn.
  `tests/browser/helpers/selection-gesture.mjs`
  waits for every action asked so far (`getActions().idle()`) and for the
  page to be at rest, makes the gesture once, and waits for the tool's step
  controls. A gesture is never repeated until its tool arms.
- **A click lands on a page that has stopped moving.** Playwright checks what
  a press lands on and releases a moment later at the same point; if a layout
  change moves the control in between, the release lands on something else,
  the browser sends the `click` to their common ancestor, and the control
  pressed hears nothing, with no error.
  `tests/browser/helpers/split-clicks.mjs` watches every context of every test
  for a trusted mouse press and release at one point whose pressed element is
  no longer under it, and fails the test naming both elements
  (`split-clicks.spec.mjs`). The cure is the spec's: click once the page has
  stopped moving (`waitForPageAtRest`). `openSessionSection` (`panels.mjs`),
  which opens a header under the Session panel's Dataset box whatever a spec
  is about, waits for the interface to be built (`window._cellucidUi`),
  clicks, and clicks again only for a split click reported on its own header.
  A drag has the same hazard one step earlier: wait for what moves the page
  (the steps recorded), move the pointer onto the target itself and check
  what the press landed on before dragging. The product keeps its own
  controls still while it changes a line by itself
  ({doc}`35_decisions_interface`).
- **A box the product takes back is clicked.** A box the page unticks itself
  (a failed velocity allocation) is clicked, not `check()`ed: `check()` fails
  when the page's answer lands before it looks again.
- **A page is closed at a defined point.** A change of the history is handed
  to the browser's storage some tens of milliseconds after it is made, and is
  then kept whole whatever becomes of the page
  ({ref}`all of a write or none <history-autosave>`). A
  spec about what a closed or reloaded page kept waits for that first
  (`window._cellucidHistories.flush()`, or the saved state listed with what
  it holds); a spec about a page that goes at once asserts what the product
  promises then: all of the last write or none of it, never a part
  (`saved-state-close.spec.mjs`, which closes a tab at several moments of one
  write in every engine).
- **A page is parsed only once it is styled.** `index.html` carries a style
  gate (`CELLUCID_STYLE_GATE`): a script straight after the stylesheet link,
  which every engine runs only once the stylesheets before it are in, so
  nothing of `<body>` is parsed and DOMContentLoaded does not come before
  them (WebKit does not hold DOMContentLoaded for a stylesheet; Chromium and
  Firefox do); a stylesheet that did not load is reported on the code-load
  failure screen instead of starting the code without it.
  `style-gate.spec.mjs` holds the stylesheet, and one it imports, for 2.5 s
  in every engine; `tests/startup-code-graph-contract.test.mjs` holds the
  gate's place in the page. `dismissWelcome` waits for the state the product
  keeps (`#welcome-modal[open]`: the start window is a `<dialog>`, never
  displayed until opened, styled or not), and on a page whose address names its
  data, which has no start window, for the code to have started.
- **Offline only through `goOffline`.** A page still loading something of its
  own when the connection goes reports that failure too (the analysis tools
  it imports as it starts, a read of the opening still under way).
  `tests/browser/helpers/offline.mjs`
  waits on every page of the context for the page to be at rest and for
  `window._comparisonModule`, which the page sets in the continuation of that
  import, then takes the context offline;
  `tests/browser-spec-offline-contract.test.mjs` allows `setOffline(true)`
  nowhere else. `goOnline` brings it back where a spec waits for what the
  app does by itself then: Playwright's Firefox fires no `online` event in a
  page loaded while the context was offline.
- **A host a page under the code cache reads.** What a page under a service
  worker asks passes no route in WebKit, so a spec with the code cache reads
  its files from `tests/browser/helpers/network-host.mjs`: a server at this
  machine's own network address, which the app reads as any remote host and
  going offline cuts off.
- **A navigation's leftovers are set aside by the fixture.** Every page of
  every test context, a spec's own `browser.newContext()` included, is
  prepared by `tests/browser/helpers/test.mjs` (`setAsideLeavingReports`,
  `tests/browser/helpers/leaving-document.mjs`): while its `goto`, `reload`,
  `goBack` or `goForward` from a document runs, the wordings WebKit reports
  for the loads that document still had going, and only those, reach none of
  its listeners; no spec handles them itself
  (`tests/browser-leaving-document-contract.test.mjs`). What WebKit reports
  and why: {doc}`38_decisions_testing_and_hosted_runners/03_hosted_runners_and_engines`.
- **A "ResizeObserver loop" error is a size watcher's own.** In WebKit the
  code that waits for the private file system, a digest or a blob can run
  while size watchers are being told, and a line it shows then raises this
  error with no watcher at fault. The fixture sets that one aside
  (`setAsideLoopsNoWatcherMade`, `tests/browser/helpers/size-watch-loops.mjs`).
  One that fails a spec names a watcher that wrote into the page while it was
  told: it publishes in the next frame (`coalesceToFrame`).
- **Teardown ends work in flight.** A spec may close a page whose opening is
  still awaited: application teardown retires the live dataset publication,
  whose signal ends that wait and every read of it, and viewer disposal drops
  the deferred WebGL error checks still waiting for their fence.
- **Pixels are compared only after their inputs.** A spec holds, exactly,
  every input to a draw (cameras, order, the bytes of the stores, cells
  drawn) and asserts both frames' draw order before comparing pixels:
  translucent points overlap in draw order, so two frames are comparable only
  when drawn in the same one. A difference attaches both frames, their
  difference and what each was drawn from (camera, level of detail, cells
  drawn, draw order, GL renderer) to the report.
- **What two frames submitted is asserted before their pixels.**
  `tests/browser/helpers/gl-submissions.mjs` records every draw call of a
  frame: program, mode, vertex count, viewport, whether it rasterizes, and
  every uniform of its program at the call; calls that follow one another
  under the same state count as one, so a store drawn one call a segment
  submits what a store drawn in one call does. `segmented-point-stores` and
  `lod-rank-order-resize` assert the two sides equal on every cell of the
  matrix. Specs that count or classify draws tell a point-pass draw by its
  program (one of the renderer's `programs`), not by its count: the GPU
  gather of a tree's draw order (`high-perf/gpu-permute.js`) draws
  `pointCount` points too, with blending off, into its own target; they skip
  transform-feedback passes (`RASTERIZER_DISCARD`), and they count per
  animation frame (`document.timeline.currentTime`), not per pointer move: a
  slow host draws several frames per move.
- **Under a highlight a scene never settles; its frames repeat.** A
  highlight's pulse draws a frame whenever one is due, so `settled` never
  holds. A spec that only acts next waits with `waitForPageAtRest`, for which
  a scene drawn for the pulse alone is at rest. A spec that reads pixels
  waits for a steady pulse frame (`steadyPulseFrame` in `gl-submissions.mjs`):
  nothing invalidated, and the last two frames drawn since the change
  submitted the same, with the pulse's phase pinned
  (`setHighlightAnimationTime`). A spec that waits for the pulse alone
  asks `animationCause` with nothing invalidated, not the cause of the last
  frame drawn (why: {doc}`38_decisions_testing_and_hosted_runners/03_hosted_runners_and_engines`).
- **A one-shot GL failure** injected into an allocation (`createFramebuffer`,
  `createTransformFeedback`) is aimed at the caller under test by its stack
  (`velocity-multiview-lifecycle.spec.mjs`): the spatial tree's GPU gather
  allocates both at a time the GPU's speed decides.
- **A slow machine on a developer machine.**
  `CELLUCID_BROWSER_TEST_CPU_THROTTLE=6` slows the main thread of every page
  six times (Chromium only, the DevTools protocol's CPU throttling;
  `tests/browser/helpers/test.mjs`), so work is ordered as on a hosted
  runner: what a spec read right after an action is then not there yet. It
  slows a page's own thread, not its workers or the GPU.
- **Repeat before pushing.** `npm run test:browser:repeat` runs specs many
  times in each engine, Chromium, Firefox and WebKit one after another, with
  one worker and no retries as CI runs them, in browser processes no
  longer-lived than CI's (six files and forty tests, the bounded runner's
  limits), and fails on any single failed
  run, printing each engine's passed and failed runs and the tests that
  failed (`scripts/run-browser-specs-repeat.mjs`):

  ```bash
  npm run test:browser:repeat                     # changed specs, 5 times, every engine
  npm run test:browser:repeat -- tests/browser/cell-info.spec.mjs --repeat=10
  npm run test:browser:repeat -- --project=webkit --grep="hover"
  xvfb-run --auto-servernum -- npm run test:browser:repeat -- --project=firefox --headed   # Linux Firefox, as CI runs it
  ```

  Without paths it takes the specs changed relative to `origin/main`
  (committed, uncommitted and untracked) and every spec that imports a
  changed helper of `tests/browser/`, directly or through another helper; a
  helper path given explicitly stands for the specs that import it. Each
  engine takes a free port pair from the bounded runner's planner, so it runs
  beside another browser-test run. A machine that is not a hosted runner does
  not show every runner's race, so a green repeat is evidence, not proof: a
  spec that failed in CI is fixed by finding what it raced, then repeated.

(fixed-device)=
### The device every browser spec runs on

The page measures its device and acts on what it measures: level of detail
and frustum culling turn on when a frame of every cell is measured over the
interactive budget, and stay on only where their frames are
measured worth it (`rendering/full-detail-frame-cost.js`, `render-controls.js`);
an opening is progressive when showing its cells is predicted slow from what
showing a cell cost earlier openings (`data/opening-cost.js`); worker pools
follow the cores the browser reports, memory budgets the memory it reports.
A spec about none of those choices must not see the page change state under
it at a time the runner decides, so **every spec runs on a fixed device**,
the `device` option of the `test` fixture
(`tests/browser/helpers/device.mjs`, installed on every context the test
opens, `browser.newContext` included). Why, and what it replaced, is in
{ref}`the record <testing-decisions-device>`.

- `gpu`: the GPU's time for a frame, given exactly through the GPU timer
  the page reads where a browser offers one
  (`EXT_disjoint_timer_query_webgl2`, simulated in every engine): 1 ms by
  default, so the page never turns level of detail or culling on by
  itself. A spec about that choice sets its own (`{frameMs,
  perThousandCellsMs, culledMs}`: flat, following the cells the live view
  drew, or cheaper while the viewer culls), at start
  (`test.use({ device: { gpu: { frameMs: 500 } } })`) or later
  (`setSimulatedGpu(page, …)`). The timer's answers are ready at the first
  read, so a slow simulated GPU costs a spec nothing. A spec whose subject is
  the real GPU's time says `gpu: 'real'` (`snapshot-split-vbo-rendering`).
- `framePageMs`: the page's share of such a frame, from its start to its last
  command, 0 by default. A frame lasts the longer of the two shares, and a
  renderer that draws within the page's own calls (WebKit's on Linux) has its
  whole drawing time in this one, so with it held the frame is exactly the
  GPU's time given, on any runner. A spec about the runner's own frames
  measures both: `{ gpu: 'real', framePageMs: 'measured' }`
  (`full-detail-frame-cost.spec.mjs`, its last test).
  `full-detail-frame-cost.spec.mjs` asserts each verdict exactly, number for
  number.
- `hardwareConcurrency` (4) and, where an engine reports it (Chromium),
  `deviceMemory` (8), so the pools and budgets are sized alike everywhere:
  the page's `navigator` reports them, and the workers, whose own
  `navigator` an init script cannot reach, are handed the cores (the
  machine's `cores`, next) and take the page's memory budgets
  (`data/memory-budget.js` `connectMemoryWorker`).
- The machine's measures (`assets/js/utils/machine.js`): **the one place
  a rate measured of the machine or the link enters a plan**. The fixture
  holds them in the page's module (`holdMachine`), and the page hands what
  it holds to every worker it starts, in the fragment of the worker's
  address (`workers/worker-script.js` `handToWorkers`: the same script is
  asked for, a fragment being no part of a request, and the worker keeps
  its name); the reader worker hands them on to its decode workers. A worker's module begins with them,
  before any of its code plans. Each is a value, or `'measured'` in a spec
  whose subject is that measurement:
  - `link`: the link the reader plans on, `{latencyMs, bytesPerMs}`: 2 ms
    and 32 MB/s by default (a host on a fast local network; below the rate
    a web host is read ahead at, so fixtures are read on demand, as a link
    opens). A host on this machine is priced as this machine at rest on
    top of it, as in the app. The requests themselves are still timed and
    shaped by the source's own meter: how long a stalled request is waited
    for must follow the real link, on a slow runner above all. A spec
    about a slow link gives its link here (`{latencyMs: 200, bytesPerMs:
    100}`) instead of delaying answers.
  - `decodeBytesPerMs` (1 GB/s), `orderMadeMs` (0),
    `keptReadBytesPerMs` and `indexPassMs` (null: none measured).
  - `openingMsPerCell`: what showing a cell costs (the machine's
    `shownCellMs`): nothing measured by default, so every opening is
    priced by its reads alone, and the page's own records are not made.
    `browser.newContext({ device: { openingMsPerCell: 2 } })` makes an
    opening progressive; `'measured'` lets the page record (the record's
    own spec in `open-cells-in-place`).
  - `gangWorkers` (null: not lowered): the most workers a kernel program
    runs on, as the page's frames taught: a frame the page waited for with
    its thread free and nothing of its own being drawn
    (`app/worker-pool/frame-watch.js`); `workerStartMs` (null: none measured):
    what starting a worker of the pool took on this machine (held, a page's first
    start is priced as the engine states one, a later one by the page's own latest;
    `compute-scale.spec.mjs` sets it to `'measured'`); and `kernelRuns` (null: none
    measured): the runs of a kernel program's phase on a number of workers
    (`'<program>.<phase>@<workers>'`, each `[calls, count, ms]`: the calls and
    the count its work states and the milliseconds it took; a phase quicker
    than the worker's clock kept as 0, not dropped), and each exchange of
    owned state's runs (`'<program>.<exchange>:<buffer>@<workers>'`: the times
    it was made and the bytes it moved). Held, a computation in a spec runs on
    the workers its program asks for and is priced from the rates the program
    states (one worker of a full gang, the geometric mean of what Suo and the
    PBMC measured) and the engine's stated parts a run and a call, whatever the
    runner's frames and speed were. `compute-scale.spec.mjs` sets both to
    `'measured'`: it is held to one machine's budgets and is no part of a
    hosted runner's suite ({doc}`40_decisions_compute/02_budgets_and_acceptance`).

`held-machine.spec.mjs` proves the holds in every engine; what it asserts and
the runs that made the link and the decoding rate held:
{doc}`38_decisions_testing_and_hosted_runners/02_waiting_and_fixed_device`.

A spec that sets level of detail or culling through the viewer
(`setAdaptiveLOD`, `setFrustumCulling`) still makes that opening's choice,
and the render controls leave the rest of its reports alone.

A spec of `persistentStorage` runs in Chromium and WebKit in a persistent
context, on the disk: a Chromium test context is off the record, and its
origin-private file system loses its files after ten minutes in which nothing
uses it. Every spec that stands a folder of this computer in that file system
asks for it ({doc}`38_decisions_testing_and_hosted_runners/03_hosted_runners_and_engines`).

WebKit only: a spec of `persistentStorage` runs with one worker. WebKit
keeps a persistent context's origin storage outside its profile folder
(`helpers/test.mjs` `clearOriginStorage`), and two workers running such
specs at once lose what they keep (CI runs one worker).

The holds reach a page that runs its sources (the test server's page at
`127.0.0.1`). A page opened as a deployed site, or served by a package,
runs its bundle, whose module instances an
init script cannot name, and measures everything: a spec opened there
asserts nothing that follows from a plan.

(measured-rates)=
**Every rate the app measures, and what a test does with it.** A new
measured rate that feeds a plan gets a name in `utils/machine.js`
(`tests/machine-seam-contract.test.mjs` holds the list to the sources);
one that only paces work is added to this table with why a slow runner is
safe with it.

| Measured | Decides | In a test | Safe on a slow runner because |
| --- | --- | --- | --- |
| The link's round trip, rate, round trip under load, cost of a request (`formats/io/link.js`), as the reader plans on it | The gene sample, the block rung of the cell order, a progressive opening, values read on demand or ahead, a kept index against building it again | Held: `link` (browser: the device; Node: `LINK_AT_REST` of `tests/helpers/machine-at-rest.mjs` where the host has no time of its own, else the file's own clock) | held |
| What earlier visits and the page's own downloads measured of the host (a pass's time a request among them; `data/host-link-memory.js`) | The prices above until the opening measures more | Not weighed while `link` is held (`plannedHostLink`) | held |
| The same link as requests are shaped by it (merge gaps, request size, the concurrency search, the protocol guess) | How many requests carry a read, and how long each is | Measured | the bytes read are the same: no spec asserts a count of requests, and a Node test of requests gives its byte reader a clock |
| Response times (`ResponseClock`) | When a stalled request is given up and asked again | Measured | it must follow the real link: its patience grows with what the runner measures |
| A host's pace (`formats/io/hosts.js`) | The spacing of requests to a host that refused some | Measured | learned only from refusals (429, 403), which a fixture gives only where that is its subject |
| How fast chunks decode (`formats/io/decode-pool.js`) | The gene sample, a progressive first view | Held: `utils/machine.js` `decodeBytesPerMs` | held |
| Which decoder is fastest (`formats/io/decoder-choice.js`) | The decoder of a codec family | Measured | every decoder gives the same bytes |
| How long making every cell's order took | File order or a `blocks` order for every cell | Held: `orderMadeMs` | held |
| How fast kept gene indexes were read | A kept index read, or built again | Held: `keptReadBytesPerMs` | held |
| How fast fetched pieces were written through to the kept parts (`data/kept/kept-parts.js`) | A pass's first traversal of a versioned remote file, priced with its writes | Held: `keptWriteBytesPerMs` (null: none measured) | held |
| What the reader spends on an entry of a matrix pass (`passEntryNs`, by orientation, from each stream fill's reader time) | The read term of a Compute price | Held: `passEntryNs` (null: a pass is priced by its downloads and decoding, and the reader's work an entry as stated) | held |
| What the reader spends on a decoded byte a matrix pass takes in (`passIntakeNs`, from each stream fill's counted thread time over its decoded bytes) | The read term of a Compute price | Held: `passIntakeNs` (null: as the price states it) | held |
| What the reader spends on an entry of a pass it holds, packing it and handing it over again (`heldPassNs`, from each stream fill that did) | Whether a pass is held between its readings, and its later readings in a Compute price | Held: `heldPassNs` (null: as stated, `STATED_HELD_PASS_NS`) | held |
| What a short measure, and the phases a page ran, took of their stated time (`app/worker-pool/kernel-run.js` `kernelPace`, `pace-measure.js`) | The Compute price of a phase that never ran here, and of a first pass's reading; no plan reads it | Held: `kernelPace` (null: priced as stated, and nothing is measured) | held |
| What the reader's last traversal of a matrix took an entry, by fetching or not (`reader/matrix-pass.js` `delivered`, carried as `cost.readNs`) | The price of a later traversal of the same matrix | Measured (a fill from blocks a thread holds reads nothing: its time is null, not 0) | it is the page's own last traversal of that matrix; a spec asserts the price's factor only in the scale spec, alone |
| A Compute run's fills by kind, stores and landings (`app/compute/price.js` `noteFill`, `noteStored`; `app/compute/landing-cost.js` `noteLanded`) | What the run does beside its programs in its price (`besideMs`) | Measured, else the stated `STATED_FILLS`, `STATED_STORE`, `STATED_LANDING` | a price is compared with a time only in the specs run alone |
| The pool's latest start of its workers (`WorkerPool#startWaitMs`) | A chain priced while its gang's workers start (`startMs`): what is left of the start when the chain opens | Measured | a test that compares prices waits for the start to end first |
| What a method's action spends of its own (`app/compute/price.js` `noteAction`) | A first price of any method, before this page ran one | Measured, else the stated `STATED_ACTION` (25 ms, 12 ms before the chain) | a test of its measurement stands the page's clock still (`tests/helpers/page-clock.mjs`) |
| What a gene index pass's work cost an entry (`PassRates`) | Which pass indexes a share spread through the store | Held: `indexPassMs` | held |
| What showing a cell cost (`data/opening-cost.js`) | A progressive opening | Held: `utils/machine.js` `shownCellMs` | held |
| How long the first gene and each top-up read took (`field/gene-sample.js`) | How many more cells genes are read for after the first gene | Measured | it runs only on a gene sample fitted to the gene time, which the held link and decoding never make; a spec that gives a slow link asserts what holds for any top-up |
| What an analysis kind cost (`analysis/shared/progressive-cells.js`) | Whether a later run of it shows a sample pass first | Measured | the final result is the same cells' and is what specs wait for |
| Analysis read and task times (`run-tuner.js`) | How far ahead genes are read, how many tasks are in flight | Measured | scheduling only |
| The GPU's time for a frame (`rendering/full-detail-frame-cost.js`) | Level of detail and culling by itself | Held: `gpu` (a simulated timer) | held |
| The page's share of the same frame, from its start to its last command (`rendering/full-detail-frame-cost.js`) | The same choice | Held: `framePageMs` (0) | held |
| What frames held the main thread, how late the page's frames ran behind the GPU, and the display interval (`rendering/ambient-frame-pacing.js`) | Which ambient frames (pulse, smoke, velocity particles, backdrop motion) are held back | Measured | specs wait for what was drawn (an overlay draw, the page at rest), never for a frame count |
| The GPU's time for a level of a backdrop's sky (`rendering/backdrops/backdrop-look-renderer.js`) | How far the sky is refined (its faces' resolution) | Measured | not verified for every spec (a slow GPU refines the sky less; the record's Known limits say what a spec may assert) |
| What a neighbor row cost from the file, and a pass over the held edges (`app/ui/modules/connectivity-controls.js` `knnRowReader`) | Which of the two gives a cell's neighbors | Measured | both give the same rows |
| The cores | Pool sizes | Held: `hardwareConcurrency` (page `navigator`, the machine's `cores` in workers) | held |
| The memory the browser reports | Budgets, the cells an auto-fit opens | Held where reported (`deviceMemory`, Chromium); Firefox and WebKit report none and take 8 GiB | determined |
| An allocation the engine refused; a tab that crashed while opening | The memory allowance halved | Measured | only where the runner really cannot allocate, which the page must then follow |
| Free storage (`storage.estimate()`) | A gene index on disk, a copy kept or refused | Measured | the fixtures are megabytes; a runner without room fails by a named storage error |
| Elapsed time in loops that yield (index passes, selection queries, noise generation, inflate) | When a loop gives the thread back | Measured | scheduling only: the slices are bounded by time, so a slow runner does less a slice, not longer slices |

(long-suites)=
### Long, sharded and opt-in suites

- **Every browser spec file holds tests.** Playwright says nothing about a
  spec file that holds none; `tests/browser-specs-hold-tests-contract.test.mjs`
  (`npm test`) compares the spec files under `tests/browser/` with the files
  Playwright lists tests of (a plain run with the live agent specs, and the
  alone set; `tests/helpers/browser-listing.mjs`), so a test a helper declares
  for a spec file counts as Playwright holds it, and fails on a spec file that
  holds none or does not end with a newline.
- **The control walk** (`tests/browser/helpers/control-walk.mjs`) walks every
  control the page shows (discovered from its interactive roles, never from a
  list; what a control opens, makes or enables is walked too; every setting
  `settings.list` names that is shown must be met) on a fixture dataset in
  five scenes. It fails on a control that changes state with no
  step, an outside change, more than one step after the step shown, a step
  without a label, or an undo that does not put back exactly (the state
  fingerprint; {ref}`drift guards <drift-guards>`); new steps on
  another branch none of which follows the step shown (Clear history keeping
  the state, Branch without this step replaying the later steps) are judged
  as an edit of the history. A choice of a form's draft (a method's options, no
  state) is chosen back after the control, so the form's next control meets it
  as it was, unless a person cannot choose the earlier option again (a required
  option's disabled "Choose…"): the choice then stays, as it does for a person.
  It is one test per sidebar section, one for everything outside them, the
  graph-and-vectors test and the counts test; a section too long for one test
  is walked in pieces, a test each (`PIECES` in
  `tests/browser/helpers/control-walk-parts.mjs`: the Analysis section in
  three, by its rows, the last piece holding every control the others leave,
  so a row added later is walked there), because a test must end well within
  a CI job's and a local heavy slot's time and the Analysis section whole took
  most of fifteen minutes. The tests are spread over
  `control-walk-1-of-6.spec.mjs` … `6-of-6`, as many tests in each
  (Playwright's `--shard` splits by test count) and filled by weight, so the
  longest tests are in different files (a
  test weighs the controls its walk operated when last recorded:
  `tests/browser/helpers/control-walk-weights.json`, written by a run of the
  walk with `CELLUCID_CONTROL_WALK_WEIGHTS=record`, never by hand; a part the
  record does not name weighs as the average one, and every part is in
  exactly one file whatever the record says,
  `tests/browser-workflow-sharding-contract.test.mjs`), and runs on Chromium only (headless Chromium has no volume
  renderer, so its smoke settings are never shown). In CI it runs in a job
  of its own, a file a job (`control-walk` in `.github/workflows/test.yml`:
  `CELLUCID_CONTROL_WALK=only`, `--shard=k/6`), and the shards of the
  browser job leave it out (`CELLUCID_CONTROL_WALK=apart`): Playwright splits
  shards by test count, so six walk files of minutes a test would all fall
  into one shard. Run one part with
  `npx playwright test tests/browser/control-walk- --project=chromium --grep "<section id>"`
  (every piece of it, where it is walked in pieces),
  or the six files side by side with `--shard=<i>/6`; each part prints
  where its time went, by section, its slowest controls and phase (about 45
  minutes for the whole walk on a GPU, no share over ten). A control is judged by what it does,
  never by how long it takes. What bounds the walk is its progress: a wait
  of the walk that has not ended after ten times the slowest wait the part
  has seen end (and at least two minutes) is a hang, which names the control
  and ends the part; the part's test timeout moves with each wait that ends;
  a Playwright action waits 20 of the page's frames as the last settle
  measured them (at least 5 s). After Escape it waits until the page is
  still, never a fixed time.
- **History stress** (`tests/stress/`, `npm run stress:history`, which runs
  `scripts/history-stress.mjs`: `--steps 1000,10000,50000,100000`,
  `--cells`, `--quick`, `--readers` for the Python and R session readers):
  `tests/history-stress-harness.test.mjs` is the short check in `npm test`;
  the long runs and the opt-in browser spec
  (`CELLUCID_HISTORY_STRESS=1 npx playwright test tests/browser/history-stress.spec.mjs --project=chromium`,
  a 1M-cell page, run alone) measure against the budgets and results in
  `tests/stress/RESULTS.md`.
- **Live agents** (`npm run test:live-agents`): the specs in
  `tests/browser/live-agents/` against the real Anthropic and OpenAI APIs,
  Chromium, one worker. They need the developer's keys (the environment's
  `ANTHROPIC_API_KEY` / `OPENAI_API_KEY`, else the file `CELLUCID_AGENT_ENV`
  names, else the checkout's `.env`, which is git-ignored and never printed)
  and skip with the reason when a key is missing; they never run in CI, since
  they spend real credit ({doc}`32_agents_in_the_tab`).

(hosted-runners)=
### What the hosted CI runners differ in

A spec that passes on a developer machine can fail only in CI, for reasons no
change of the spec's subject explains. What a hosted runner is, as far as a
spec can tell; the runs that showed each, with their numbers, are in
{ref}`the record <testing-decisions-runners>`.

- **Software GL.** Hosted Linux runners draw on a software rasterizer:
  Chromium on SwiftShader, Firefox on llvmpipe, WebKit behind the masked name
  "Apple GPU" at llvmpipe's speed. The shard
  running `webgl2-runtime.spec.mjs` logs the renderer of each cell. macOS
  WebKit draws on the virtual machine's GPU; macOS Firefox's GL is about 2,500
  times slower than a developer Mac's, and its cost is per pixel, not per
  cell.
- **One cell of the matrix draws less, for time.** Firefox on GitHub's
  macOS runner takes a minute for a frame of full size, so a spec there draws
  less where it says so (`tests/browser/helpers/hosted-gl.mjs`:
  `segmented-point-stores` draws 12,000 points, still three segments), and a
  test whose budget follows the GPU measures it (`smoke-dataset-switch`,
  `renderer-smoke`, `segmented-point-stores`). What it draws, it compares
  exactly like every other cell: `tests/browser/helpers/pixel-parity.mjs`
  allows no tolerance, and the spec holds every input to a draw and what the
  frames submitted to the GPU equal first. That cell with an exact
  comparison is not established by a run on any machine here.
- **Core counts.** The analysis worker pool's size follows the cores, so a
  hosted runner may have one worker;
  `analysis-density-workers-identity.spec.mjs` requires the slice count the
  pool's size plans, and the bit-for-bit identity at any count.
- **Browser-reported metrics.** A browser records no largest contentful
  paint if the first input (the Escape that closes the start window) came
  before a text or image paint, so `analytics-production.spec.mjs` requires
  LCP only when the browser recorded one. A routed response the page let go
  of by navigating away is disposed, and fulfilling it fails: the route
  handler lets that one error pass.
- **Sibling checkouts.** The Node job checks out `cellucid-python`,
  `cellucid-r`, `cellucid-datasets` and `cellucid-annotation` at their default
  branch when it starts.
  A cross-repository change whose sibling push lands later fails until the next
  run; `notebook-widget-requests-contract.test.mjs` says which commit each
  checkout is at and runs its behavior contracts on both copies, so the
  failing copy is the one behind. Push the siblings first.
- **No WebKit on Windows.** Playwright's Windows WebKit is the WinCairo port,
  not Safari: it has no origin-private file system and no `OffscreenCanvas`.
  Safari is covered by WebKit on macOS (every push) and Linux.

**Software GL on a developer machine.** Playwright's headless Chromium draws
with SwiftShader on a machine with a GPU too (`ANGLE (Google, Vulkan 1.3.0 (SwiftShader
Device …))`) unless launched with `--use-angle=metal`, and it composites the
page in software: the configuration Chromium chooses itself when SwiftShader
is its only GL. The plain `chromium` project is therefore the local
reproduction of software GL. It is slower than a GPU but faster than a hosted
runner, so a race that needs a runner's speed may still not show.

Do not force SwiftShader onto the whole GPU process instead (`--use-gl=angle
--use-angle=swiftshader --enable-unsafe-swiftshader`): that is a machine no
runner and no reader has, and a spec that fails only under it measures that
configuration, not the app (what it does is in the record, "Tried and
reverted"). To run the automatic level of detail and culling in every engine
as a runner does, run the specs on a copy of the tree with
`INTERACTIVE_FRAME_BUDGET_MS` set to 0 in
`rendering/full-detail-frame-cost.js` (every frame of every cell is then too
slow), never on the working tree itself.

**Hardware GL on a Linux GPU machine.** `CELLUCID_BROWSER_GL=hardware` says
the machine has a GPU. The `chromium` project is then launched as the
measuring scripts launch Chromium (`scripts/lib/browser-launch.mjs`), which on
Linux adds `--use-gl=angle --use-angle=gl-egl` (ANGLE over the driver's EGL,
which needs no display server), so the smoke specs and the alone set draw on
the GPU; the measuring scripts and the timed specs read the same variable.
Unset, the suite runs as CI does. A Linux machine has to say it: without a
GPU, ANGLE over EGL draws with Mesa's llvmpipe, far slower than SwiftShader.
Firefox and WebKit are launched the same either way: on Linux without a
display server neither reaches the GPU (the record, "Engines, renderers and
what the browsers do themselves").

---

## Manual smoke test checklist (recommended)

Run these steps on at least one small dataset (fast) and optionally one larger dataset (stress).

### A) Boot + basic UI

1) Open the app (local or hosted) and confirm:
   - no console errors at startup
   - WebGL renders a point cloud after dataset load

2) Toggle sidebar open/closed; resize sidebar.

3) Switch theme (light/dark) and confirm plots and UI update.

### B) Data + fields

1) Load a dataset via at least one relevant path (local-demo / local-user / remote / link), in the format your change touches.
2) Switch between:
   - a categorical field
   - a continuous field
   - a gene expression field (if present)
3) Confirm legend updates and color buffers update (no stale colors).

### C) Filtering + visibility

1) Apply at least one filter (category toggle or continuous range).
2) Confirm:
   - visible point count changes
   - points actually hide/show (alpha mask updates)
3) Toggle outlier filtering (if available) and confirm it affects visibility.

### D) Highlights + pages

1) Create a highlight group; add/remove cells.
2) Create a second highlight page; switch between pages.
3) Confirm highlight overlay and counts update correctly.

### E) Multiview + embeddings

1) Click “Keep view” to create a kept view.
2) Switch view layout (grid/single) if available.
3) In `View 2 map` (Coloring & filtering), choose another embedding; press 1, 2 and 3 on each view
   (the default, then the next embedding of that dimension).
4) Confirm **Link cameras** links only views that show the same embedding.

### F) History and sessions

1) Make a few changes through the controls (a field, a filter, a highlight,
   the camera); confirm each is one step in the State panel's branch graph,
   and that undo (Ctrl/⌘+Z) and redo put each back.
2) Undo two steps and make another change; confirm a branch is started and
   both branches can be shown (double-click a row; a single click only
   selects it).
3) Write a session file (State › Session › **Save…**), reload the page and
   load it (**Open…** › **Open a session file…**); confirm its history is
   added beside the one there was.
4) Confirm:
   - the step shown is the one saved, and every step and history is back
   - camera/layout, active fields, filters and highlight pages/groups are back
   - a jump to an earlier step works right after the load
5) Close and reopen the tab on the same dataset; confirm the Continue offer
   puts the history back.

### G) Analysis

1) Open the **Analysis** panel and run at least one plot.
2) Switch highlight pages and confirm analysis UI reacts.
3) (Optional) Open a copied analysis window and close it; confirm resources clean up.

### H) Figure export

1) Export a PNG and a small SVG.
2) For larger datasets, confirm large-export prompts work and hybrid/optimized exports complete.

### I) Community annotation (only if touched)

1) Sign in and confirm identity is shown.
2) Connect to a repo where the GitHub App is installed.
3) Pull and confirm cached files update.
4) Publish a small change (or verify the PR flow when lacking push access).

---

## Automated checks

`cellucid/tests/README.md` is the map of the test folders: what each holds, what
runs it, and how to find the test of a module or an area.

### Protected smoke-density contracts

The browser matrix runs the density transaction in Chromium, Firefox, and
WebKit. Its retained checks prove:

- byte equality of the density channel (red of the RGBA8 volume, within one
  8-bit step) against the historical R8 GPU pipeline, including adversarial
  Float32 inputs;
- zero product `readPixels` calls;
- a maximum 262,144-cell staging upload (one position buffer and one RGBA8
  color buffer) and bounded draw submissions;
- exact GL-state restoration, including samplers and separate blend equations;
- complete resource cleanup after an injected mid-publication failure;
- atomic renderer publication, prior-volume rollback, and no owned texture in
  the public return value; and
- context-loss invalidation plus the viewer's reload-required contract.

`smoke-volume-reconstruction.spec.mjs` checks what the ray march does with that
volume: the smoke is drawn at the world positions the splat wrote, one density
column reconstructs as a single monotone tent, the silhouette stays inside the
voxels written, and empty-space skipping through the occupancy volume loses no
smoke. In the Node suite, `smoke-control-scales.test.mjs` pins every smoke
slider's shipped readout to its fixed scale, and `smoke-transaction.test.mjs`
pins the per-frame ray budget, the 0.25×–1.00× resolution range, and that a
still smoke view asks for no frames once its noise exists.

Keep these checks cross-engine. Do not replace the historical GPU authority
with a JavaScript voxel model: binary64 arithmetic does not reproduce GLSL
Float32 cutoff behavior.

(drift-guards)=
### Drift guards for actions, state domains and the history

The guards that fail when the layers of
{doc}`29_action_layer_domains_and_history` drift apart:

| Guard | Fails when |
|---|---|
| `defineAction`, `assertActionSchema` (at import) | A definition has an unknown field, a schema outside the subset, an open object, an array without `items`, an unknown effect, domain or `confirm` kind, a read or history move that touches a domain, a change that touches none, or no `describe` or `code` |
| `tests/action-catalog-contract.test.mjs` | An action's own example is invalid, its label or pseudocode is not one trimmed line, it names an unknown domain, an action that records no step (`read`, `control`, `history`, `dataset`, `outside`) touches a domain or has no `result`, a change touches none; or `history.undo`, `history.redo`, `history.jump` stop being actions of effect `history` |
| `tests/action-catalog-document-contract.test.mjs` | `tests/fixtures/action-catalog.json` is not what the definitions make; the document is not canonical; a tool name or parameter is not a valid Python method, R function or keyword |
| `tests/shared-files-contract.test.mjs` | A package's copy of a shared file differs from its home in the web repository (compared when the sibling is beside the checkout; a missing sibling fails under `CELLUCID_REQUIRE_SIBLINGS=1`) |
| cellucid-python `tests/test_action_catalog.py` | The packaged catalog is not byte for byte the web repository's `tests/fixtures/action-catalog.json`, or not what the definitions make now; `_actions_generated.py` differs from what the generator writes; a method does not take the action's parameters, or hides another attribute |
| cellucid-r `tests/testthat/test-actions.R` | The catalog is not byte for byte the web repository's, or not what the definitions make now; a generated function, help page or NAMESPACE block differs from what the generator writes, or a page is left over; a generated name takes a hand-written export's or a reserved word |
| `tests/relay-bundle-contract.test.mjs` | The relay bundle is not what the web sources make now (an action added, a parameter changed, an instruction edited) |
| `tests/agent-bridge.test.mjs` | The MCP tools are not the catalog's, or the agent instructions name a tool that does not exist |
| `tests/viewer-protocol-contract.test.mjs` | The protocol's copy of the action type pattern is not the catalog's |
| `tests/action-history-core.test.mjs` | The dispatcher and history semantics on fake domains: one step per change with its origin, no step for a no-op or read, coalescing, rollback of a failed handler, refusals, agent confirmation, branches, jumps restoring only what differs, delete a step with a flagged dependant, outside changes as steps, observed changes, re-capture after `cells`, history moves as actions, turns, ordering, histories saved and loaded; and the value hash of NaN, ±Infinity and -0 |
| `tests/state-domains-contract.test.mjs` | A domain of `domains.js` has no owner module in `OWNERS` (or two); a value shape, a cell by original position, a field by name, equality and the pool hash, an exact restore, a describe line or the fingerprint regresses; `controlDomainOf` names a control that does not exist or splits a control between two domains |
| `tests/browser/state-domains-roundtrip.spec.mjs` | A domain changed through the interface does not come back exactly (value, visible state, fingerprint), for the live and a kept view, after a data-mapping change, and on a subsample |
| `applyUndoRedo` in `tests/browser/actions-fields.spec.mjs`, `actions-camera-path.spec.mjs`, `actions-highlights-views.spec.mjs`, `actions-settings-layout-analysis.spec.mjs` | An action changes a domain it does not list in `touches`, or undo or redo does not give the state fingerprint back |
| `tests/browser/actions-*.spec.mjs` ("every control … dispatches the action it stands for") | A control of the area stops dispatching its action with exact parameters |
| `tests/history-autosave.test.mjs`, `tests/browser/history-autosave.spec.mjs` | The autosave writes more or less than what changed, loses a step on a closed page, or stops pausing on a full storage |
| `tests/session-history-file.test.mjs`, `tests/history-golden-fixture.test.mjs` (with cellucid-python `tests/test_sessions.py` and cellucid-r `tests/testthat/test-sessions.R`) | The session file stops round-tripping a history, or the shared golden history no longer reads as `history-golden.expected.json` says, is no longer what the generator makes, or a package's copy differs from the web repository's ({doc}`10_sessions_persistence_and_serialization`) |
| `tests/history-exports.test.mjs` | The pseudocode, methods paragraph or report drops a step, an outside change, a squashed step (any cause) or a note, loses a group heading, a bookmark or the abstract, or cannot export a branch that is not shown |
| `tests/action-method-classification-contract.test.mjs` | A public `DataState` method (its mixins in `app/state/managers/`) or a key of the viewer's public API is not classified in `tests/helpers/action-classification.mjs` as `reads()`, `internal(reason)` or `mutates(domains, actions)`; a classification names a method that is gone, or an owning action the catalog lacks or that does not touch the method's domains |
| `tests/action-mutation-owners-contract.test.mjs` (the static mutation scan) | A `mutates` method is called outside the modules `MUTATION_OWNERS` names (an action's implementation, a domain owner, an observation recorder, a dataset's publication), naming the file, the line and the action to dispatch instead; an owner entry no longer holds; an underscore member of the state is called outside `app/state/` (`tests/helpers/action-classification.mjs` `NAME_COLLISIONS` lists same-named methods of other objects) |
| The control walk (`tests/browser/helpers/control-walk.mjs`; `tests/browser/control-walk-1-of-6.spec.mjs` … `6-of-6`) | A control the page shows changes state with no step, keeps a "Changed outside the history" step, makes more than one step after the step shown or a step without a label, or its step's undo does not put back exactly (the state fingerprint). What it walks and how it runs: {ref}`long-suites` |
| `tests/browser/history-keyboard-chrome.spec.mjs` | A global key shortcut, a movement key, a key no shortcut uses or a chord changes state with more or fewer than one step, or keeps an outside change; a keyboard camera gesture is not one step; the phone sheet changes the history |
| `tests/browser/action-catalog-coverage.spec.mjs` | An action of the catalog has no implementation on a page with a dataset open (`unprovided()`), a domain has no owner (`missing()`), or a method of the live state or viewer is not classified |
| `tests/action-reads-contract.test.mjs`, `tests/browser/action-reads.spec.mjs` | A `reads` or `context` declaration is unknown, duplicated, a touched domain, both, non-empty for a stepless action, or leaves a parameter's name unresolved; an action applied in two states that differ only in domains it neither touches, reads nor resolves names in gives different after-values |
| `tests/action-versions-contract.test.mjs` | An action's parameter shape changed without a version bump (rewording does not count), a recorded action's version has no file of its shape (`tests/fixtures/action-versions/<type>@<version>.json`), a file is kept for no version, or a step of another version is not refused with its sentence (`stepOfAnotherVersion`) |
| `tests/history-catalog-contract.test.mjs`, `tests/history-actions-contract.test.mjs` | A `history.*` action and its provider disagree (a result outside its schema, an edit not journaled, a refusal without its sentence) |
| `tests/history-model-contract.test.mjs`, `tests/history-model-schema.test.mjs` | A record's validator accepts what the model's rules refuse, or `history_model.schema.json` is not what `historyModelDocument()` makes, here or in a sibling |
| `tests/history-v2-core.test.mjs`, `tests/history-tree-properties-*.test.mjs` | The core's semantics regress; 2,100 seeded random operation sequences (six shards) break an invariant after some operation: older restores, interleaved turns, two writers at once, loads beside, each step's before-values its parent's, no loose value in the pool |
| `tests/action-reference-contract.test.mjs` | {doc}`30_action_reference` differs from what `scripts/generate-action-reference.mjs` writes from the catalog |
| `tests/agent-data-guard.test.mjs` | An action that answers with data is not classified in `app/agent/bridge/data-guard.js`, a change does not declare what its answer holds (`outcome`), or the guard lets a cell value, a picture or a single-cell statistic through under "names and summaries only" ({doc}`32_agents_in_the_tab`) |

No control calls a mutating state method itself: the static mutation scan
holds it at the source, and the control walk and the area specs drive every
control and compare the step it makes.

### CSS design system validation (recommended when touching CSS)

Docs:
- `cellucid/assets/css/README.md`

Scripts:

```bash
node cellucid/scripts/validate-token-types.js
node cellucid/scripts/validate-tokens.js
```

These catch:
- token/type drift
- a token nothing reads
- accidental raw hex usage outside token files
- theme mapping contract issues

---

## Documentation build sanity check

If you changed docs pages, build the `cellucid-python` docs locally, as CI
and Read the Docs do, with warnings as errors:

```bash
sphinx-build -W --keep-going -b html docs docs/_build/html
```

This ensures every `{doc}` and `{ref}` role and every toctree is valid.

---

## Release checklist (web app)

A commit of `main` goes live on `www.cellucid.com` once its tests have passed
({ref}`web-app-goes-live`). A GitHub Release `vX.Y.Z` in `theislab/cellucid`
marks the version and publishes the npm name-reservation package
(`npm-publish.yml`); the order with the Python and R packages is in
{doc}`/contributing/releasing`.

Because Cellucid is a static web app, releases often fail due to “small” deployment details.
What the tests cannot see is checked by hand before a release's commit is pushed:

1) Run the manual smoke tests on a clean browser profile.
2) Confirm no console errors on load.
3) Confirm dataset loading works in the target deployment environment (CORS, mixed content, CSP).
4) Confirm the dataset host answers range requests with `206` and does not re-encode AnnData files (see {doc}`03_build_run_and_deployment`).
5) Confirm session save/load and export still work.
6) If community annotation is enabled, confirm worker origin + CORS allowlist are correct (see `cellucid/assets/js/app/community-annotations/REPO_SETUP.md`).

---

Next: {doc}`15_extension_points_overview`.
