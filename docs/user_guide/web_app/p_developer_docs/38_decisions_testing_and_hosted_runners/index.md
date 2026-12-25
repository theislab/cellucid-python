# Decision record: testing and hosted runners

This page answers: **"Why are the web app's tests built the way they are: why
does every browser spec run on a fixed device, why does no test sleep, why do
contracts count instead of timing, what did the hosted CI runners show
that a developer machine did not, and how is the site built, served and kept
from a stale cache?"** It records the decisions with their
dates, the runs and numbers behind them, what was tried and taken out, and
what is still open. How to run and write tests (the commands, the rules as a
list, the checklists) is {doc}`../14_testing_ci_and_release_process`, and this
page does not repeat it. A story about the product that a test found belongs
to that product's record; a story about a runner, a fixture or a wait belongs
here. Update this page in the same change as the code it describes.

## At a glance

**Audience**
- Developers changing a test helper, the test runners, the CI workflow, a
  rule of the suites, the build, the worker bundles or the code cache, and
  anyone asking why a rule on the testing page exists.

**Time**
- Not read whole: start at In force, and follow a date to the row that says why.

**Prerequisites**
- {doc}`../14_testing_ci_and_release_process`.

:::{note}
Paths are under `cellucid/` (the web repository). A run number is a run of its
test workflow, `.github/workflows/test.yml`, on GitHub Actions; the workflow
was named "Web contracts" until 2026-11-07 and is "Web app tests" since. A
date written "by 2026-11-06" is the day the entry was first written into
these docs, where the day of the decision itself was not recorded.
:::

---

## In force

One line a rule, as the code has it today, by topic. The dates lead to the rows that made the rule and say why.
A row that no line leads to is no longer in force.

### Running the suites
- `npm test` runs every contract file, each in a worker thread of the runner. A file that needs a process of its own imports `tests/helpers/process-of-its-own.mjs` and says why. ([2026-11-18](01_contract_suite.md#testing-contract-test-file-runs-entry), [2026-11-21](01_contract_suite.md#testing-contract-file-runs-entry-module))
- Two short sets answer first: `npm run test:core` and `npm run test:browser:smoke`. Their lists are in `scripts/test-suites.mjs`. ([2026-11-12](01_contract_suite.md#testing-two-short-sets-answer-first))
- The core tier takes at most 20 s on 32 CPUs of the development server, with 1 s to spare, as the median of five runs. ([2026-11-18](01_contract_suite.md#testing-core-tier-keeps-15-list), [2026-12-20](01_contract_suite.md#testing-core-tier-bar-20-32))
- A file or a case is in core while it reaches code the rest of core does not. A sweep, another language's runtime or a large example runs in `npm test`. ([2026-11-18](01_contract_suite.md#testing-core-tier-keeps-15-list), [2026-11-18](01_contract_suite.md#testing-core-runs-compute-chain-end), [2026-11-18](01_contract_suite.md#testing-program-comparison-makes-distinct-cut), [2026-12-04](01_contract_suite.md#testing-core-compares-program-first-example), [2026-12-06](01_contract_suite.md#testing-test-gang-worker-toy-pool), [2026-12-06](01_contract_suite.md#testing-core-list-refitted-rule-wave))
- Files start longest first. One that outlasts the rest on a large machine is split. ([2026-12-20](01_contract_suite.md#testing-contract-runner-starts-files-longest), [2026-12-20](01_contract_suite.md#testing-file-tests-outlast-rest-run))
- A runner starts no more at once than its CPUs and its memory hold, in the web app, in Python and in R. ([2026-12-20](01_contract_suite.md#testing-test-runner-files-run-side), [2026-12-20](01_contract_suite.md#testing-test-runner-starts-no-memory), [2026-12-20](01_contract_suite.md#testing-cellucid-python-suite-runs-process))
- A file is stopped after 5 minutes without a finished test, never for its total time. A test's own `timeout` is a fence for a hang, not a budget. ([2026-11-01](01_contract_suite.md#testing-contract-suite-bounds-progress-not), [2026-11-06](01_contract_suite.md#testing-contract-about-cost-counts-not))
- Every run has a scratch folder of its own, whose `owner` file names its runner. It goes with the run. A later run removes only a folder whose runner has ended. ([2026-12-06](01_contract_suite.md#testing-contract-file-runs-scratch-folder), [2026-12-21](01_contract_suite.md#testing-test-run-scratch-folder-prefix), [2026-12-09](04_build_code_cache_and_tools.md#testing-dead-run-known-runner-process))
- No contract test reaches the network. ([2026-11-01](01_contract_suite.md#testing-no-contract-test-reaches-network))
- Who starts a process group forwards the signals to it. A synchronous child goes through `runChild`, which bounds it. ([2026-11-07](01_contract_suite.md#testing-whoever-starts-process-group-forwards), [2026-11-21](01_contract_suite.md#testing-contract-file-runs-entry-module), [2026-11-12](01_contract_suite.md#testing-two-design-token-validators-run), [2026-11-21](02_waiting_and_fixed_device.md#testing-synchronous-child-browser-spec-helper))
- A script ends with `process.exitCode`, never `process.exit()`. ([2026-11-12](01_contract_suite.md#testing-validators-test-servers-end-process))
- The repository needs Node 26 and is an ES module package. A path from a module's URL goes through `fileURLToPath`, and a file's name through `relativePath`. ([2026-11-01](01_contract_suite.md#testing-file-path-module-url), [2026-11-01](01_contract_suite.md#testing-repository-package-json-declares-type), [2026-12-14](03_hosted_runners_and_engines.md#testing-web-repository-requires-node-js))
- The JavaScript is type-checked from its JSDoc. A folder once clean stays fully checked. ([2026-11-12](01_contract_suite.md#testing-javascript-type-checked-jsdoc-only))
- The design-token validators run with the contract suite, and a token nothing reads fails there. ([2026-11-12](01_contract_suite.md#testing-two-design-token-validators-run), [2026-12-23](01_contract_suite.md#testing-token-nothing-reads-fails))
- On CRAN, cellucid-r runs a short set: what only a CRAN machine can tell, each thing once. `tools/check-cran.R` fails past 60 s of CPU time or 180 s of elapsed time. ([2026-12-20](01_contract_suite.md#testing-cellucid-cmd-check-runs-test), [2026-12-22](01_contract_suite.md#testing-check-cran-gives-cpu-time), [2026-12-23](01_contract_suite.md#testing-cran-set-holds-each-once))
- `scripts/kept-code-fingerprints.mjs` prints a module's code once a process. ([2026-12-20](01_contract_suite.md#testing-kept-code-fingerprints-mjs-prints))

### How a contract test waits
- Wait for the event that proves it, never for a pause or for a number of turns. ([2026-11-01](01_contract_suite.md#testing-test-waits-event-needs-proves), [2026-11-06](01_contract_suite.md#testing-test-waits-work-not-number), [2026-11-18](01_contract_suite.md#testing-engine-contract-tests-wait-event))
- To show that something does not happen, wait for the end of the work that could do it. ([2026-11-01](01_contract_suite.md#testing-test-waits-event-needs-proves), [2026-11-18](02_waiting_and_fixed_device.md#testing-test-checks-something-not-happen))
- Where time is the subject, the test runs on a virtual clock, its timers and `performance.now` together. The clock counts zlib's work off the thread. ([2026-11-01](01_contract_suite.md#testing-virtual-time-counts-zlib-thread), [2026-11-20](01_contract_suite.md#testing-stood-still-clock-contract-tests), [2026-12-12](01_contract_suite.md#testing-virtual-time-mjs-settle-counts), [2026-12-14](01_contract_suite.md#testing-test-asserts-reader-takes-range), [2026-12-16](01_contract_suite.md#testing-window-time-code-measures-test), [2026-12-16](01_contract_suite.md#testing-contract-test-code-builds-timers), [2026-11-18](02_waiting_and_fixed_device.md#testing-contract-lists-fixed-wait-tests), [2026-11-18](02_waiting_and_fixed_device.md#testing-reader-worker-activity-interval-links), [2026-11-18](02_waiting_and_fixed_device.md#testing-lending-handed-buffers-collect-parts))
- Work of the file system is waited for in real time. ([2026-11-12](01_contract_suite.md#testing-wait-work-file-system-uses))
- A mocked clock is moved past a wait once, not at every turn. ([2026-11-12](01_contract_suite.md#testing-test-mocked-clock-moves-past))
- Every fixed wait under `tests/` is listed with its reason, and a core file has none. No check forbids the real clock as such. ([2026-12-16](01_contract_suite.md#testing-no-runner-wide-check-fails), [2026-11-01](02_waiting_and_fixed_device.md#testing-no-fixed-sleeps-waits-contract), [2026-11-18](02_waiting_and_fixed_device.md#testing-contract-lists-fixed-wait-tests))
- What only Windows or macOS shows is found on Linux: the contract suite also runs with the other system standing before the repository's modules. ([2026-12-24](01_contract_suite.md#testing-suite-runs-other-system))
- The slow-delivery preload shows a slow runner's order before CI does. It keeps the order of a thread's events, leaves a worker's end to the platform, times its delays on the machine's clock and lets what other threads do be heard late. ([2026-11-01](01_contract_suite.md#testing-suite-run-slow-delivery-coarse), [2026-12-16](01_contract_suite.md#testing-slow-delivery-preload-leaves-worker), [2026-12-16](01_contract_suite.md#testing-slow-delivery-preload-hands-events), [2026-12-16](01_contract_suite.md#testing-slow-delivery-preload-times-delays), [2026-12-24](01_contract_suite.md#testing-slow-delivery-preload-late-threads))
- A test undoes what it set up in the reverse order. ([2026-11-01](01_contract_suite.md#testing-test-undoes-set-up-reverse))
- Closing a store stops every read made through it. ([2026-11-01](01_contract_suite.md#testing-closing-store-stops-read-made))

### Speed, cost and memory in a contract test
- A test whose assertions follow from a plan holds every measured rate, the link's included. ([2026-11-01](01_contract_suite.md#testing-link-test-gives-reader-priced), [2026-11-04](01_contract_suite.md#testing-test-assertions-follow-plan-holds), [2026-11-06](01_contract_suite.md#testing-test-host-function-process-holds))
- A byte reader under test has its own clock, timers and book of hosts. ([2026-11-06](01_contract_suite.md#testing-byte-reader-requests-test-holds), [2026-12-16](01_contract_suite.md#testing-test-reads-web-host-through), [2026-12-16](01_contract_suite.md#testing-byte-reader-idle-hold-never))
- Cost is counted, never timed: blocks of code run, arrays made, collections that grow. ([2026-11-06](01_contract_suite.md#testing-contract-about-cost-counts-not), [2026-11-22](01_contract_suite.md#testing-steady-frame-makes-no-array), [2026-11-22](01_contract_suite.md#testing-path-hold-number-cells-shows), [2026-12-16](01_contract_suite.md#testing-contract-about-cost-bounds-blocks))
- A test of a time bound measures a short run first and scales from it. ([2026-11-07](01_contract_suite.md#testing-starting-process-measured-never-assumed))
- A rate is judged only on a tick that came on time. ([2026-11-07](01_contract_suite.md#testing-rate-judged-only-watchdog-tick))
- A test of memory counts what is live. In a thread, reading the process's resident memory fails at once. ([2026-12-20](01_contract_suite.md#testing-file-thread-reading-process-resident), [2026-12-20](01_contract_suite.md#testing-test-bounds-memory-piece-work))

### What a contract test asserts
- A refusal is told by its code, never by its words. One rule has one code, in Python and R too. ([2026-12-12](01_contract_suite.md#testing-reads-refusal-tells-another-code), [2026-12-21](01_contract_suite.md#testing-test-tells-refusal-another-code))
- No test reads a product file's text in place of what it does. ([2026-11-21](01_contract_suite.md#testing-module-layers-contract-test-mjs), [2026-11-22](01_contract_suite.md#testing-no-test-reads-product-file), [2026-11-22](01_contract_suite.md#testing-classic-script-head-run-node), [2026-12-12](01_contract_suite.md#testing-settlement-awaits-held-run-dataset))
- One concept has one implementation, and a test finds a second. ([2026-11-12](01_contract_suite.md#testing-concept-implementation-contract-test-mjs))
- Every export has an importer and every code member a reader. A contract test's read does not count. ([2026-11-20](01_contract_suite.md#testing-export-js-importer-code-member))
- Every import goes down the layers, a type's import included. ([2026-11-21](01_contract_suite.md#testing-module-layers-contract-test-mjs), [2026-11-22](01_contract_suite.md#testing-layer-contract-judges-import-js), [2026-11-22](01_contract_suite.md#testing-layer-contract-counts-module-jsdoc))
- A worker loads no page code. ([2026-11-12](01_contract_suite.md#testing-no-code-worker-bundles-contract))
- Every realm that publishes a notice has cards. ([2026-11-22](01_contract_suite.md#testing-notice-channel-made-list-cards), [2026-11-22](01_contract_suite.md#testing-realm-publishes-notice-cards-browser))
- The viewer, a dataset change and its publication run in Node on the real code. A script of the page's head runs in a realm of its own. ([2026-11-21](01_contract_suite.md#testing-contact-shadow-live-window-node), [2026-11-22](01_contract_suite.md#testing-viewer-tested-node-real-code), [2026-11-22](01_contract_suite.md#testing-classic-script-head-run-node), [2026-11-22](01_contract_suite.md#testing-dataset-change-driven-part-given))
- A stored expectation holds only what every platform computes alike. ([2026-11-01](01_contract_suite.md#testing-exact-power-ten-parsed-literal), [2026-11-12](01_contract_suite.md#testing-golden-history-expected-reading-names), [2026-12-14](03_hosted_runners_and_engines.md#testing-stored-expectations-hold-only-values))
- A branch that only timing reaches has a case that reaches it on purpose. ([2026-11-21](01_contract_suite.md#testing-member-stepping-unit-another-throws), [2026-11-18](02_waiting_and_fixed_device.md#testing-lending-handed-buffers-collect-parts))
- Things a test made are told apart by what it saw as each was made, not by a list's order. ([2026-12-16](01_contract_suite.md#testing-test-tells-things-made-apart))
- A stand-in refuses what the browser refuses, and hears what the browser's object hears. ([2026-12-20](01_contract_suite.md#testing-tests-worker-threads-event-target), [2026-12-16](01_contract_suite.md#testing-test-stand-browser-file-system))
- Every place that makes a WebGL context is listed, a probe's context is released, and a lost context has one name. ([2026-11-12](01_contract_suite.md#testing-lost-webgl-context-handled-ending), [2026-11-12](01_contract_suite.md#testing-place-makes-webgl-context-listed))
- One map says which spec walks which first-class fixture. ([2026-12-12](01_contract_suite.md#testing-spec-walks-first-class-fixture))
- A class of failure is held where it can come back: long tasks, service workers, apt sources. ([2026-12-16](01_contract_suite.md#testing-classes-release-failures-held-come))

### Sibling repositories
- A change across repositories lands first in the one that holds the contract. cellucid-python lands before cellucid-r. ([2026-11-13](01_contract_suite.md#testing-cross-repository-change-lands-sibling), [2026-10-31](03_hosted_runners_and_engines.md#testing-cellucid-python-main-takes-change))
- The Node job checks out only the files its contracts read, and a test holds the list. ([2026-11-12](01_contract_suite.md#testing-node-job-checks-out-only))

### What a browser spec waits for
- On a hosted machine a test that fails runs again alone and is red only if it fails every time; one that then passes is unstable, listed over the runs and worked off. In the gate and in a local run the first failure is red. `npm run test:browser:repeat` shows a race. A test that passes near its limit is listed too, before a slower machine ends it. cellucid-r's files run again by the same rule, and never as CRAN checks them. ([2026-12-24](02_waiting_and_fixed_device.md#testing-failed-test-runs-again-alone), [2026-12-25](02_waiting_and_fixed_device.md#testing-r-failed-test-runs-again), [2026-12-25](02_waiting_and_fixed_device.md#testing-near-its-limit), [2026-11-01](02_waiting_and_fixed_device.md#testing-browser-suite-keeps-retries-0), [2026-11-01](02_waiting_and_fixed_device.md#testing-npm-run-test-browser-repeat))
- No fixed sleeps, no counted waits, no deadline of a spec's own. cellucid-r's tests turn R's event loop, soon at first and then more rarely. ([2026-12-25](02_waiting_and_fixed_device.md#testing-r-loop-asks-soon), [2026-11-01](02_waiting_and_fixed_device.md#testing-no-fixed-sleeps-waits-contract), [2026-11-06](02_waiting_and_fixed_device.md#testing-wait-long-machine-test-timeout))
- After an action, wait for what only that action makes, never for a state the page already showed. ([2026-12-16](02_waiting_and_fixed_device.md#testing-wait-follows-action-waits-only), [2026-12-16](02_waiting_and_fixed_device.md#testing-field-chosen-through-color-spec), [2026-11-17](02_waiting_and_fixed_device.md#testing-spec-waits-kept-view-row), [2026-11-12](02_waiting_and_fixed_device.md#testing-spec-reads-scrolls-legend-waits), [2026-11-12](02_waiting_and_fixed_device.md#testing-spec-waits-control-action-reads))
- Before going on through the page's internals, wait for `whenActionsDone`. Before the next click in the sidebar, wait for `whenActionsShown`. ([2026-12-16](02_waiting_and_fixed_device.md#testing-spec-sets-up-state-through), [2026-11-06](02_waiting_and_fixed_device.md#testing-spec-goes-through-internals-change), [2026-11-17](02_waiting_and_fixed_device.md#testing-spec-capture-domains-waits-dispatcher), [2026-11-12](02_waiting_and_fixed_device.md#testing-spec-clicks-again-sidebar-right), [2026-11-12](02_waiting_and_fixed_device.md#testing-spec-reads-select-mode-bar))
- After what opens a dialog, wait to see it; after Escape, for it to be gone. A contract refuses the shapes the syntax tells. ([2026-12-24](02_waiting_and_fixed_device.md#testing-step-waits-sees-last-began))
- Pixels are read from a picture without the notices. ([2026-12-24](02_waiting_and_fixed_device.md#testing-picture-read-without-notices))
- A spec that reads the notices on screen as a whole begins with none there. ([2026-12-24](02_waiting_and_fixed_device.md#testing-count-of-notices-begins-with-none))
- `waitForPageAtRest` waits for everything the page starts by itself and for every change of the views under way, asked inside the page, within the suite's expect timeout. ([2026-12-25](02_waiting_and_fixed_device.md#testing-rest-waits-for-changes-of-views), [2026-12-25](02_waiting_and_fixed_device.md#testing-rest-viewer-says-endless), [2026-11-12](02_waiting_and_fixed_device.md#testing-wait-rest-waits-data-startup), [2026-11-12](02_waiting_and_fixed_device.md#testing-sidebar-slide-counts-part-rest), [2026-11-22](02_waiting_and_fixed_device.md#testing-wait-rest-asks-question-looks), [2026-11-12](02_waiting_and_fixed_device.md#testing-terminal-disposal-fence-audit-waits), [2026-12-14](02_waiting_and_fixed_device.md#testing-wait-rest-bounded-suite-expect), [2026-11-01](02_waiting_and_fixed_device.md#testing-helper-waits-everything-starts-opening))
- `waitForDatasetReady` ends once the dataset's history has begun. ([2026-11-21](02_waiting_and_fixed_device.md#testing-wait-dataset-ready-ends-history))
- A run of an analysis is waited for by its own result (`runForItsResult`). Its staleness is read from `data-stale`. ([2026-12-16](02_waiting_and_fixed_device.md#testing-spec-runs-analysis-panel-waits))
- That work is under way is read from the notices' words, not from their count. ([2026-12-16](02_waiting_and_fixed_device.md#testing-wait-some-work-no-longer))
- A kept thing is waited for by its record in the catalog. ([2026-12-16](02_waiting_and_fixed_device.md#testing-spec-waits-kept-thing-record))
- A spec that holds a request holds every ask of it. A superseded request must have reached its route first. ([2026-12-16](02_waiting_and_fixed_device.md#testing-spec-shows-superseded-request-late), [2026-12-15](02_waiting_and_fixed_device.md#testing-spec-holds-request-gate-ask))
- A resize is judged by the size the spec asked for. ([2026-12-16](02_waiting_and_fixed_device.md#testing-wait-canvas-window-resize-takes))
- Read the plot that is shown, not the first one in the page. ([2026-12-09](02_waiting_and_fixed_device.md#testing-spec-reads-plot-shown-never))
- State is set after an opening ends. `openCollapsedPanels` waits for that. ([2026-11-21](02_waiting_and_fixed_device.md#testing-open-collapsed-panels-opens-sections), [2026-11-12](02_waiting_and_fixed_device.md#testing-state-set-opening-way-spec))
- Panels are opened with their `toggle` events awaited, and a counter starts after the pending ones. ([2026-11-12](02_waiting_and_fixed_device.md#testing-open-panels-waits-toggle-events), [2026-12-16](02_waiting_and_fixed_device.md#testing-counter-toggle-events-begins-only))
- No spec waits for a passing moment. ([2026-11-12](02_waiting_and_fixed_device.md#testing-spec-not-wait-moment-opening))
- A transition is waited for only on elements that are rendered. ([2026-11-21](02_waiting_and_fixed_device.md#testing-wait-css-transitions-waits-only))
- The cell-info card is off while the cells open. A looping camera path is compared with its step's keyframe. ([2026-11-12](02_waiting_and_fixed_device.md#testing-spec-compares-looping-camera-path), [2026-11-12](02_waiting_and_fixed_device.md#testing-cell-info-card-off-cells))

### Gestures and state in a browser spec
- A gesture is made once, when the page can take it, the way a person makes it, and inside the page. ([2026-11-04](02_waiting_and_fixed_device.md#testing-selection-gesture-made-take), [2026-11-06](02_waiting_and_fixed_device.md#testing-drag-waits-stop-moving-moves), [2026-11-12](02_waiting_and_fixed_device.md#testing-press-made-person-makes-playwright), [2026-11-12](02_waiting_and_fixed_device.md#testing-drag-leave-brings-row-middle), [2026-11-12](02_waiting_and_fixed_device.md#testing-key-undock-panel-action-applied), [2026-11-13](03_hosted_runners_and_engines.md#testing-spec-pointer-path-stays-inside))
- Whether a control stays put is watched from the press the control hears. A click that a layout change split is reported. ([2026-12-16](02_waiting_and_fixed_device.md#testing-spec-asserts-control-stays-pointer), [2026-11-06](02_waiting_and_fixed_device.md#testing-click-press-release-layout-change))
- A spec changes the app's state through actions or gestures, never through what the state's owner keeps. A saved session holds no outside step. ([2026-11-21](02_waiting_and_fixed_device.md#testing-workflow-1-spec-asserts-saved), [2026-11-22](02_waiting_and_fixed_device.md#testing-spec-places-sizes-closes-app))
- A drop overlay is read in the drag's own task. ([2026-12-16](02_waiting_and_fixed_device.md#testing-drag-drop-reads-whether-overlay))
- A box the page unticks itself is clicked, not `check()`ed. The next control is reached with `tabKey`. ([2026-11-01](03_hosted_runners_and_engines.md#testing-box-unticks-itself-clicked-not), [2026-11-18](03_hosted_runners_and_engines.md#testing-browser-step-means-next-control))
- The control walk puts a choice back only where a person could. ([2026-12-06](02_waiting_and_fixed_device.md#testing-control-walk-puts-form-draft))

### Helpers and records of a browser spec
- Every context records its notifications and errors, and a failed test names them. Specs read that one record, never a wrapper of the channel. ([2026-11-22](02_waiting_and_fixed_device.md#testing-spec-asserts-said-reads-record), [2026-11-12](02_waiting_and_fixed_device.md#testing-notification-recorder-keys-id-published), [2026-11-20](02_waiting_and_fixed_device.md#testing-failed-browser-test-names-said), [2026-11-21](02_waiting_and_fixed_device.md#testing-record-notifications-published-notification), [2026-11-21](02_waiting_and_fixed_device.md#testing-record-keeps-data-never-node))
- A browser test about to run out of time says how the machine stands, what the test itself waits for and what each process of its browser does. ([2026-12-25](02_waiting_and_fixed_device.md#testing-out-of-time-says-how-browser-stands))
- A script for every document goes in through `addInitScriptOnce`. ([2026-11-21](02_waiting_and_fixed_device.md#testing-script-helper-runs-document-context))
- No spec reaches the network. A context goes offline only through `goOffline`. ([2026-11-06](02_waiting_and_fixed_device.md#testing-no-spec-reaches-network-outside), [2026-11-06](02_waiting_and_fixed_device.md#testing-context-goes-offline-only-through))
- A payload for the viewer is made by `viewer-payloads.mjs`. A file with a version is served by `versioned-host.mjs`. ([2026-11-22](02_waiting_and_fixed_device.md#testing-remote-file-version-served-spec), [2026-11-21](02_waiting_and_fixed_device.md#testing-payload-spec-hands-viewer-itself))
- A count of what one component does is taken by that component's module. ([2026-12-16](02_waiting_and_fixed_device.md#testing-probe-counts-component-adds-window))
- A spec file holds tests when Playwright lists some of it. A test belongs to the file whose suite holds it. ([2026-11-06](02_waiting_and_fixed_device.md#testing-browser-spec-file-holds-tests), [2026-11-24](02_waiting_and_fixed_device.md#testing-spec-file-holds-tests-playwright), [2026-11-07](02_waiting_and_fixed_device.md#testing-test-belongs-spec-file-top))
- A walk's look holds every line, select and placeholder to one line, waits until everything is recorded, and keeps its pictures in one folder a test. ([2026-12-09](02_waiting_and_fixed_device.md#testing-walks-line-rule-covers-placeholders), [2026-11-17](02_waiting_and_fixed_device.md#testing-walk-look-holds-select-line), [2026-11-21](02_waiting_and_fixed_device.md#testing-walk-look-starts-history-recorded), [2026-11-21](02_waiting_and_fixed_device.md#testing-walk-keeps-test-pictures-folder))
- A spec waits for the page's code to have started, behind the page's style gate. ([2026-11-06](02_waiting_and_fixed_device.md#testing-carries-style-gate-dismiss-welcome))
- Names shared with R come from the table both read. ([2026-11-21](02_waiting_and_fixed_device.md#testing-viewer-channel-spec-names-obsm))

### Frames and slow renderers
- A wait on the renderer lasts as long as the renderer takes. ([2026-11-12](02_waiting_and_fixed_device.md#testing-segmented-point-stores-forces-full), [2026-11-12](02_waiting_and_fixed_device.md#testing-frustum-culling-parity-spec-gpu), [2026-11-12](02_waiting_and_fixed_device.md#testing-adaptive-level-spec-waits-landed), [2026-11-12](02_waiting_and_fixed_device.md#testing-snapshot-versus-live-spec-takes), [2026-11-12](02_waiting_and_fixed_device.md#testing-smoke-specs-budget-follows-volume))
- Frames are counted in the page by a running count, with nothing asked from the test meanwhile. ([2026-11-15](02_waiting_and_fixed_device.md#testing-spec-counts-frames-done-waits), [2026-11-15](02_waiting_and_fixed_device.md#testing-frames-counted-spec-asks-nothing), [2026-11-12](02_waiting_and_fixed_device.md#testing-observation-whether-viewer-draws-counts), [2026-11-12](02_waiting_and_fixed_device.md#testing-playing-camera-path-sampled-presented), [2026-11-19](02_waiting_and_fixed_device.md#testing-presented-layout-spec-mjs-records))
- A slide is paused and stepped. A box is measured once it has settled. ([2026-11-12](02_waiting_and_fixed_device.md#testing-sidebar-slide-sampled-pausing-stepping), [2026-11-12](02_waiting_and_fixed_device.md#testing-plot-region-beside-floating-frame))
- A test asks for as few frames, of as few pixels, as show its fault. ([2026-12-25](02_waiting_and_fixed_device.md#testing-as-few-frames-as-show-the-fault))
- Draws are told by their program, multi-draws included, and counted per animation frame. ([2026-11-18](02_waiting_and_fixed_device.md#testing-spec-counts-viewer-draw-calls), [2026-11-01](03_hosted_runners_and_engines.md#testing-specs-count-classify-draws-tell))
- A picture is sampled on a grid, not at hand-picked spots. ([2026-11-12](02_waiting_and_fixed_device.md#testing-startup-defaults-spec-samples-background))
- A failure with no dataset name says what the page believes it shows. ([2026-11-12](02_waiting_and_fixed_device.md#testing-failure-reports-empty-dataset-name))
- What an added element restyles is read from Chromium's trace. ([2026-11-19](02_waiting_and_fixed_device.md#testing-style-scope-spec-mjs-adds))

### The fixed device
- Every browser spec runs on one device: a simulated GPU timer, held rates, a held link, 4 cores and 8 GiB. It waits for a busy disk, but where a test silences the storage. A spec about the real GPU says so (`gpu: 'real'`). ([2026-11-01](02_waiting_and_fixed_device.md#testing-browser-spec-runs-fixed-device), [2026-11-06](02_waiting_and_fixed_device.md#testing-link-decoding-rate-held-too), [2026-12-25](02_waiting_and_fixed_device.md#testing-storage-wait-held-everywhere))
- The frame-cost spec asserts each verdict exactly. Its last test draws on the runner's own renderer. ([2026-11-01](02_waiting_and_fixed_device.md#testing-full-detail-frame-cost-spec), [2026-12-21](02_waiting_and_fixed_device.md#testing-last-test-full-detail-frame))
- The page measures frame cost only where the answer could change what is drawn. ([2026-11-01](02_waiting_and_fixed_device.md#testing-frame-cost-measurement-asks-frames))
- The opening's plan reads the held rate, not the page's records. ([2026-11-12](02_waiting_and_fixed_device.md#testing-opening-plan-reads-machine-held))
- A spec that needs storage that lasts asks for it (`persistentStorage`). A window without it is then a failure, and in WebKit the spec runs with one worker. ([2026-12-12](01_contract_suite.md#testing-two-kept-stores-tests-need), [2026-11-06](02_waiting_and_fixed_device.md#testing-webkit-only-spec-persistent-storage), [2026-11-15](03_hosted_runners_and_engines.md#testing-spec-expects-kept-computed-result), [2026-12-14](03_hosted_runners_and_engines.md#testing-spec-asks-storage-lasts-runs))
- Such a test empties its storage as it starts, in its new browser, never as it ends. ([2026-12-25](02_waiting_and_fixed_device.md#testing-storage-emptied-in-a-new-browser))
- The Chromium of such a spec has no HTTP cache: every answer of the test server would be filed on the disk and thrown away, and on a slow disk a worker's start waits for that. ([2026-12-24](03_hosted_runners_and_engines.md#testing-lasting-window-no-http-cache))
- No browser of a run keeps compiled shaders in files. ([2026-12-25](02_waiting_and_fixed_device.md#testing-no-shader-files))

### Comparing pixels
- Pixels are compared exactly, in every engine, with no tolerance. ([2026-11-12](03_hosted_runners_and_engines.md#testing-pixel-parity-exact-cell-mjs))
- Two frames are compared only through `untilSame`. On a hardware renderer the first comparison decides; elsewhere both sides are drawn again until they agree or the bound ends. ([2026-12-15](03_hosted_runners_and_engines.md#testing-byte-comparison-settles-compares-sides), [2026-12-16](03_hosted_runners_and_engines.md#testing-spec-compares-two-rendered-frames), [2026-12-16](03_hosted_runners_and_engines.md#testing-verdict-two-pictures-bytes-given))
- No picture kept from before a change is a fixed side: each later round makes the change again. ([2026-12-16](03_hosted_runners_and_engines.md#testing-no-picture-kept-change-fixed))
- What the two frames submitted is asserted equal first. A difference attaches both frames. ([2026-11-06](02_waiting_and_fixed_device.md#testing-two-frames-submitted-asserted-pixels), [2026-11-01](03_hosted_runners_and_engines.md#testing-pixel-difference-attaches-frames-drawn))
- Hosted macOS Firefox draws with Apple's software renderer. Two preferences reproduce it on a Mac. ([2026-12-14](03_hosted_runners_and_engines.md#testing-firefox-hosted-macos-runner-draws))
- A 2D canvas that is compared again is kept in memory. ([2026-12-20](03_hosted_runners_and_engines.md#testing-spec-compares-pictures-2d-canvas))
- Only the highlight's pulse is left when `animationCause` is `highlight` and nothing is invalidated. ([2026-11-01](03_hosted_runners_and_engines.md#testing-spec-waits-only-highlight-pulse))

### Engines, and what they do by themselves
- No WebKit runs on Windows. ([2026-10-31](03_hosted_runners_and_engines.md#testing-no-webkit-windows-nightly-dispatch))
- On a Mac, WebKit failures while macOS moves the windows name that cause. Nothing in the app changes for them. ([2026-11-12](03_hosted_runners_and_engines.md#testing-webkit-run-mac-not-used), [2026-11-13](03_hosted_runners_and_engines.md#testing-failed-webkit-test-mac-names), [2026-11-18](03_hosted_runners_and_engines.md#testing-wave-1-three-webkit-failures), [2026-11-18](03_hosted_runners_and_engines.md#testing-non-finite-pointer-event-told), [2026-11-12](03_hosted_runners_and_engines.md#testing-context-watched-trusted-pointer-event))
- Times taken through Playwright's WebKit are not the app's. A spec that bounds the page's holds runs WebKit without a driver, on a quiet scene. ([2026-11-18](03_hosted_runners_and_engines.md#testing-webkit-playwright-slows-request-made), [2026-11-12](03_hosted_runners_and_engines.md#testing-spec-bounds-how-long-main), [2026-11-12](03_hosted_runners_and_engines.md#testing-long-task-run-starts-scene))
- The page's holds are timed beside a sentinel worker, so the machine's own holds are told apart. ([2026-12-15](03_hosted_runners_and_engines.md#testing-frames-watch-times-holds-sentinel), [2026-12-20](03_hosted_runners_and_engines.md#testing-frames-watch-times-holds-sentinel-beat))
- The plain `chromium` project is software GL. The GPU is used where the machine says it has one, and by the timed specs, which refuse a software renderer. ([2026-11-07](03_hosted_runners_and_engines.md#testing-plain-chromium-project-local-reproduction), [2026-11-15](03_hosted_runners_and_engines.md#testing-compute-never-blocking-spec-mjs), [2026-12-20](03_hosted_runners_and_engines.md#testing-linux-machine-says-gpu-chromium))
- WebKit on Linux behaves as on a Mac: the focus, the keys, a late link in every run; what stands in only roughly with `CELLUCID_BROWSER_LIKE=mac`. ([2026-12-24](03_hosted_runners_and_engines.md#testing-webkit-as-on-a-mac), [2026-12-24](03_hosted_runners_and_engines.md#testing-webkit-focus-as-on-a-mac), {ref}`every difference <testing-mac-webkit>`)
- Firefox on Linux gives a text the box it has on a Mac, in every run. ([2026-12-25](03_hosted_runners_and_engines.md#testing-firefox-text-boxes-as-on-a-mac))
- On a Mac the tests' Chromium and Firefox say that they are on one, so the page waits for the key the test presses. ([2026-12-25](03_hosted_runners_and_engines.md#testing-browser-names-its-system))
- WebKit's "Apple GPU" means hardware only on an Apple platform. ([2026-12-20](03_hosted_runners_and_engines.md#testing-webkit-renderer-string-apple-gpu))
- In WebKit a navigation the test asks for is held until Playwright has seen it. ([2026-12-20](03_hosted_runners_and_engines.md#testing-webkit-navigation-test-asks-about))
- What WebKit says of the loads a left page stopped is set aside in one helper. Each engine's wording for a cancelled request is accepted. ([2026-11-01](03_hosted_runners_and_engines.md#testing-route-handler-lets-pass-error), [2026-11-01](03_hosted_runners_and_engines.md#testing-test-context-prepared-set-aside), [2026-11-12](03_hosted_runners_and_engines.md#testing-spec-accepts-engine-wording-request))
- WebKit's "ResizeObserver loop" error counts where a size watcher wrote into the page. ([2026-12-23](03_hosted_runners_and_engines.md#testing-webkit-size-watch-loops-no-watcher))
- In WebKit a page's own thread waits for its first read of `localStorage` and of `sessionStorage` until the browser's storage process answers. ([2026-12-25](03_hosted_runners_and_engines.md#testing-first-web-storage-read-waits))
- A leaving page's blob read is matched by its stack's first line. ([2026-11-06](03_hosted_runners_and_engines.md#testing-read-kept-file-last-used))
- Firefox's own instrumentation messages are left out by their source. Its emulated `cancel` never reaches the page. ([2026-12-17](03_hosted_runners_and_engines.md#testing-shared-fixture-keeps-console-messages), [2026-11-12](03_hosted_runners_and_engines.md#testing-firefox-trusted-cancel-file-input))
- A download's name is learned from a blank page, and expected as the engine saves it. ([2026-11-12](03_hosted_runners_and_engines.md#testing-name-browser-saves-download-learned), [2026-11-12](03_hosted_runners_and_engines.md#testing-linux-webkit-saves-my-report))
- Linux WebKit is not trusted with focus: the app makes a covered dialog inert. ([2026-11-12](03_hosted_runners_and_engines.md#testing-linux-webkit-not-trusted-keep))
- Where a label's tick stands is read from its transform, not from its box. ([2026-12-20](03_hosted_runners_and_engines.md#testing-spec-holds-plot-mark-category))
- The window the logo opens is refused before it opens. ([2026-11-12](03_hosted_runners_and_engines.md#testing-learn-window-asked-documentation-refused))
- The touch walk checks that the pointer is still coarse. The control walk releases a pointer lock, is bounded by its progress, and says when the page stood still. ([2026-11-13](03_hosted_runners_and_engines.md#testing-control-walk-stalls-says-how), [2026-12-15](03_hosted_runners_and_engines.md#testing-touch-geometry-walk-checks-control), [2026-11-12](03_hosted_runners_and_engines.md#testing-benchmark-readout-spec-requires-only), [2026-11-12](03_hosted_runners_and_engines.md#testing-control-walk-releases-pointer-lock))
- A worker that fails to start says why. Every context handed lost is watched. ([2026-11-12](03_hosted_runners_and_engines.md#testing-worker-fails-start-says-cause), [2026-11-12](03_hosted_runners_and_engines.md#testing-test-fixture-watches-webgl-context))
- Largest contentful paint is asked for only when it is recorded. A worker count is asked for as the pool's size plans it. ([2026-11-01](03_hosted_runners_and_engines.md#testing-analysis-density-workers-identity-spec), [2026-11-01](03_hosted_runners_and_engines.md#testing-analytics-production-spec-mjs-requires))
- Teardown retires the publication under way. Reopening with other cells sends no source to a live worker, and one failure is said once. ([2026-11-01](03_hosted_runners_and_engines.md#testing-application-teardown-retires-live-dataset), [2026-11-01](03_hosted_runners_and_engines.md#testing-reading-open-dataset-again-cells))
- The scale and never-blocking specs open the app as a deployed site. ([2026-11-16](03_hosted_runners_and_engines.md#testing-scale-never-blocking-specs-open))

### CI: shards, servers and time
- A push runs what only GitHub's machines show and is answered within about 20 minutes; a night asks what the push was not asked, on 20 machines and within 90 minutes, and nothing of a commit whose night has ended; Sunday's asks the whole matrix. ([2026-12-24](04_build_code_cache_and_tools.md#testing-three-tiers), [2026-12-25](04_build_code_cache_and_tools.md#testing-a-night-asks-the-rest), [2026-12-25](04_build_code_cache_and_tools.md#testing-a-night-once-a-commit), [2026-12-25](04_build_code_cache_and_tools.md#testing-machines-of-a-night))
- A push asks for three Macs, which run their set of specs and the contracts that ask something of the machine. ([2026-12-24](04_build_code_cache_and_tools.md#testing-three-macs-a-push))
- A push of the Python or the R package asks for one Mac; the rest run in their nightly. ([2026-12-24](04_build_code_cache_and_tools.md#testing-siblings-one-mac-a-push))
- macOS and Windows are asked what the system decides, on a push and at night, and each browser there only what it decides for that browser. ([2026-12-24](04_build_code_cache_and_tools.md#testing-system-sets), [2026-12-25](04_build_code_cache_and_tools.md#testing-what-a-system-decides), [2026-12-25](04_build_code_cache_and_tools.md#testing-what-windows-decides))
- A run tests one state of each sibling, read once. Its last job says what is not green and what is new since the night before. ([2026-12-24](04_build_code_cache_and_tools.md#testing-siblings-read-once), [2026-12-24](04_build_code_cache_and_tools.md#testing-last-job-reads-the-run))
- A browser process lives for six files and forty tests at most, on Windows for longer. Files that stress the GPU run last, each alone. ([2026-11-12](03_hosted_runners_and_engines.md#testing-bounded-runner-bounds-browser-life), [2026-11-12](03_hosted_runners_and_engines.md#testing-host-native-gpu-service-degrades), [2026-11-12](03_hosted_runners_and_engines.md#testing-test-weight-divides-shard-files))
- The parts of the browser suite, the smoke specs and the viewers job's specs among them, are even in time, by the seconds each spec takes on GitHub's machines. A contract holds only that they hold every spec. ([2026-12-24](04_build_code_cache_and_tools.md#testing-parts-by-measured-minutes), [2026-12-24](04_build_code_cache_and_tools.md#testing-smoke-and-viewers-by-seconds))
- Ports are probed first. Each run has its own ports and output folder, so two runs share a machine. ([2026-11-12](03_hosted_runners_and_engines.md#testing-bounded-runner-probes-loopback-ports), [2026-11-12](03_hosted_runners_and_engines.md#testing-two-browser-test-runs-share))
- A failed run's folder stays until someone removes it by hand. A setup clears only folders named as runs. ([2026-11-20](03_hosted_runners_and_engines.md#testing-browser-run-results-go-named), [2026-12-15](03_hosted_runners_and_engines.md#testing-run-setup-clears-only-folders))
- The test server survives what a client does to it. ([2026-11-12](03_hosted_runners_and_engines.md#testing-browser-test-server-survives-client))
- The engines' system libraries are fetched with a speed floor. No job depends on a service it does not need. ([2026-11-12](03_hosted_runners_and_engines.md#testing-linux-ci-runner-engine-libraries), [2026-12-16](03_hosted_runners_and_engines.md#testing-no-ci-job-web-python))
- The control walk is a job of its own, in six shares filled by the seconds its tests take. ([2026-11-13](03_hosted_runners_and_engines.md#testing-control-walk-job-browser-leaves), [2026-11-18](03_hosted_runners_and_engines.md#testing-control-walk-analysis-section-walked), [2026-12-24](03_hosted_runners_and_engines.md#testing-control-walk-by-seconds))
- A test that compares a time with a price or a limit carries `@alone` and runs only in the alone set. No test a hosted machine runs compares a time: it counts work. ([2026-11-18](03_hosted_runners_and_engines.md#testing-browser-test-compares-time-price), [2026-12-24](03_hosted_runners_and_engines.md#testing-hosted-test-counts-work))
- The viewers job runs in parts the browser specs, what reads the files with Python and R, and Suo, which a push leaves out. `@suo` marks the tests that open Suo whole. ([2026-12-24](04_build_code_cache_and_tools.md#testing-viewers-job-thirds), [2026-12-10](04_build_code_cache_and_tools.md#testing-test-opens-suo-full-size), [2026-12-05](04_build_code_cache_and_tools.md#testing-ci-viewers-job-runs-two))
- CI's contracts read the workflow as data. ([2026-12-10](04_build_code_cache_and_tools.md#testing-ci-contracts-read-test-yml))
- Every browser run ends by its own limit, 5 minutes before its step's. A job's bound is the sum of its steps' limits. ([2026-12-22](04_build_code_cache_and_tools.md#testing-browser-run-ci-ends-limit))
- The contract suite runs in three parts a system, each bounded at 45 minutes. A hang is found long before, by the runner's 5 minutes without a finished test. ([2026-12-24](04_build_code_cache_and_tools.md#testing-contracts-in-three-parts), [2026-12-14](03_hosted_runners_and_engines.md#testing-node-job-bound-45-minutes))
- The viewer job checks out the whole sample catalog. A missing sample fails where siblings are required. ([2026-12-14](03_hosted_runners_and_engines.md#testing-viewer-job-checks-out-whole))

### Build, bundles and the code cache
- A push puts nothing live. A commit of `main` goes live after its tests and, where it raised the viewer protocol, after the package that speaks it is on PyPI. The site only goes forward by itself, and says which commit it serves. ([2026-12-22](04_build_code_cache_and_tools.md#testing-site-goes-live-after-tests), [2026-12-22](04_build_code_cache_and_tools.md#testing-each-deploy-run-asks-whole-question), [2026-12-22](04_build_code_cache_and_tools.md#testing-site-says-commit-it-serves))
- The site serves every file of the commit but `.github/`. ([2026-12-22](04_build_code_cache_and_tools.md#testing-site-serves-whole-commit))
- A page runs its sources only where a server of the working tree marked it. Every other page runs bundles named by their content. ([2026-10-25](04_build_code_cache_and_tools.md#testing-served-name-localhost-127-0), [2026-11-12](04_build_code_cache_and_tools.md#testing-deployed-runs-bundle-module-graph), [2026-12-20](04_build_code_cache_and_tools.md#testing-runs-sources-starts-workers-theirs))
- An external module of the page bundle imports only externals. ([2026-11-12](04_build_code_cache_and_tools.md#testing-external-module-bundle-imports-nothing))
- A worker's bundle keeps its names and loses only comments and whitespace. The page bundle is minified whole. ([2026-12-20](04_build_code_cache_and_tools.md#testing-worker-bundle-modules-code-without))
- The page's start is about a dozen files of like size, divided by the build, and holds no part the app asks for on demand. ([2026-12-24](04_build_code_cache_and_tools.md#testing-start-divided-into-few-files))
- A page that outlived its build says **Cellucid has been updated**, with **Reload**. ([2026-10-23](04_build_code_cache_and_tools.md#testing-outlived-build-says-cellucid-updated))
- One module says that the page is being left. A load or a worker that fails meanwhile is held, and work the app starts by itself waits. ([2026-11-13](04_build_code_cache_and_tools.md#testing-load-app-code-fails-beforeunload), [2026-11-22](04_build_code_cache_and_tools.md#testing-rule-load-fails-being-left), [2026-11-22](04_build_code_cache_and_tools.md#testing-work-app-starts-schedule-waits), [2026-12-25](04_build_code_cache_and_tools.md#testing-app-says-it-leaves-for-another-site))
- A worker that ends unheard is heard through a Web Lock, and fails what waits on it. A pool whose script cannot load says why, and the next run starts a new one. ([2026-12-21](04_build_code_cache_and_tools.md#testing-worker-ends-no-event-browser), [2026-11-22](04_build_code_cache_and_tools.md#testing-pool-worker-script-cannot-load))
- Cellucid opens with no network after one visit. The network's answer comes first; the kept page only when there is none. ([2026-11-13](04_build_code_cache_and_tools.md#testing-names-startup-files-code-cache), [2026-10-31](04_build_code_cache_and_tools.md#testing-code-cache-not-answer-navigation), [2026-12-22](04_build_code_cache_and_tools.md#testing-cellucid-opens-no-network-visit))
- A file enters the code cache only by name, from its own build's page. Other builds' caches are removed each time. ([2026-12-22](04_build_code_cache_and_tools.md#testing-file-enters-code-cache-only))
- A kept file is answered as it is stored, never read through the service worker. ([2026-12-24](04_build_code_cache_and_tools.md#testing-kept-file-answered-as-stored))
- A worker's script in the cache declares an embedder policy. The code cache is registered at an address naming its own bytes. ([2026-11-15](04_build_code_cache_and_tools.md#testing-worker-script-leaves-code-cache))
- The browser suite runs with and without the isolation headers. ([2026-11-15](04_build_code_cache_and_tools.md#testing-browser-suite-runs-served-either))
- Every WebKit a run starts has its home in the run's scratch folder. ([2026-12-09](04_build_code_cache_and_tools.md#testing-webkit-run-starts-given-home))

### The documentation's capture tool
- What the picture does not show is reached through actions. What it shows being done is done with the pointer. ([2026-12-10](04_build_code_cache_and_tools.md#testing-state-picture-not-show-being), [2026-12-10](04_build_code_cache_and_tools.md#testing-picture-shows-being-done-pointer), [2026-12-10](04_build_code_cache_and_tools.md#testing-cut-pictured-line-drawn-pointer), [2026-12-10](04_build_code_cache_and_tools.md#testing-step-picture-needs-show-done))
- The pointer and an open list are drawn by the tool. A result is cropped from its header to its diagnostic. ([2026-12-10](04_build_code_cache_and_tools.md#testing-pointer-drawn-element-computed-cursor), [2026-12-10](04_build_code_cache_and_tools.md#testing-result-plot-cropped-header-diagnostic))
- Clusters are named by all of a population's markers. The private-folder helper is shared with the specs. ([2026-12-10](04_build_code_cache_and_tools.md#testing-pbmc-clusters-named-how-high), [2026-12-10](04_build_code_cache_and_tools.md#testing-side-private-folder-helper-module))

### Measuring scripts and the scale run
- A measuring script launches its browser through `scripts/lib/browser-launch.mjs`, records the renderer, and refuses a software one unless told. ([2026-11-12](04_build_code_cache_and_tools.md#testing-measuring-script-launches-browser-through))
- The scale run launches its own browser, fails at once when the app says an opening failed, and finds the cost model through the import map. ([2026-11-12](04_build_code_cache_and_tools.md#testing-scale-run-launches-browser-itself), [2026-11-12](04_build_code_cache_and_tools.md#testing-scale-run-fails-opening-app), [2026-11-12](04_build_code_cache_and_tools.md#testing-scale-run-finds-analysis-cost))
- Its store server answers a suffix range as a host does, and its host holds the file in memory. ([2026-11-12](04_build_code_cache_and_tools.md#testing-scale-run-store-server-answers), [2026-11-19](04_build_code_cache_and_tools.md#testing-scale-spec-workflow-walk-datasets))
- The variable link models the owner's own connection. A local read is never counted free. Each origin's HTTP version is asked without blocking. ([2026-11-12](04_build_code_cache_and_tools.md#testing-public-link-run-asks-origin), [2026-11-12](04_build_code_cache_and_tools.md#testing-variable-link-models-owner-connection), [2026-11-12](04_build_code_cache_and_tools.md#testing-efficiency-floor-run-local-read))
- A red frame or time in Firefox or WebKit is read against the same page with no driver. ([2026-11-21](04_build_code_cache_and_tools.md#testing-frame-time-memory-row-scale))
- The frame bar is on main-thread frames where the engine says them, and on the gaps between frames elsewhere. ([2026-12-05](04_build_code_cache_and_tools.md#testing-scale-spec-frame-bar-main))

## What it does now

1. **Three suites.** `npm test` runs every contract file of `tests/` under the
   Node.js test runner (`scripts/run-web-tests.mjs`); `npm run test:browser`
   runs the Playwright specs of `tests/browser/`; `npm run test:worker-bundle`
   checks that the community-annotation Worker bundles. CI runs the contracts
   on three operating systems (Node 26), and the specs in three
   engines.
2. **The contract runner bounds progress, not duration.** Each file runs in a
   worker thread of the runner's process, or in a process group of its own
   when it asks for one (`tests/helpers/process-of-its-own.mjs`), and is
   stopped only after finishing no test for 5 minutes. Every file's thread or
   process is started with a network guard that refuses any host but this
   machine's loopback, and with a scratch folder of its own (`TMPDIR`), removed
   when the file ends, however it ends.
3. **A contract waits for an event and counts work.** No fixed pause stands
   for a delivery, no clock threshold stands for a cost, and a test whose
   assertions follow from a plan holds the machine's measured rates
   (`assets/js/utils/machine.js`, `tests/helpers/machine-at-rest.mjs`).
4. **Every browser spec runs on a fixed device** (`tests/browser/helpers/device.mjs`):
   a simulated GPU timer, held machine rates, a held link, 4 cores and 8 GiB.
   The suite runs with one worker. Only on a hosted machine does a test that
   failed run again, alone.
5. **A spec waits for the product's state.** Fixed sleeps, counted waits,
   `setOffline(true)` outside its helper and leaving-document handlers in a
   spec are each refused by a contract test that reads the specs' sources.
6. **Every context is watched** for a response from outside this machine
   (`outside-requests.mjs`) and for a click whose press and release a layout
   change split (`split-clicks.mjs`).
7. **Pixels are compared exactly in every cell**, after the inputs of the
   two frames and what they submitted to the GPU are asserted equal
   (`tests/browser/helpers/pixel-parity.mjs` allows no tolerance); while the
   two differ, each side that can be drawn again is drawn again, until they
   are the same bytes or the suite's expect bound runs out
   (`settled-frame.mjs`, settle then compare). Hosted
   macOS Firefox (Apple's software OpenGL renderer) draws less, for time, and
   says so where it does (`tests/browser/helpers/hosted-gl.mjs`); what it
   draws it compares exactly.
8. **Shards are planned before they run.** The bounded runner
   (`scripts/run-browser-shard-bounded.mjs`) lists what it will pass to
   Playwright and refuses a selection other than the plan.
9. **Every page runs a content-addressed bundle but the working tree's own.**
   A page a server of the working tree marked as its own runs its sources; any
   other, a package's viewer included, runs the page bundle and starts every
   worker from a bundle, each named by its content hash. A
   page that outlived its build says so and offers **Reload**; the code cache
   answers a visit from the worker ({ref}`testing-decisions-build`), a worker's
   script under an embedder policy ({doc}`../39_decisions_cross_origin_isolation`).
10. **The browser suite runs with the application served either way**:
    under the isolation headers a host may send, or without them
    ({ref}`browser-suite-served-either-way`).
11. **A failed browser test says what its pages said.** Every context a test
    uses records every notification its pages show, with each state it went
    through, and every console and page error; a failed test names them beside
    the startup phase, and its artefacts outlive the next run in its slot
    (`tests/browser/helpers/what-pages-said.mjs`, `run-results.mjs`). One about
    to run out of time says how the machine and its browser's processes stand
    (`stood-still.mjs`).

## The pages

| Page | What it holds |
|---|---|
| {doc}`The contract suite <01_contract_suite>` | The runners of the web app's, Python's and R's tests, their tiers and bounds; the rules a contract file holds |
| {doc}`Waiting for state and the fixed device <02_waiting_and_fixed_device>` | What a browser spec waits for, what the page still has under way, waits that follow the renderer's speed, the fixed device |
| {doc}`Hosted runners and engines <03_hosted_runners_and_engines>` | What the runners and the engines do by themselves, comparing pixels; shards, ports and servers |
| {doc}`The build, the code cache and the tools <04_build_code_cache_and_tools>` | The build, the bundles and the code cache; a browser run's scratch folder; the documentation's capture tool; the measuring scripts and the scale run; CI's shard count and its viewers job |
| {doc}`Measurements and known limits <measurements>` | What was measured, what was tried and taken out, what is still open |
| {doc}`Superseded decisions <superseded>` | Each decision a later one overtook whole, as it stood |

## Where the code and tests live

| Concern | Module(s) | Tests |
|---|---|---|
| The contract runner (each file the entry module of a worker thread, or of a process in a group of its own where it asks for one; the progress bound; the network guard; the order of its files and how many fit in its memory) | `cellucid/scripts/run-web-tests.mjs`, `cellucid/scripts/lib/test-durations.mjs`, `cellucid/scripts/lib/test-memory.mjs`, `cellucid/scripts/test-thread-preload.cjs`, `cellucid/scripts/test-stall.mjs`, `cellucid/scripts/network-guard-preload.mjs`, `cellucid/tests/helpers/process-of-its-own.mjs`, `cellucid/tests/helpers/sync-child.mjs`, `cellucid/tests/helpers/real-network.mjs` | `cellucid/tests/web-test-runner-contract.test.mjs`, `cellucid/tests/network-guard-contract.test.mjs` |
| Waiting and time in contracts | `cellucid/tests/helpers/until.mjs`, `cellucid/tests/helpers/virtual-time.mjs`, `cellucid/tests/helpers/teardown.mjs`, `cellucid/scripts/slow-delivery-preload.mjs` | (used by the suite) |
| The machine's measured rates and their holds | `cellucid/assets/js/utils/machine.js`, `cellucid/tests/helpers/machine-at-rest.mjs` | `cellucid/tests/machine-seam-contract.test.mjs` |
| Counting work | `cellucid/tests/helpers/block-counts.mjs` | `cellucid/tests/community-annotation-worker-cpu-contract.test.mjs`, `cellucid/tests/kept-parts-contract.test.mjs`, `cellucid/tests/formats-io-contract.test.mjs` |
| The fixed device | `cellucid/tests/browser/helpers/device.mjs`, `cellucid/tests/browser/helpers/test.mjs`, `cellucid/assets/js/workers/worker-script.js` (`handToWorkers`) | `cellucid/tests/browser/held-machine.spec.mjs`, `cellucid/tests/browser/full-detail-frame-cost.spec.mjs` |
| Waiting in a contract test | `cellucid/tests/helpers/until.mjs`, `cellucid/tests/helpers/virtual-time.mjs` (`settle`, `virtualTime`, `onTimers`, `onClock`), `cellucid/tests/helpers/settles.mjs` (`outcomeOf`, `staysPending`), `cellucid/tests/helpers/engine-events.mjs` (`promiseJobsRun`, `stallingFill`) | `cellucid/tests/fixed-waits-contract.test.mjs` |
| Waiting for the page | `cellucid/tests/browser/helpers/dataset-ready.mjs` (`waitForPageAtRest`, `whenActionsDone`, `whenRecorded`), `cellucid/tests/browser/helpers/panels.mjs` (`openCollapsedPanels`), `cellucid/tests/browser/helpers/style-transitions.mjs` (`settleStyleTransitions`), `cellucid/tests/browser/helpers/session-files.mjs` (`outsideChangeSteps`), `cellucid/tests/browser/helpers/state-history.mjs` (`waitForHistory`), `cellucid/tests/browser/helpers/dataset-loading.mjs`, `cellucid/tests/browser/helpers/selection-gesture.mjs`, `cellucid/tests/browser/helpers/offline.mjs` | `cellucid/tests/fixed-waits-contract.test.mjs`, `cellucid/tests/browser-spec-counted-waits-contract.test.mjs`, `cellucid/tests/unseen-steps-contract.test.mjs`, `cellucid/tests/browser-spec-offline-contract.test.mjs` |
| Watchers on every context | `cellucid/tests/browser/helpers/outside-requests.mjs`, `cellucid/tests/browser/helpers/split-clicks.mjs`, `cellucid/tests/browser/helpers/leaving-document.mjs`, `cellucid/tests/browser/helpers/size-watch-loops.mjs` | `cellucid/tests/browser/split-clicks.spec.mjs`, `cellucid/tests/browser/size-watch-loops.spec.mjs`, `cellucid/tests/browser-leaving-document-contract.test.mjs` |
| Pixels and GPU submissions | `cellucid/tests/browser/helpers/gl-submissions.mjs`, `cellucid/tests/browser/helpers/hosted-gl.mjs`, `cellucid/tests/browser/helpers/settled-frame.mjs` | `cellucid/tests/browser/segmented-point-stores.spec.mjs`, `cellucid/tests/browser/lod-rank-order-resize.spec.mjs`, `cellucid/tests/browser/unplaced-cells.spec.mjs` |
| The style gate | `cellucid/index.html` (`CELLUCID_STYLE_GATE`) | `cellucid/tests/browser/style-gate.spec.mjs`, `cellucid/tests/startup-code-graph-contract.test.mjs` |
| The test sets (core, smoke, alone, macOS and Windows) | `cellucid/scripts/test-suites.mjs` (`CORE_CONTRACT_TESTS`, `BROWSER_ALONE_TAG`), `cellucid/scripts/lib/system-specs.mjs` (`SYSTEM_SPECS`), `cellucid/playwright.config.mjs` (`CELLUCID_BROWSER_SET`) | `cellucid/tests/test-suites-contract.test.mjs`, `cellucid/tests/system-specs-contract.test.mjs`, `cellucid/tests/browser-listings-contract.test.mjs` |
| Exports and members | `cellucid/tests/helpers/module-exports.mjs` | `cellucid/tests/module-exports-contract.test.mjs` |
| What a failed browser test says, and its kept artefacts | `cellucid/tests/browser/helpers/what-pages-said.mjs` (`notificationsShown`, `notificationsMark`, `whenNotified`), `cellucid/tests/browser/helpers/stood-still.mjs`, `cellucid/tests/browser/helpers/run-results.mjs`, `cellucid/tests/browser/helpers/test.mjs`, `cellucid/playwright.config.mjs` | `cellucid/tests/browser-what-pages-said-contract.test.mjs`, `cellucid/tests/browser-stood-still-contract.test.mjs` |
| Init scripts of the browser helpers | `cellucid/tests/browser/helpers/init-scripts.mjs` (`addInitScriptOnce`) | `cellucid/tests/browser-init-scripts-contract.test.mjs`, `cellucid/tests/browser-what-pages-said-contract.test.mjs` |
| Viewer payloads a spec builds | `cellucid/tests/browser/helpers/viewer-payloads.mjs` (`viewerData`, `keptViewConfig`, `edgePayloadOf`) | the specs that hand the viewer a payload (`camera-defaults`, `lod-rank-order-resize`, `viewer-terminal-disposal` among them) |
| Shards and repeats | `cellucid/scripts/run-browser-shard-bounded.mjs`, `cellucid/scripts/run-browser-specs-repeat.mjs`, `cellucid/scripts/lib/browser-parts.mjs`, `cellucid/scripts/measure-browser-specs.py`, `cellucid/playwright.config.mjs` | `cellucid/tests/browser-parts-contract.test.mjs`, `cellucid/tests/browser-listings-contract.test.mjs` |
| Ports and origins | `cellucid/scripts/browser-test-ports.mjs`, `cellucid/tests/browser/helpers/origins.mjs`, `cellucid/scripts/serve-browser-tests.mjs` | `cellucid/tests/browser-test-port-contract.test.mjs` |
| The workflow | `cellucid/.github/workflows/test.yml`, `cellucid/scripts/install-linux-engine-libraries.mjs` | `cellucid/tests/ci-sibling-checkouts-contract.test.mjs`, `cellucid/tests/linux-engine-libraries-contract.test.mjs` |
| Build, deployment and the code cache | `cellucid/scripts/generate-web-asset-inventory.mjs`, `cellucid/scripts/build-worker-bundles.mjs`, `cellucid/scripts/build-page-bundle.mjs`, `cellucid/service-worker.js`, `cellucid/assets/js/workers/worker-script.js` | `cellucid/tests/worker-bundles-contract.test.mjs`, `cellucid/tests/web-asset-inventory-contract.test.mjs`, `cellucid/tests/code-cache-contract.test.mjs`, `cellucid/tests/browser/code-cache.spec.mjs`, `cellucid/tests/browser/deploy-skew.spec.mjs` |
| What goes live, and when | `cellucid/.github/workflows/deploy.yml`, `cellucid/scripts/deploy-decision.mjs` | `cellucid/tests/deploy-after-tests-contract.test.mjs` |
| The released package beside the page | `cellucid/scripts/check-released-package.mjs`, `cellucid/scripts/check-released-package.py` | `cellucid/tests/released-package-contract.test.mjs` |
| The measuring scripts | `cellucid/scripts/lib/browser-launch.mjs`, `cellucid/scripts/efficiency-floor/` | `cellucid/tests/browser-launch-contract.test.mjs` |
| Engine and main-thread helpers | `cellucid/tests/browser/helpers/unattached-webkit.mjs`, `cellucid/tests/browser/helpers/navigation-hold.mjs`, `cellucid/tests/browser/helpers/served-fixture.mjs`, `cellucid/tests/browser/helpers/non-finite-pointer-events.mjs`, `cellucid/tests/browser/helpers/file-chooser-cancel.mjs`, `cellucid/tests/browser/helpers/downloads.mjs`, `cellucid/tests/browser/helpers/control-walk.mjs` | `cellucid/tests/browser/analysis-no-long-tasks.spec.mjs`, `cellucid/tests/browser/file-chooser-cancel.spec.mjs`, `cellucid/tests/browser-responsiveness-fixture-contract.test.mjs` |
| The test server, its ports and how it serves the application (under the isolation headers or without) | `cellucid/scripts/serve-browser-tests.mjs`, `cellucid/scripts/browser-test-ports.mjs`, `cellucid/tests/browser/helpers/isolation.mjs` | `cellucid/tests/browser-test-port-contract.test.mjs`, `cellucid/tests/browser-test-server-survival-contract.test.mjs` |

## Related pages

- {doc}`../14_testing_ci_and_release_process`: how to run and write tests.
- {doc}`../28_decisions_rendering_layers`: the frame-cost measurement, the draw
  order as an input of the picture, hosted GL speeds.
- {doc}`../23_decisions_partial_reading`: the plans a held machine keeps still.
- {doc}`../33_decisions_actions_domains_and_history`: all of a write or none
  when a tab closes.
- {doc}`../35_decisions_interface`: controls that stay put under the pointer, and the
  page's side of the style gate.
- {doc}`../03_build_run_and_deployment`: the build and the code cache.
- {doc}`../13_debugging_playbook`.

```{toctree}
:maxdepth: 1
:hidden:

01_contract_suite
02_waiting_and_fixed_device
03_hosted_runners_and_engines
04_build_code_cache_and_tools
measurements
superseded
```
