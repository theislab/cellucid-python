# Decision record: testing, measurements and known limits

What was measured for the decisions on testing, hosted runners, the build and the code cache, and what is still open.
The rules in force, each linked to its row, are in {doc}`the index <index>`, which also says how paths, run numbers and
dates are written here.

## Measurements that justify it

**Hosted GL** (GitHub-hosted runners; measured on run 41213981681, the push
of 2026-10-31, and the nightly runs before it, unless a row names another).
The per-engine times of a 1024² fragment pass, measured 2026-10-21, are in
{doc}`../28_decisions_rendering_layers` ("macOS Firefox CI GL").

| What | Where | Measured |
|---|---|---|
| A draw of 262,144 points | Linux, WebKit (behind the masked name "Apple GPU", at llvmpipe's speed) | 30 ms |
| Any frame at 1280 × 720, whatever it draws | macOS Firefox, `smoke-dataset-switch.spec.mjs` trace, nightly run 41269083996 | 1.5 to 5 s (a test's two-frame waits 3 to 10 s each) |
| One `getError()` read (it waits for the GPU) | same trace | 3 to 8 s |
| A smoke density splat of 8 to 300 cells | same trace | 2 to 6 s |
| The cloud noise at its smallest size (32³), already paced by fences and sized by the GPU's speed (`gpu-noise-generator.js`) | same trace | 31 s, once |
| A 1024² fragment pass | Firefox on the hosted macOS runner (Apple's software OpenGL renderer, [the 2026-12-14 row](03_hosted_runners_and_engines.md#testing-firefox-hosted-macos-runner-draws)) | 55 to 69 s, where Metal on the same runner takes 22 ms and software GL on Linux and Windows 0.3 to 1.8 s: about 2,500 times slower than Metal |
| A control of the control walk with the velocity overlay flowing or smoke animating | the runners' software GL | 15 to 25 s, nearly all of it the page's frames, where a GPU takes under one (a frame took about half a second; a fixed budget of 20 s a control failed two runs) |

On macOS Firefox the per-frame cost is per pixel, not per cell: no automatic
choice the page has (level of detail, culling, the noise batch size) can
lower it.

**What specs waited for on slow renderers** (hosted runners; a run number or a day names the run where the comment gave one).

| What | Where and when | Measured |
|---|---|---|
| `segmented-point-stores` with 60,000 points | Hosted macOS Firefox | over ten minutes a test, so it draws 12,000 points (three segments) |
| One comparison of the plot-occlusion check (a full-viewport screenshot at device scale factor 2 and a read-back of the plot) | Hosted macOS Firefox | 36 s, with no mismatch found, after a fixed fifteen-second poll had expired; a full-size surface per source cost seconds of main-thread work |
| The plot-occlusion check at density 2, 1440 × 900 (5.2 million pixels a frame) | Hosted macOS Firefox, the night of 2026-12-25 | Opening 35 s, the press that undocks 19.5 s, the screenshot 15.5 s, the comparison not done after 14 s |
| The drags of `history-keys` at density 1, 1440 × 1000 (1.4 million pixels) | The same | Opening the same dataset 3.7 s; a move of the pointer 1.5 to 2.7 s, so a drag of six moves 9 to 15 s |
| A screenshot, and one with its comparison, of the plot-occlusion check at density 2 → 1 | Firefox with software GL on three processors of an EPYC node, 8 of each | 329 → 164 ms and 461 → 198 ms (medians) |
| A frame, a click and a screenshot of `reduced-motion-camera-path` | Hosted macOS Firefox | about 3 s, 9 s and 6 s; the case without a preference had done all its work, final camera read back, at 95 s of a 90 s budget |
| A frame with the backdrop look moving (`graphics-context-restore`) | Hosted macOS Firefox, a nightly run | about a minute (a 1024 by 1024 pass of 55 to 69 s), so the look's fade-in (0.35 s of frames) outlasted any wait |
| A capture right after a context restore | Hosted macOS Firefox; Linux WebKit | The frame after a restore is the pulse of the frames before the loss, so one capture could stand on one side for the other: a pixel off by one (green 214 against 213) on macOS Firefox, and Linux WebKit read every pixel back as 0 when the capture was taken 255 ms before the first frame was drawn |
| A frame of software GL | A hosted runner; macOS Firefox | about a second; about five seconds (`browser-spec-counted-waits-contract.test.mjs`) |
| The tests of `presented-layout.spec.mjs` | macOS Firefox runners, software GL | 70 to 95 s each against the 90 s default; the file's budget is 240 s |
| The volume and the noise of a smoke dataset switch | Software GL; hosted macOS Firefox | 5 s a round; 45 s a round (a budget of 50 s) |
| Showing a cell, on the fixture device | Held (`open-cells-in-place.spec.mjs`) | 2 ms a cell: 2,000 cells take 4 s. The first count of open cells sampled once a frame was 992 on hosted Linux and macOS WebKit, the step after a first view of about 500 |
| The default samples of `snapshot-split-vbo-rendering.spec.mjs` (seven wall-clock and five GPU-timer samples of 32 draws per path) | A software rasterizer | about 85 of the spec's 120 s; a default run takes the fewest that pair each path, and `CELLUCID_SNAPSHOT_GPU_BENCH_SAMPLES` asks for more |
| Full-detail frame cost on a busy page (run 41307458156) | Linux Chromium | A fence polled late put the frame of every cell between 174 and 324 ms and the frame with the choice on between 150 and 174 ms; and a 2D view at full framing measured 721 ms with culling against 438 ms without, on software GL |

**What the browsers do themselves** (Playwright and the engines under it).

| What | Where and when | Measured |
|---|---|---|
| A page script a fixture installs for every window (`context.addInitScript`) | WebKit 27.2, 2026-11-15 | In a window a page that is not isolated opened on its own site, a script that defines a property that cannot be redefined threw "Attempting to change value of a readonly property." (`helpers/non-finite-pointer-events.mjs`): the script had already run on that window object, which fits a window kept from the empty page it starts on to the page it goes to. Defining the property once ended it there (3 specs), but the fault was a class: the notification recorder brought it back in 2026-11 (3 specs again), and the lost-context, download, device and split-click scripts wrapped or listened twice in such a window. Every helper's context script now runs once a window or once a document (`init-scripts.mjs`), by what it patches. Not seen in Chromium or Firefox, nor in a window an isolated page opened |
| The main thread held during an analysis run (both flows), with Playwright attached and without | Linux WebKit on the CI runners (ubuntu-latest, 4 cores), same page and build, two rounds | 84 to 115 ms attached, 10 to 16 ms without. 15 MB fetched by a bare worker in one request: up to 29 ms attached, 19 ms without; 15 parallel 1 MB requests: up to 86 ms attached (115 ms without a timer or a worker message), 7 ms without. No app task on the page took over 3 ms (every worker message, timer and frame instrumented); starting the analysis workers from their bundles instead of their sources changed nothing (49 and 54 ms attached). On macOS neither mode holds the page over 13 ms. Linux WebKit composites in software and its frames came 106 to 461 ms apart (233 ms with nothing but the run on the page), while Chromium on the same runners reported no long task |
| One 15 MB read, the inspector of Playwright's WebKit | Linux CI runners | held the page's main thread 50 to 64 ms where the same build without the inspector took 20 ms or less |
| A routed (`page.route`) 16 MiB body | WebKit | held the page about 250 ms through a worker's fetch with no application code involved, and about 185 ms on a dataset's first gene read, once per dataset; the same file over HTTP held it for none; Chromium showed nothing |
| Stopped loads of a document being left | Hosted Linux WebKit; macOS WebKit | after a session was saved and `page.goto` came 20 ms later, lazy imports (`formats/zip/crc32.js`, a worker's `formats/io/*`) were reported 19 to 34 ms after the navigation began. A page that turned culling on 190 ms before `page.goto` still loaded its spatial-tree worker's modules (`rendering/shader-quality.js`, `utils/radix-order.js`), reported 19 ms after it began. On macOS, leaving a page 10 to 24 ms after it started that worker, the modules were reported 4 to 12 ms after the navigation began, always before it returned. A worker the page ends with `terminate()` while its modules load reports nothing |
| A visit closed the moment its reads ended (`kept-parts.spec.mjs`) | Firefox under load | fetched the last range again in 1 GET of 12, a harmless cost of reads that never wait to be kept |
| Every count of the page (listeners, abort controllers, intervals, workers, WebGL objects, observers) between rounds of the same dataset (`day-of-use-lifecycle.spec.mjs`) | 2026-11-11 | equal from the fourth round on; the heap grew only by compiled code and the browser's own performance timeline. Fences and timer queries (`WebGLSync`, `WebGLQuery`) are not counted: a fence was present after one round and not the round before with nothing else differing |
| Hosted Ubuntu runners' package pool | 2026-11-06; runs 42274413675 (Linux WebKit, 8 of 8) and 42275099689 (Linux Chromium, 5 of 8), and runs 42180485733 and 42262565061 before them | About one runner in twenty-four got a 30 to 50 kB/s connection to azure.archive.ubuntu.com's package pool, while the same runner had fetched the package index from the same mirror at 13 MB/s seconds earlier and every other runner of the run fetched the same packages in 8 to 36 s. Every run of 48 Linux browser jobs lost one to the 10-minute step bound |
| A WebKit that ran on past its fortieth test | 2026-11-01, runs of 127 and 210 tests | stopped answering a new page's first navigation (no request made in 90 s), at tests 52 to 192. The test count was not the cause: the same hang came within a browser's first 40 tests, and it is the provisional-load race the navigation hold guards against |
| NCBI's outage (what `host-faults.spec.mjs` reproduces) | 2026-10-31 | HTTP 500 and 403 for every file under `/geo/` |

**The contract runner's bound** (Web contracts run 42334181105, ubuntu-latest, Node 22).

| What | Measured |
|---|---|
| The suite on that runner, against every other | 18.7 minutes against 3.5 to 5.5 |
| A `formats-decode-pool` test | 101 s there, 19.7 s on the others |
| A bound of 120 s a file | failed four files that were all making progress |

**The development loop on one node of the HPC** (2026-12-20: Slurm jobs of 8 to 64
CPUs on AMD EPYC 9745 nodes, each CPU a hardware thread, so 64 CPUs are 32 cores;
other jobs on the same nodes). Each is the range of three runs in a row.

| Command | CPUs | Time |
|---|---|---|
| `npm run test:core` | 8 | 26 to 31 s |
| `npm run test:core` | 32 | 18.2 to 19.1 s, median 18.6 s of five runs |
| `npm test` | 8 | 379 to 387 s |
| `npm test` | 32 | 132 to 136 s |
| `npm test` | 64 | 102 to 107 s |
| `python -m pytest -m core` | 8 | 31 to 35 s |
| `python -m pytest -m core` | 32 | 29 to 31 s |
| `python -m pytest` | 8 | 88 to 102 s |
| `python -m pytest` | 16 | 68 to 72 s |
| `python -m pytest` | 32 | 52 to 56 s |
| `Rscript tools/test-core.R` | 8 | 77 to 85 s |
| `Rscript tools/test-core.R` | 16 | 79 to 83 s |
| `Rscript tools/test.R` (every file) | 8 | 109 to 122 s |
| `Rscript tools/test.R` | 32 | 97 to 99 s |

What bounds each: `npm test` on 8 CPUs the sum of its files over 7
slots; on 32 and 64 CPUs its longest files, about 100 s each at 64
(`compute-validation-pca`, `anndata-round-trip-full`, `compute-kernel-examples`,
the cross-language folders), each slower beside 63 others than alone. The Python
core run starts its workers and collects in about 10 s, and its longest test, a
scanpy round trip, takes 17 s; the full run's longest tests are the scanpy round
trips at 20 to 25 s. R's core run ends with `test-session-computed.R` and
`test-anndata-round-trip.R`, 56 s and 44 s alone; its full run with `test-anndata-round-trip.R`, 90 s alone.

**`npm test` in shares** (2026-12-23: one AMD EPYC 9745 node, two to four runs each; 1,037 files): 155 to 157 s on
32 CPUs, where the sum of the files is the bound, and 122 to 125 s on 48, where the longest file is
(`compute-validation-pca`, 121 s).

(contract-suite-cost)=
**What the contract suite costs** (2026-12-24). The hosted Linux jobs, each divided by the speed of its machine (the
median, over 596 small files, of the file's time against its own median in 57 jobs; 0.70 to 1.55): about 20 minutes. On one EPYC 9745 node with 4 processors, three commits of 2026-12-23 and 24 took 1,014, 1,176
and 1,261 s, and the runner kept 3.3 of the 4 processors busy.

Each of 1,128 files alone, with all it starts: 5,132 processor seconds, of which 60 files of more than 20 seconds hold
69 %, and 899 of less than 2 seconds hold 10 %.

(what-cran-runs)=
**What CRAN runs** (2026-12-20: CRAN's logs of 0.9.8, and `R CMD check --as-cran`
inside the image on an AMD EPYC 9745 node, 4 CPUs, no Python of ours and no
sibling checkout, every suggested package installed as on CRAN; the
trees in turn, twice, at a node load of 90 to 135).

| Check | Tests | Whole check |
|---|---|---|
| 0.9.8 on CRAN's Windows (R-devel) | 14 min | 19 min |
| 0.9.8 on CRAN's Debian (R-devel) | 412 s | |
| 0.9.8 here | 286 s, 302 s | 385 s, 401 s |
| 0.9.9 with `cran_set` (11 files) | 28 s, 26 s | 127 s, 128 s |

CRAN's Windows took 2.9 times as long as this node for 0.9.8's tests and
about 3.2 times as long for the rest of its check (5 minutes against 95 s);
Debian 1.4 times. At those ratios 0.9.9's tests take about 80 s on CRAN's
Windows and its whole check about 6.5 minutes. `tools/check-cran.R`'s bound,
60 s here and 180 s on Windows, keeps the whole under about 8.3 minutes there.

The first use of SingleCellExperiment in a process costs 6 s, in whichever file it falls.

**What the test runners hold** (2026-12-20: Slurm jobs inside the image on AMD
EPYC 9745 and Intel Xeon Gold 6248R nodes, the trees frozen; what a run holds is
its job's memory at its peak less its page cache, as the job's cgroup counts it;
11 contract files failed in those trees, from other work under way in them, the
same 11 with the bound and without it).

Each contract file alone (8 CPUs, 979 files): half hold under 38 MB, 90 % under
224 MB, 99 % under 882 MB. The largest hold about 2 GB: those that run
Playwright's listings (three files then, `browser-listings-contract` now), the
module graph (`module-exports-contract`,
1.7 GB) and the type check (`type-check-contract`, 1.6 GB). Of the files in
threads, the heap statistics sampled in a whole run add up to what the files
held alone (71.9 GB against 68.4 GB), and those of the files in processes of
their own to theirs (15.5 GB against 15.4 GB); they miss a WebAssembly memory,
shared memory and a file's own workers: `numerics-held-memory-contract` was
sampled at 167 MB and held 1,293 MB alone, `hdf5-reader-conformance` 490 MB and
1,079 MB, `numerics-programs-sweep` 168 MB and 536 MB. Hence half as much again
for each file and 1 GB spare. The runner's own process keeps memory its ended
files freed (glibc keeps what a thread's arena frees, up to a threshold that
grows as large blocks are freed): with two files left under way, which held
2.2 GB alone, it held 7.6 GB. With the threshold fixed at 128 KiB it held
5.3 GB, but `npm test` on 64 CPUs took 105.1 s against 103.0 s (four runs of
each, alternated on one node).

| Runner (32 CPUs unless said) | Memory | At once | Time | Held at most |
|---|---|---|---|---|
| `npm test` | 64 GB | 31 | 122.1 to 129.6 s | 15.9 to 16.1 GB |
| `npm test`, 64 CPUs | 64 GB | 63 | 99.7 to 102.7 s | 24.0 to 24.6 GB |
| `npm test`, Xeon, 64 CPUs | 64 GB | 63 | 172.7 s | 24.6 GB |
| `npm test` | 16 GB | 17 | 136.5 s (168.6 s its first run, 29 at once) | 8.9 GB (9.8 GB) |
| `npm test` | 8 GB | 7 | 249 s | 5.1 GB |
| `npm test`, its first run (nothing measured) | 8 GB | 13 | 363 s | 5.5 GB |
| `npm test` | 4 GB | 4 | 614 s | 3.8 GB |
| `npm test`, Xeon | 8 GB | 7 | 395 s (200 s at 64 GB) | 5.3 GB |
| `npm test`, 2 CPUs (with the threshold fixed as above) | 8 GB | 1 | 2,514 s; Xeon 4,017 s | 2.9 GB; Xeon 2.6 GB |
| `npm test` | 1 GB | refused: `✖ not enough memory: tests/history-stress-harness.test.mjs may need 2 GB, and these tests may use 848 MB (1 GB less what is in use)` | | |
| `python -m pytest` | 64 GB | 32 | 43.6 to 44.7 s | 10.6 to 10.7 GB |
| `python -m pytest`, 64 CPUs | 64 GB | 64 | 42.6 s; Xeon 82.2 s | 17.8 GB; Xeon 20.5 GB |
| `python -m pytest` | 16 GB | 25 | 48.0 s | 8.7 GB |
| `python -m pytest` | 8 GB | 11 | 58.5 to 61.4 s | 4.7 to 4.8 GB |
| `python -m pytest`, Xeon | 8 GB | 11 | 80.1 to 98.3 s | 4.6 to 5.7 GB |
| `python -m pytest` | 4 GB | 5 | 78 s | 2.6 GB |
| `python -m pytest`, 2 CPUs | 8 GB | 2 | 345 s; Xeon 478 s | 1.7 GB; Xeon 2.0 GB |
| `python -m pytest` | 1 GB | refused: `not enough memory: the suite needs 1.6 GB to run in one process beside this one, and this process may use 1.0 GB` | | |
| `Rscript tools/test.R` | 64 GB | 32 | 70.3 to 71.6 s | 22.1 to 22.3 GB |
| `Rscript tools/test.R`, 64 CPUs | 64 GB | 49 (one a file) | 83.2 s; Xeon 140.1 s | 25.3 GB; Xeon 26.0 GB |
| `Rscript tools/test.R` | 16 GB | 14 | 69.4 s | 13.7 GB |
| `Rscript tools/test.R` | 8 GB | 6 | 77.9 to 81.4 s | 6.7 to 6.9 GB |
| `Rscript tools/test.R`, Xeon | 8 GB | 6 | 121.4 to 139.1 s | 6.8 to 7.1 GB |
| `Rscript tools/test.R` | 4 GB | 2 | 172 s | 3.4 GB |
| `Rscript tools/test.R`, 2 CPUs | 8 GB | 2 | 435 s; Xeon 761 s | 3.3 GB |
| `Rscript tools/test.R` | 1 GB | refused: `not enough memory: the suite needs 3.0 GB to run in one test process, and this process may use 1.0 GB` | | |

At 64 GB and at 2 and 64 CPUs no runner said a memory line: the CPUs set the
count ([the decision](01_contract_suite.md#testing-test-runner-starts-no-memory)).

What pytest and R hold by the number of their processes (one run each, 64 GB):

| Processes | 1 | 2 | 4 | 8 | 16 | 32 | 49 | 64 |
|---|---|---|---|---|---|---|---|---|
| pytest workers | | 1.7 GB | 2.2 GB | 3.6 GB | 6.4 GB | 10.6 GB | | 17.8 GB |
| R test processes | 2.3 GB | 3.3 GB | 5.3 GB | 8.4 to 9.0 GB | 14.3 GB | 22.4 GB | 25.3 GB | |

A pytest worker held 0.43 to 0.68 GB at most, an R process 1.17 to 1.58 GB;
1 GB and 0.6 GB a worker, and 2 GB and 1 GB a process, hold each row with room
for the libraries' pages. At 0.4 GB a worker, 17 workers in 8 GB ran in 60 s on
an EPYC node and filled the job on a Xeon node, its workers waiting on pages
read again (229 million refaults) until the job was cancelled at 30 minutes.

**The build and the code cache.**

| What | Where and when | Measured |
|---|---|---|
| An import map for a worker | Chromium, Firefox and WebKit, 2026-10-25 | None of the three gives a worker one |
| A never-seen `?v=` on an existing file of GitHub Pages | 2026-10-23 | Answered `x-cache: HIT`: the CDN ignores the query string |
| A second visit under the code cache's worker, Firefox 153 | A 20-line worker as well as the app, 2026-10-31 | The same build run with no automation (a page that drove its own second visit) or through Playwright's WebDriver BiDi channel (`channel: 'moz-firefox'`, same executable) starts the next visit under the worker and took none of the 22 startup files and the stylesheet from the network (Chromium and WebKit none either); under Juggler all 23 |
| How long a browser lets a worker's event run | Firefox, Chromium, 2026-11-13 | Firefox ends the worker about a minute after the event (two 30 s settings, `dom.serviceWorkers.idle_timeout` and `idle_extended_timeout`); Chromium after 5 minutes: the limits the code cache's keep-all-at-once rule is set against |
| Filling the code cache on a first visit | Chromium, Firefox, development machine, 2026-11-13 | About 119 files. Chromium fired the page's `load` at 306 ms, before the module preload of the 3.5 MB `main` bundle had finished (411 ms), so a page naming its files at `load` left the largest ones out. Firefox's worker stopped about 60 s after the event (a heartbeat in the worker): kept one after another under load, the files past that point stayed unkept. Kept all at once, the fill takes 5 to 175 ms on an idle machine |
| The module graph of the page | October 2026 | 588 modules, seven waves deep |

**Timing against counting.** A 1 MB publish of the community-annotation
Worker measured 12.1 parses of CPU on one hosted job and 5 on a Mac (run
42129386525), and 11.71 ms of CPU against a floor of 0.96 ms on one CI job and
half that on the next. The Worker runs on the Workers Free plan, 10 ms of CPU a
request: a 1 MB publish whose body was scanned in JavaScript cost 13.4 ms and
was refused by Cloudflare (reproduced on 2026-11-05), so the Worker parses JSON
natively, checks base64 natively and relays large reads unparsed, and its
contract counts blocks of JavaScript and passes of native code and reads no
clock. Waiting for the writes of the autosave stand-in: a million-cell array
was not yet stored after 40 event-loop turns, because a write digests its
arrays on other threads.

**Forcing SwiftShader onto the GPU process** (Chrome trace, 2026-11-07, Apple
M1 Pro, macOS).

| What | Measured |
|---|---|
| The GPU process's main thread held by each composited frame (`SkiaOutputSurfaceImplOnGpu::EndAccessImages`) | about 100 ms |
| Each synchronous WebGL call of the page through the opening | 74 to 263 ms |
| The page's next `getError` when the figure-export worker created its WebGL2 context at the same time | not run for 88 s to over 150 s |
| `figure-export.spec.mjs`, "export cancellation settles worker work and cleans download staging" (it asks the worker for `spriteZoomLimit` as the page loads) | hung in all 12 runs; passed in all 8 with `reducedMotion: 'reduce'` and in all 9 in the three engines' default configurations |

## Tried and reverted

| What | When | Result | Would need |
|---|---|---|---|
| Forcing SwiftShader onto the whole GPU process (`--use-gl=angle --use-angle=swiftshader --enable-unsafe-swiftshader`) to reproduce a runner locally | 2026-11-07 | It also turns on GPU compositing and GPU rasterization, with Skia Graphite on Dawn over SwiftShader, so every composited frame is drawn on the CPU by the GPU process's main thread, the thread every WebGL context's commands run on. An animation the compositor thread runs on its own (the opening's spinner and indeterminate bar) asks for a frame at every vsync, so the thread is busy with frames all the time and WebGL commands run only in the gaps; the opening could not end, so its animation never stopped (the numbers are above). A spec that fails only under the forced configuration measures that configuration, not the app | To run the automatic level of detail and culling as a runner does, a copy of the tree with `INTERACTIVE_FRAME_BUDGET_MS` set to 0 |
| A browser process for a whole shard, and one for each file | by 2026-11-12 | A process per shard retained native GPU state long enough to degrade hosted macOS Firefox; a process per file exhausted WinSock resources late in Windows shards. Replaced by batches of six files and forty tests (Windows: two longer-lived generations of at most 24 files and 90 tests) and process-isolated stress files on the vulnerable hosts | Nothing: the two limits are opposed |

## Known limits and open items

- **Hosted macOS Firefox runs a phone-sized walk at the edge of its budget.** The runner draws in software, a frame there costs 1 to 2.5 s at a phone's device pixel ratio (2.625 to 3), and Firefox paces the sheet's CSS slides and Playwright's stability checks by those frames: `mobile-sidebar-geometry`'s two phone tests take 68 to 103 s there against the 90 s default (27 runs each, read from the shard logs of December 2026), 7 to 10 s in every other engine and system, and fail when they run over (the failures of 2026-12-15, a nightly and a full matrix, were the budget, each step 4 to 8 s). The same runner holds the slowest tests of the suite at 7 to 10 times their macOS Chromium time (`benchmark-harness`, `state-domains-roundtrip`, `backdrop-looks`, `highlight-selection-feedback`, `presented-layout`, `navigation-mode-ownership`, `agent-chat`'s chat bar failure), and those are the tests that failed there now and then on the nightlies. Measured locally on Firefox with the Apple Software Renderer (2026-12-16): opening and closing the sheet draws no scene frame, and the page's animation frames run every 9 to 17 ms; turning the phone draws two frames, and the first one after the canvas changes size holds the page's thread 9,319 ms at a device pixel ratio of 3 against 3 ms at 1 (the ambient pacer's `lastFrameCost`), far more than the nine times as many pixels. What in that frame costs so much (the drawing buffer's or the multisampled target's reallocation, or a synchronous call waiting on it) is not yet found.
- **Two pixels on hosted Windows Firefox.** Whether the first frame after a
  level change differs there by a defect of that renderer is not known; the
  spec reads steady frames and compares them for equality there as
  everywhere.
- **A slow GPU's cost per pixel.** Only drawing fewer pixels could lower the
  per-frame cost on hosted macOS Firefox (a render scale or antialiasing
  chosen from the measured frame cost). That is a decision about how the
  picture looks, left to the owner.
- **A backdrop's sky under a slow GPU** is not verified for every spec: the
  look shows from its first level on any GPU, and a slow one stops refining
  sooner (a coarser sky), so a spec may assert a look only against the same
  page.
- **A green repeat is evidence, not proof.** A machine that is not a hosted
  runner does not show every runner's race, and the local software-GL
  project is faster than a hosted runner, so a race that needs a runner's
  speed may still not show.
- **A page opened as a deployed site measures everything.** It runs its
  bundle, whose module instances an init script cannot name, so the device's
  holds do not reach it and a spec opened there asserts nothing that follows
  from a plan.
- **The macOS WebKit abort in a page closed soon after it showed an http
  page is Apple's.** An observer of the Screen Time controller is removed on
  the main thread while its XPC reply is applied (Apple FB21537703; WebKit bug
  303024 made the queue serial, which does not order it against the main
  thread), and the browser aborts in that close. It was seen in a Web contracts
  run (macOS 26.7.2, WebKit r2388). The download probe runs on `about:blank`,
  where the observer never starts, and the Learn more window is given a
  refused page for the same reason.
- **Where a non-finite coordinate in Playwright's WebKit comes from is not
  known.** The watcher on every context names the event when it happens, told
  to the test's process as the page hears it.
- **Playwright's WebKit holds every request of a page in its inspector**, so a
  long WebKit page through Playwright slows with the requests it made
  (WebKit's `NetworkResourcesData::removeCachedResource` is linear in them while
  an inspector is attached; a report to WebKit or to Playwright, whose WebKit
  enables the network agent for every page, has the sample as its evidence).
  Playwright's Firefox driver has the same kind of cost: Juggler keeps every
  response of a page and, past 100 MB, walks every earlier one on each new
  response (the upstream report "Playwright (Firefox): each response costs more
  the more responses the page has had", with a reproduction that runs no
  Cellucid code). What each costs Compute's budgets:
  {doc}`../40_decisions_compute/06_frames`, the page's frames.
- **`settle` proves an absence only for work on this thread's promises,
  `setImmediate` and zlib**: a file read on libuv's thread pool, a message on a
  port or a real timer is not waited for. The cases that use it start none of
  those in the window they check, or wait for them first. Turns counted to a
  fixed number before an assertion remain in a few files
  (`opening-progress-contract`, `agent-relay-client`, `relay-mcp`,
  `analysis-ui-exact-contract`, `plot-caller-ownership`,
  `history-pool-storage`, `velocity-overlay-supersede-contract`,
  `analysis-session-options-roundtrip`): deterministic on any machine, but each
  assumes how many turns the code takes and can wait on `settle` or `until`.
- **The write guard still reads the whole arena after each unit** (a word at a
  time), so a guarded run costs units × arena; a buffer sized by the row unit
  (PCA's `Y`: 4,096 rows × `l` even for 9 cells) dominates the small examples'
  arenas.
- **Two folder-scoped text sweeps remain in core files**:
  `h5ad-byte-order-contract` (no AnnData reader branches on `littleEndian`, the
  `data/anndata/` folder) and `viewer-protocol-contract` (no retired notebook
  transport, the `app/viewer-host/` folder), each reading tens of files, not the
  whole tree.
- **The thread runner.** A native crash in one file's thread ends the runner and
  every file running beside it, where a process ended one file. A worker a test
  itself starts with `eval: true` does not run the network guard (an `--import`
  preload, in both modes); no contract test's own worker fetches. `terminate()` of
  a thread stuck in a synchronous call other than a child process (a blocking
  read of a pipe) waits for that call; the contract tests make none.
- **The member and export contract reads names, not types.** A member read by
  name anywhere in what runs the app counts as read, so a dead member that shares
  its name with a live member of another object is not found (`savedStates.storage`
  was found only beside its neighbour). A shorthand property naming an imported
  function is not followed into its module. A module whose whole surface is only
  for tests but which uses its own exports internally is not reported by the
  export rule (the walk found `DeflateDecoder` by reading what the reported names
  belonged to). An export read by name off a module a browser spec imports through
  an unresolvable URL counts for every module exporting that name.
  `smoke-density.js` `createDensityTexture3D` (with `requireSmokeVolume`) has no
  product caller; two smoke specs import it in the page as their reference volume,
  so it stays by the rule.
- **What a failed test's record holds.** A page reloaded before the failure keeps
  only what its last document showed (the console's record is whole), and a
  failure's folder stays until removed by hand.
- **Whether GitHub Pages purges its CDN on a deploy is not measured.** If it
  does not, a page loaded within ten minutes of a deploy can receive a file's
  previous bytes at its new URL; a mismatch that fails to link is shown as
  **Cellucid has been updated**.
- **21 test files still read product source and assert on its text**, the
  interface's and the site pages' (`tests/` files such as `seo-head-contract`,
  `site-pages-design-contract`, `open-data-ui-contract`), and four assert the
  GLSL strings the rendering modules export (`linear-texture-contract`,
  `point-sprite-contract`, `highlight-ring-contrast`,
  `studio-backdrop-contract`). A rule over the whole tree (the layer table,
  the export importers, the kept-code fingerprints, the statistics'
  `det-math`) is a contract of its own and stays.
- **Literal allocations of a steady frame are not observed** (the viewer in
  Node counts only arrays a script can see made); the rendering folder's rule
  and review hold them.
- **A held key's acceleration is stepped per frame** (each step scaled by the
  frame's elapsed ticks), so its motion agrees across frame rates to first
  order in the frame's length, not exactly: over a sixth of a second held,
  orbit and zoom keys move 12 to 15 % further at 30 Hz than at 144 Hz, free-fly
  25 % (`viewer-frame-rate-independence-contract` asserts that the motion
  converges as frames shorten and does not grow with their number). The
  inertia, the zoom ease and free-fly coasting are closed forms and agree to
  rounding at 30, 60, 120 and 144 Hz.
- **A dataset change is driven on stand-ins**: the order and the unwinding
  are the change's own, the reads and the publication's internals the
  stand-ins'.
- **The panel's profile load after a sign-in**
  (`community-annotation-controls.js` `loadMyProfileFromGitHub`, which takes
  in a person's own file through `ownUserFileNeedsHydration`) has no browser
  case: a reopened page restores the sign-in without the change event that
  runs the load.
- **The memory model's decoded-chunk trim** is not driven in-process: its
  holder is registered in the reader worker's thread only, so the in-process
  test asserts what the store keeps under the share.
- **An opening that never ends** (a startup that waits on the person while a
  spec does not say so) makes `openCollapsedPanels` wait to the test's timeout,
  which names that helper.
- **A file in a process of its own is not measured on Windows**: there is no
  `ps` and no process group, so the contract runner takes it to hold 2 GB.
- **pytest's and R's figures are stated, not measured**: 1 GB and 0.6 GB a
  worker (`tests/conftest.py`), 2 GB and 1 GB a process (`tools/test.R`) follow
  the measurements above, not the suites as they grow. Measuring them as the
  web runner does would have each worker report its peak to the controller and
  keep it beside the run, as `scripts/lib/test-durations.mjs` keeps a file's.
- **Scratch space outside the contract runner.** A contract file run directly
  with `node --test` writes to the system's scratch space, which nothing
  removes. The browser specs do not run under the contract runner either:
  `tests/browser/r-viewer-history.spec.mjs` leaves its `cellucid-r-history-*`
  folder when it passes, and `r-viewer-channel.spec.mjs` its
  `cellucid-r-viewer-*` folders when a run is stopped. The fix is the same
  rule in Playwright's global setup (a scratch folder a run, given to the
  workers, removed at teardown, a dead run's swept at the next start).
