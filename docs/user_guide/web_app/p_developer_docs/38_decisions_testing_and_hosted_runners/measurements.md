# Decision record: testing, measurements and known limits

What was measured for the decisions on testing, hosted runners, the build and the code cache; what was tried and taken
out; and what is still open.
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

On hosted Firefox on macOS the same bytes in two GPU objects came out a few
pixels apart with the cameras asserted equal (2026-10-21): a kept view's
stores rebuilt from identical bytes, 3 of 1.4 million pixels off by 1; 11
pixels between two views of one geometry drawn with equal cameras; a PNG
export that differed from an identical export while the SVG of the same
figure was byte-identical. The same bytes drawn twice from the same objects
were identical every time. (These were measured before 2026-11-12, when the
comparison was a bounded one; it is exact now, and that cell with an exact
comparison is not yet established.)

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

**The core runs** (the development machine, 10 cores; the web app's under
load, 2026-11-12).

| What | Measured |
|---|---|
| `npm run test:core` | 138 files, 3,897 tests, 15.0 s (2026-11-12). On 2026-11-18, after wave 1's core files: 157 files, 2,992 tests, 14.6 to 14.8 s, three runs alone at a one-minute load of 3.5 to 4.0; on 2026-11-20, 3,023 tests, 15.7 to 16.0 s, refitted to 154 files, 2,970 tests, 14.6 to 14.8 s; at the wave's end (2026-11-21, the thread runner), 152 files, 2,963 tests, median 11.51 s of 5 runs alone (10.99 to 13.17 s) started at a one-minute load of 4.4 to 7.1; after wave 3 (2026-12-06), 146 files, 2,842 tests, median 13.07 s of 3 runs alone (13.03 to 13.34 s) at a one-minute load of 4.7 to 24.3 |
| `npm run check` (996 modules) | 11 s, 1.2 GB; 3 s on a second run with the compiler's build information kept |
| `python -m pytest -m core` (cellucid-python) | 21 s idle, 35 s under load |
| `Rscript tools/test-core.R` (cellucid-r) | 45 s idle, 80 s under load |

**The development loop on one node of the HPC** (2026-12-20: Slurm jobs of 8 to 64
CPUs on AMD EPYC 9745 nodes, each CPU a hardware thread, so 64 CPUs are 32 cores;
other jobs on the same nodes). Before is the tree before the decisions of that
day ({doc}`the contract suite <01_contract_suite>`); each after is the worst of three runs in a row.

| Command | CPUs | Before | After |
|---|---|---|---|
| `npm run test:core` | 8 | 44.6 s | 26 to 31 s |
| `npm run test:core` | 32 | 318 s, of which 300 s a file stalled to the runner's bound (fixed apart) | 19.5 to 21.2 s; at the day's end 18.2 to 19.1 s, median 18.6 s of five runs |
| `npm test` | 8 | 491 s | 379 to 387 s |
| `npm test` | 32 | 336 s with the same stall; 144 s without that file | 132 to 136 s |
| `npm test` | 64 | 330 s with the same stall; 121 s without that file | 102 to 107 s |
| `python -m pytest -m core` | 8 | 56 s | 31 to 35 s |
| `python -m pytest -m core` | 32 | 56 s | 29 to 31 s |
| `python -m pytest` | 8 | 408 s | 88 to 102 s |
| `python -m pytest` | 16 | 408 s | 68 to 72 s |
| `python -m pytest` | 32 | 408 s | 52 to 56 s |
| `Rscript tools/test-core.R` | 8 | 192 s | 77 to 85 s |
| `Rscript tools/test-core.R` | 16 | 192 s | 79 to 83 s |
| `Rscript tools/test.R` (every file; before, `testthat::test_local()` in one process) | 8 | 457 s | 109 to 122 s |
| `Rscript tools/test.R` | 32 | 457 s | 97 to 99 s |

What bounds each after: `npm test` on 8 CPUs the sum of its files over 7
slots; on 32 and 64 CPUs its longest files, about 100 s each at 64
(`compute-validation-pca`, `anndata-round-trip-full`, `compute-kernel-examples`,
the cross-language folders), each slower beside 63 others than alone. The Python
core run starts its workers and collects in about 10 s, and its longest test, a
scanpy round trip, takes 17 s; the full run's longest tests are the scanpy round
trips at 20 to 25 s. R's core run ends with `test-session-computed.R` and
`test-anndata-round-trip.R`, 56 s and 44 s alone; its full run with `test-anndata-round-trip.R`, 90 s alone.

**`npm test` in shares** (2026-12-23: one AMD EPYC 9745 node, two to four runs each; 14,475 tests in 1,032 files before,
1,037 after). Before, `anndata-round-trip-full` alone took 175 to 178 s, so the run ended with it whatever the CPUs, and
Node's compile cache changed nothing (177.8 s warm). In shares the longest file takes 121 s on 48 CPUs
(`compute-validation-pca`), and on 32 CPUs the sum of the files is the bound.

| CPUs | Before | In shares |
|---|---|---|
| 32 | 178 to 181 s | 155 to 157 s |
| 48 | not run; its longest file takes 175 s or more | 122 to 125 s |

(contract-suite-cost)=
**What the contract suite costs** (2026-12-24). The hosted Linux jobs, each divided by the speed of its machine (the
median, over 596 small files, of the file's time against its own median in 57 jobs; 0.70 to 1.55): about 5 minutes
before 2026-12-14, 14 from then to 2026-12-22, 17 on 2026-12-23 and 20 since that evening, when seven of eight jobs had
a machine of 1.34 to 1.49. On one EPYC 9745 node with 4 processors, three commits of 2026-12-23 and 24 took 1,014, 1,176
and 1,261 s, and the runner kept 3.3 of the 4 processors busy.

Each of 1,128 files alone, with all it starts: 5,132 processor seconds, of which 60 files of more than 20 seconds hold
69 %, and 899 of less than 2 seconds hold 10 %.

Before and after the listings in one file, each distinct chain of `compute-methods-contract` priced once, and test
workers that load no fetch library (each file alone, three rounds, the median, processor seconds):

| Files | Before | After |
|---|---|---|
| The three that listed the browser specs | 262 | 65 |
| `compute-methods-contract` | 70 | 38 |
| `numerics-held-memory-contract`, both parts | 167 | 146 |
| 13 files that start pool workers | 830 | 741 |

(what-cran-runs)=
**What CRAN runs** (2026-12-20: CRAN's logs of 0.9.8, and `R CMD check --as-cran`
inside the image on an AMD EPYC 9745 node, 4 CPUs, no Python of ours and no
sibling checkout, every suggested package installed as on CRAN; the three
trees in turn, twice, at a node load of 90 to 135).

| Check | Tests | Whole check |
|---|---|---|
| 0.9.8 on CRAN's Windows (R-devel) | 14 min | 19 min |
| 0.9.8 on CRAN's Debian (R-devel) | 412 s | |
| 0.9.8 here | 286 s, 302 s | 385 s, 401 s |
| 0.9.9 before the short set (every file, the old `skip_on_cran()`s) | 184 s, 167 s | 285 s, 259 s |
| 0.9.9 with `cran_set` (11 files) | 28 s, 26 s | 127 s, 128 s |

CRAN's Windows took 2.9 times as long as this node for 0.9.8's tests and
about 3.2 times as long for the rest of its check (5 minutes against 95 s);
Debian 1.4 times. At those ratios 0.9.9's tests take about 80 s on CRAN's
Windows and its whole check about 6.5 minutes. `tools/check-cran.R`'s bound,
60 s here and 180 s on Windows, keeps the whole under about 8.3 minutes there.

The set split (2026-12-23: `tools/check-cran.R` on the two trees in turn on one
node; the CPU time of the tests, as `R CMD check` writes it). Every test added
to one of its files since had been one of CRAN's tests too.

| Node | `test-dataset-from.R` whole, a session pulled three times | `test-object-kinds.R` in its place, a session pulled once |
|---|---|---|
| Intel Xeon Gold 6248R, load about 40 | 59 s, 58 s | 42 s, 45 s |
| AMD EPYC 9745, load 20 to 30 | 31 s | 21 s |

On a Xeon node at a load of 60 the unsplit set took 61 s, of which
`test-dataset-from.R` took 26, `test-prepare.R` 12, `test-round-trip.R` 10 and
the other eight files 12 together. The first use of SingleCellExperiment in a
process costs 6 s of that, in whichever file it falls.

The five longest files of the full run, before and after their changes (each
twice, interleaved, the same node): `test-backed-matrix.R` 20.0 and 20.6 s,
then 15.6 and 16.1 s (its default matrix of 400 cells made 160: the blocks and
passes it checks are still many); `test-session-computed.R` 21.2 and 23.0 s,
then 21.4 and 19.9 s (the golden's tips applied once a process, not in three
tests); `test-anndata-round-trip.R` (56.3, 59.2 s; 52.4, 64.1 s) and
`test-sessions.R` (27.0, 33.2 s; 29.1, 31.1 s), whose goldens are now read
once a process, moved within the node's noise; `test-mcp.R` (37.8, 40.4 s;
38.4, 41.7 s) is R processes starting, as long as the computer makes them.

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
| `npm test`, before | 64 GB | 31 | 123.0 to 133.0 s, and one of 155.4 s | 15.6 to 16.2 GB |
| `npm test` | 64 GB | 31 | 122.1 to 129.6 s | 15.9 to 16.1 GB |
| `npm test`, 64 CPUs, before | 64 GB | 63 | 99.1 to 102.3 s | 24.3 to 25.5 GB |
| `npm test`, 64 CPUs | 64 GB | 63 | 99.7 to 102.7 s | 24.0 to 24.6 GB |
| `npm test`, Xeon, 64 CPUs | 64 GB | 63 | 172.7 s (172.4 s before) | 24.6 GB |
| `npm test` | 16 GB | 17 | 136.5 s (168.6 s its first run, 29 at once) | 8.9 GB (9.8 GB) |
| `npm test` | 8 GB | 7 | 249 s | 5.1 GB |
| `npm test`, its first run (nothing measured) | 8 GB | 13 | 363 s | 5.5 GB |
| `npm test` | 4 GB | 4 | 614 s | 3.8 GB |
| `npm test`, Xeon | 8 GB | 7 | 395 s (200 s at 64 GB) | 5.3 GB |
| `npm test`, 2 CPUs (with the threshold fixed as above) | 8 GB | 1 | 2,514 s; Xeon 4,017 s | 2.9 GB; Xeon 2.6 GB |
| `npm test` | 1 GB | refused: `✖ not enough memory: tests/history-stress-harness.test.mjs may need 2 GB, and these tests may use 848 MB (1 GB less what is in use)` | | |
| `python -m pytest`, before | 64 GB | 32 | 43.9 to 45.1 s | 10.5 to 10.9 GB |
| `python -m pytest` | 64 GB | 32 | 43.6 to 44.7 s | 10.6 to 10.7 GB |
| `python -m pytest`, 64 CPUs | 64 GB | 64 | 42.6 s; Xeon 82.2 s | 17.8 GB; Xeon 20.5 GB |
| `python -m pytest` | 16 GB | 25 | 48.0 s | 8.7 GB |
| `python -m pytest` | 8 GB | 11 | 58.5 to 61.4 s | 4.7 to 4.8 GB |
| `python -m pytest`, Xeon | 8 GB | 11 | 80.1 to 98.3 s | 4.6 to 5.7 GB |
| `python -m pytest` | 4 GB | 5 | 78 s | 2.6 GB |
| `python -m pytest`, 2 CPUs | 8 GB | 2 | 345 s; Xeon 478 s | 1.7 GB; Xeon 2.0 GB |
| `python -m pytest` | 1 GB | refused: `not enough memory: the suite needs 1.6 GB to run in one process beside this one, and this process may use 1.0 GB` | | |
| `Rscript tools/test.R`, before | 64 GB | 32 | 70.0 to 71.1 s | 22.2 to 22.7 GB |
| `Rscript tools/test.R` | 64 GB | 32 | 70.3 to 71.6 s | 22.1 to 22.3 GB |
| `Rscript tools/test.R`, 64 CPUs | 64 GB | 49 (one a file) | 83.2 s; Xeon 140.1 s | 25.3 GB; Xeon 26.0 GB |
| `Rscript tools/test.R` | 16 GB | 14 | 69.4 s | 13.7 GB |
| `Rscript tools/test.R` | 8 GB | 6 | 77.9 to 81.4 s | 6.7 to 6.9 GB |
| `Rscript tools/test.R`, Xeon | 8 GB | 6 | 121.4 to 139.1 s | 6.8 to 7.1 GB |
| `Rscript tools/test.R` | 4 GB | 2 | 172 s | 3.4 GB |
| `Rscript tools/test.R`, 2 CPUs | 8 GB | 2 | 435 s; Xeon 761 s | 3.3 GB |
| `Rscript tools/test.R` | 1 GB | refused: `not enough memory: the suite needs 3.0 GB to run in one test process, and this process may use 1.0 GB` | | |

At 64 GB and at 2 and 64 CPUs no runner said a memory line: the CPUs set the
count, as before. Before, at 8 GB, `npm test` was killed, pytest crashed workers
and R stopped ([the decision](01_contract_suite.md#testing-test-runner-starts-no-memory)).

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

**The core tier in wave 1** (2026-11-18, the development machine; each list run
three times in a row, each alone among heavy jobs, at a one-minute load under 4
when it was let start, after the shared copies were regenerated). The tier had
grown to about a minute: `numerics-programs` took 51 to 55 s of it, and `main`
itself took 26.9 to 28.3 s against 15 s on this machine. With every file at its
floor the 166 core files take 143 s of CPU, so nine runners need at least 16 s.
What each step bought:

| List | Runs |
| --- | --- |
| Every core file (166) | 24.7, 21.2, 22.7 s |
| Without the copy's Python and the HDF5 and AnnData corpora | 20.2, 20.4, 20.5 s |
| … and without the Zarr corpus and the gene-sample policy, `compute-run-contract` started first | 17.8, 17.6, 17.3 s |
| `compute-run-contract` out, `numerics-programs` first | 11.1, 11.3, 11.3 s |
| The files moved for time back but `compute-run-contract`, then the least own reach for its CPU out again (154 files, 2,944 tests) | 13.6, 13.4, 13.3 s |
| `compute-run-contract`'s core cases (23 tests) back in | 14.5, 14.5, 14.4 s |
| … and QC flags' and neighbors' validations in their layer (157 files, 2,992 tests; the list now) | 14.7, 14.8, 14.6 s |
| The same list at the wave's end (2026-11-20, 3,023 tests: the engine's later contract cases added), alone, started at a one-minute load of 3.7 that the runs themselves raised to 19 | 16.0, 15.7, 15.7 s |

The files that left, in order, with what they reach that no other core file
does: `numerics-neighbors` (0 characters, 2.4 s of CPU), `numerics-linalg`
(326, 2.4 s), `compute-validation-highly-variable-genes` (2,023, 2.5 s),
`compute-validation-umap` (1,903, 2.1 s), `session-share-scope` (2,111, 2.2 s);
for a rule, `computed-copy-contract` (it starts Python and imports anndata: 1.7 s
of CPU and up to 5 s of wall where an antivirus scans each file a Python import
opens) and the HDF5, AnnData and Zarr corpora (other core files read those
formats). Every moved file runs in `npm test`, unchanged. Inside the run the
longest files are `numerics-programs` (13.0 to 13.4 s), `kernel-run-contract`
(5.0 to 5.2 s) and `gene-sample-contract` (4.0 to 4.1 s). What the slow files
spent before they were fixed at their causes: `formats-io-contract` 6.9 s alone
waiting on real timers (the probe made its own response clock; it now takes the
clock its requests run on), 0.6 to 0.7 s after; `hdf5-reader-conformance` 7.4 s
decoding thousands of 4- to 8-element DEFLATE chunks through Node's native
stream (it now decodes as Firefox does, `usePriorsOf('gecko')`: fflate, one call
a chunk), 4.7 to 5.0 s after; `compute-run-contract` 20 s of CPU starting four
workers for each of its 46 pages, each worker loading the pool worker's 92
modules (the test page now holds a machine of three cores: two workers, every
gang still one of several members), 12 to 13 s after;
`anndata-corpus-conformance` at its floor, about 5 s. In a file whose work is
promises, node:test's async hook is 15 to 16 % of the profile; no option turns
it off.

**The core tier refitted at the wave's end** (2026-11-20 and 21, the development
machine, every run alone). On the tree of the late engine and price fixes the
list ran 16.2, 16.0 and 16.0 s (3,031 tests, started at a one-minute load of 2.8
that the runs raised to 17); every core file alone took 75.6 s of wall and 100.0
s of CPU, and the longest inside the run was `numerics-programs` (15.5 to 15.7 s;
7.7 s alone, 12.9 s of CPU on its workers): the run was as long as that one file,
stretched by the eight running beside it. By the rule, over CPU alone for files
of a second or more, recomputed after each drop:

| List | Runs alone | One-minute load at the start |
| --- | --- | --- |
| 157 files, 3,031 tests | 16.2, 16.0, 16.0 s | 2.8 (the runs raised it to 17) |
| Without the QC flags validation (80 characters only it reaches for 1.34 s of CPU) and `kernel-run-contract` (12,594 for 9.89 s) | 14.8, 15.1, 14.6 s | 3.6 to 3.8 |
| … and without `session-history-file` (3,983 for 1.81 s; 154 files, 2,970 tests) | 14.6, 14.8, 14.6 s | 3.2 to 4.2 |

That margin was 0.2 to 0.4 s, held by one file. `numerics-programs` was split by
what its cases answer: core compares each example under the cuts that lead
(`tests/helpers/compare-program.mjs` `programCuts`: the first cut of each way it
is read, and the program's first cut held resident, the one mode no first cut
reaches), and `numerics-programs-sweep` (in `npm test`) compares every other
cut, holds the plan's stated work there and every phase to its buffers and
scratch under every cut together (a scratch buffer a phase names must be used in
some cut, so that case cannot be split). No case was deleted; the sweep file
checks that every program reading a stream has cuts left for it. Its own reach
was then 25 characters, the lending yield of a fold call, which a case now
reaches on purpose (`toy-fold-lends`). Three sweeps over every module's text in
core files became rules of `one-implementation-contract` (a categorical code
width and its missing code, a view's name, a shown value's significant figures),
each shown to catch a planted copy: `categorical-storage-contract`'s read of
every module of `app/` and `data/` took 6.4 to 8.1 s inside the run on a cold
file cache. `compute-validation-neighbors` (172 characters for 1.08 s) and
`history-golden-fixture` (611 for 1.01 s) left by the rule, and the longest files
start first (replayed with each file's time inside the run, the list's order
ended at 7.9 s of test time and longest first at 6.6 to 6.7 s). In pairs run back
to back alone, the old list and the new under the same machine (loads at the
start 3.7 to 4.0), the new list was faster in every pair, by 0.7 s with the split
alone and by 1.5 to 4.7 s with the rest (old 15.57 to 19.25 s, new 14.09 to 16.13
s), while the machine itself was slow: the old list read 15.6 to 19.2 s that day
against 14.6 to 14.8 s the day before.

Each program's first example is its core check. Embedding density, ForceAtlas2, the
space tree, t-SNE's layout, the graph weights, the kept share and the grid
convolution joined core through `loadPrograms()` with every example, and
`numerics-programs` went from 11 to 13 s to 22 to 23 s alone (embedding density's six
examples about 4.2 s of it). `programCuts` now marks as leading the cuts of each
program's first example only; every other example runs in `numerics-programs-sweep`,
the 64-bit binary under each example's first cut. A program added to
`programs/index.js` joins core at one example's cost whatever examples it adds, and
nothing lists programs by hand (a list of slow programs a new one must join was the
alternative, and the defect). The two-part price case (Palantir after its diffusion
map) is held in core at 1,000 cells, its memory bound said as a bound, and at 40,000
cells in `compute-run-paths-contract`: below about 40,000 cells the second part's
handed-over inputs do not hold more than the whole chain (10,000 and 20,000
measured), so only the bound can be made small; the case opened a page of 40,000 cells
and made its diffusion map, 8.8 s of its 9 s. Inside a run `numerics-programs` went
from 17.5 to 9.5 s and `compute-run-contract` from 10.4 to 4.6 s. The split made
`history-anndata-copy` and `computed-travel-contract` longer than every file of the
reader's, state's and compute's layers, so the exports' and session files' layers now
start second and fourth (replayed, the old order ended at 11.2 to 13.7 s of test time,
the new at 10.4 to 11.9 s). With the golden's Embeddings branch at two iterations a
phase ({doc}`../40_decisions_compute/18_embeddings`), five runs alone took a median of 14.09 s against main's 13.43 s in the
same window: within 15 s, short of the 1.5 s margin by 0.59 s with main itself at the
edge (one-minute loads 6 to 58 from another project's work); the rest is the
perplexity kernel's check against openTSNE in `numerics-graph` (+0.84 s) and
`numerics-det-math` (+0.7 s).

What was left was the runner: a Node process a file costs 60 to 65 ms of CPU
before any import (9.9 s for the 152 files), the files' import graphs and
top-level code about 31 s with those starts, the files' own tests the rest of 84
to 104 s. Node's compile cache (imports' CPU −7 %, wall +13 %), one process for
every file (a request one file left outliving its fake reached another's time)
and start flags (no change) were tried and not taken. The thread runner, in pairs
back to back in one alone job, the order alternating:

| Pair | A process a file (load) | A thread a file (load) |
| --- | --- | --- |
| 1 | 16.51 s (12.1) | 13.09 s (15.1) |
| 2 | 14.45 s (11.7) | 12.29 s (10.4) |
| 3 | 13.37 s (12.9) | 11.87 s (13.0) |
| 4 | not counted (its tree was changed under it) | 14.20 s (12.3) |
| 5 | 14.25 s (16.6) | 12.16 s (18.4) |

Medians 14.35 and 12.29 s: about 2 s of wall, 4 to 6 s of user CPU and 6 s of
system time a run. No file moved out of core. On the wave's final code, five runs
each its own alone job: 10.99, 11.51, 13.17, 11.63 and 11.40 s (started at loads of
5.09, 4.74, 6.22, 7.05 and 4.44), median 11.51 s, a margin of 3.49 s; user CPU 87.1
to 88.8 s, system 6.7 to 7.1 s. `npm test` on the thread runner: 893 files, 12,008
tests.

**The core tier in wave 3** (2026-12-06, the development machine, every run
alone). Wave 3 added 16 programs and the cases of its methods to core files, and
the tier went from 14.8 s (main, three runs alone interleaved, median) to 17.15 s;
its user CPU from 112 to 131 s, so the run is bound by the CPU of all its files
over ten cores and not only by its longest one. Measured file by file alone (user
and system seconds, wave 3 against main): `numerics-programs` +5.1,
`compute-run-contract` +4.2, `history-anndata-copy` +2.4,
`compute-validation-leiden` +1.3, `computed-domain-contract` +1.2,
`numerics-engine-contract` +1.1, `computed-travel-contract` +1.0,
`numerics-graph` +0.9, `numerics-det-math` +0.8, about 2 s over the other files.
Part of the last is the import graph: 51 core files load the method registry,
which wave 3 grew from 133 to 189 modules (+39 ms of CPU a file), and the golden
history's generator from 526 to 606 (+106 ms). The changes at the causes (the
first [2026-12-06 row](01_contract_suite.md#testing-test-gang-worker-toy-pool)) took 9.7 s of CPU off the files alone
(`numerics-engine-contract` −6.0, `numerics-programs` −2.2, `numerics-graph`
−1.7, `compute-run-contract` −0.6). Three runs each, alone and alternated (load 5
to 27): with them 14.89, 14.93, 16.21 s (median 14.93), main 13.73, 13.89,
14.71 s (13.89), wave 3 before them 16.29, 16.42, 16.70 s (16.42): under 15 s,
short of the 1.5 s margin by 1.43 s, with main itself 0.39 s over. The list was
then refitted by the tier's rule ([the second](01_contract_suite.md#testing-core-list-refitted-rule-wave)): eight files out, 13.34,
13.03, 13.07 s (median 13.07) against main's 13.92, 14.10, 13.92 s in the same
window (load 4.7 to 24.3), 146 files and 2,842 tests in core.

What the wave's cases cost that no rule moves is code core reaches only through
them (each wave-3 case of `compute-run-contract` reaches 66 to 3,450 characters no
other core case does), the golden history's growth, and the write guard: it
compares the whole arena after every unit, so a guarded run costs its units times
its arena, and the tree's 64 range units make the space-tree programs' runs
guard-bound (86 % of a guarded layout-neighbors run of 3,000 rows is that
compare).

Main's own margin, over since wave 2b (14.07 and 13.43 s), is met by the same
rule: main's medians beside the refit were 13.92 and 14.05 s, and 12.87 s with
the first six of these files out; once wave 3 is merged, main holds this list, at 13.07 s.

**The Loom choice that ended in silence** (`layout-view-formats.spec.mjs`, the
empty view, a Loom chosen with File… while the start fixture is shown). The one
record left of a failure under load: `#dataset-cells` read "" at the
expectation's first two polls (0 and about 20 ms after the file was chosen) and
"120" (the start fixture) from the third (about 70 ms) until the 60 s timeout,
the startup phase `ready` at the end; its artefacts were lost to the next run in
the slot. In about 230 runs it did not come back (alone at loads of 15 to 25,
beside CPU burners and `npm test`, with the page's main thread slowed 2 to 12
times, and with the pick forced at once, 50 ms to 2.5 s later, and inside each
of the start's post-publication steps held 0.3 s and 3 s), so it was traced by
walking every path that can put the Dataset box back, or end the choice with
nothing said:

| Path | Reachable here | Now |
| --- | --- | --- |
| The start fixture's own interface sync, late (`publication.js` `synchronizePublishedDatasetUi` → `refreshDatasetUI`): its commit event writes the box, and the sync after it awaits the field interactions and the analysis panel's reset, then writes it again; the test waits only for the name the commit event writes | Yes, and what the record shows at 70 ms: a newer request does not end the older publication | No write of the dataset shown replaces "Opening …" while a choice opens (`datasetChoiceOpening`); `dataset-controls-exact-contract`, red before (the box read "Current", 12) |
| The shown dataset's cells growing in place (`refreshOpenCells`) | No (120 cells) | The same rule and case |
| A listing that finishes (`populateDatasetDropdown`), which wrote the shown dataset and then the choice again | Yes, harmless | Its first write skipped while a choice opens |
| A commit's dataset event | No: after the choice began only its own commits | — |
| The choice's own end (`settleDatasetSelectionIntent`), which writes the dataset shown after every end below | — | — |
| A newer dataset change; the person's Cancel; the unkept-work question declined; the shown selection's identity changing without a newer change | No (the test makes no other choice, no Cancel, no step before it; the start fixture is a sample) | Legitimate and silent, or said |
| A cancellation from under the choice while it was not stopped (a reader closed, a worker ended, a pool closed), taken for a stop in five places | Only through a defect under the read, and silent if it came | `isChangeStop`, `unaskedStopFailure`: said as the change's failure (`dataset-reload-outcome`, `dataset-ui-settlement-async-contract`) |
| A failed activation, said by a notice beside the select and an error notification that is gone a few seconds later | By any read failure | Named in the failure output, on screen or gone |
| No end: a hang | — | The opening's notification says what it waits on after the stall interval, and the box keeps "Opening …" |
| The shown dataset's starting view begun late, after the next change had waited for the one under way | No (the start fixture has no starting view); yes with a sample that has one | A restore first stops and waits for one still under way (`published-dataset-state-contract`, red before: "must await its prior owner") |

So the first path put the box back at about 70 ms, and the Loom then did not
publish within 60 s by a cancellation from under it, a failed activation or a
hang, which the lost artefacts would have told; the first path and the silent
cancellation are fixed, and the other two now explain themselves (a failed
test's record, [its row](02_waiting_and_fixed_device.md#testing-failed-browser-test-names-said)). After the fixes the test passed 20 of 20 in Chromium
beside six CPU burners twice, at loads of 8.1 to 17.4 and 16.3 to 22.0.

**A failed test's record** (2026-11-20, a deliberate failure in a temporary spec,
removed: a file Cellucid cannot open, a console error, then an expectation that
fails). Its output named `notification (error, on screen, shown at 2640 ms):
Cannot open this file — "notes.txt" is not a file Cellucid can open. …`, the gone
`Loading field: cell_type` notice, and the console error. A passing run in the
same slot then started by printing the kept failure's folder, and the slot held
it (screenshot, error context, trace; 628 KB) beside the new run's.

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
| Per-spec holds of the page's automatic choices (`drawEveryCellByHand`, `drawEveryCellFromTheStart`, a camera zoomed in before a simulated slow GPU, an "at once" opening that waited for the start sample's record) | 2026-10-28 to 2026-11-01 | Five CI rounds, each patching one spec and finding the next. Replaced by the fixed device | Nothing: a spec about a measured choice sets its own device |
| A bound of 120 s on each contract file | until 2026-11-01 | The shard-capacity contract took 166 s under load. Replaced by a bound on progress (no test finished for 5 minutes) | — |
| The link and the decoding rate left measured in browser specs | until 2026-11-06 | A loaded machine answered its own requests late and the reader planned for a slow link (`open-cells-in-place`, `kept-gene-index`, [its row](02_waiting_and_fixed_device.md#testing-link-decoding-rate-held-too)) | A spec whose subject is the measurement says `'measured'` |
| Four animation frames after a change standing for "a pulse frame has been drawn" | by 2026-11-06 | On a slow renderer the first frame was still the last one drawn (`segmented-point-stores`, hosted Windows Firefox). Replaced by `steadyPulseFrame` | — |
| Forcing SwiftShader onto the whole GPU process (`--use-gl=angle --use-angle=swiftshader --enable-unsafe-swiftshader`) to reproduce a runner locally | 2026-11-07 | It also turns on GPU compositing and GPU rasterization, with Skia Graphite on Dawn over SwiftShader, so every composited frame is drawn on the CPU by the GPU process's main thread, the thread every WebGL context's commands run on. An animation the compositor thread runs on its own (the opening's spinner and indeterminate bar) asks for a frame at every vsync, so the thread is busy with frames all the time and WebGL commands run only in the gaps; the opening could not end, so its animation never stopped (the numbers are above). A spec that fails only under the forced configuration measures that configuration, not the app | To run the automatic level of detail and culling as a runner does, a copy of the tree with `INTERACTIVE_FRAME_BUDGET_MS` set to 0 |
| Startup step deadlines shortened to 400 ms so a spec can expire them (`startup-failure.spec.mjs`) | by 2026-11-12 | Every step raced them, and on a macOS WebKit runner reading the dataset took longer and startup stalled before it reached the request the test holds. The deadlines are held, not shortened, until the test expires them | Nothing |
| Frame-cost verdicts decided by the runner's own software GL and late fence polls (`full-detail-frame-cost.spec.mjs`) | until 2026-11-01 | A frame measured 150 ms faster was called no faster, and a flat 60 ms measured faster on Linux and not on a Mac (two CI runs). Replaced by the fixture GPU timer of `helpers/device.mjs`, which reports each frame's GPU time exactly beside a held page share, so every verdict is the same on every runner | Nothing |
| apt for the Linux CI runner's engine libraries | until 2026-11-06 | One runner in about twenty-four got a connection that trickled, and apt's timeout fires only on silence, so each run lost a job to the step bound whatever retries and timeouts apt was given. Replaced by `scripts/install-linux-engine-libraries.mjs` with a speed floor | Nothing |
| A browser process for a whole shard, and one for each file | by 2026-11-12 | A process per shard retained native GPU state long enough to degrade hosted macOS Firefox; a process per file exhausted WinSock resources late in Windows shards. Replaced by batches of six files and forty tests (Windows: two longer-lived generations of at most 24 files and 90 tests) and process-isolated stress files on the vulnerable hosts | Nothing: the two limits are opposed |
| A fixed ladder of ports 4173 to 4189 with `reuseExistingServer: false` | until 2026-11-12 | Any occupied rung failed all nine batches identically. Replaced by a listen probe before the batches are planned | Nothing |

## Known limits and open items

- **Hosted macOS Firefox runs a phone-sized walk at the edge of its budget.** The runner draws in software, a frame there costs 1 to 2.5 s at a phone's device pixel ratio (2.625 to 3), and Firefox paces the sheet's CSS slides and Playwright's stability checks by those frames: `mobile-sidebar-geometry`'s two phone tests take 68 to 103 s there against the 90 s default (27 runs each, read from the shard logs of December 2026), 7 to 10 s in every other engine and system, and fail when they run over (the failures of 2026-12-15, a nightly and a full matrix, were the budget, each step 4 to 8 s). The same runner holds the slowest tests of the suite at 7 to 10 times their macOS Chromium time (`benchmark-harness`, `state-domains-roundtrip`, `backdrop-looks`, `highlight-selection-feedback`, `presented-layout`, `navigation-mode-ownership`, `agent-chat`'s chat bar failure), and those are the tests that failed there now and then on the nightlies. Measured locally on Firefox with the Apple Software Renderer (2026-12-16): opening and closing the sheet draws no scene frame, and the page's animation frames run every 9 to 17 ms; turning the phone draws two frames, and the first one after the canvas changes size holds the page's thread 9,319 ms at a device pixel ratio of 3 against 3 ms at 1 (the ambient pacer's `lastFrameCost`), far more than the nine times as many pixels. What in that frame costs so much (the drawing buffer's or the multisampled target's reallocation, or a synchronous call waiting on it) is not yet found.
- **Machine load is a poor lever for an intermittent failure on the
  development machine.** WebKit's page processes run at the default priority,
  while what an agent's shell starts (busy loops, the test runner, its server)
  inherits nice 5: busy loops barely slow the page (a walk took the same 5 s at
  a load of 70), and pages with spinning workers starve the runner itself. Two
  WebKit failures seen at loads of 90 to 160 were found by their causes (a
  menu's late scroll event, a wait that held before its action), shown by tests
  that fail with the old code, not by reproducing them under load.
- **The few pixels on hosted macOS Firefox are not explained.** That they are
  that renderer's rounding and nothing else has not been established: they
  were measured on the hosted cell only. No other cell has a bounded
  comparison.
- **Two pixels on hosted Windows Firefox.** Whether the first frame after a
  level change differs there by a defect of that renderer is not known; the
  spec reads steady frames and compares them for equality there as
  everywhere.
- **Where the pixel differences were first seen** (2026-11-01, not reproduced, causes
  unproven). `figure-export.spec.mjs` "the point pass drawn on the page equals the one drawn in
  the worker": on macOS Firefox the two rasters differed at 7 of 15,346 drawn pixels, by at most
  3 levels, all on antialiased rims, alpha included (so not a premultiplication round trip: both
  bitmaps are read through the same 2D canvas). Both are drawn by the same code with the same
  requested attributes in two WebGL2 contexts (an `OffscreenCanvas` on the page and one in the
  worker), so the two contexts are the only input left. The spec compares both contexts'
  descriptions (`rasterContext`: renderer, vendor, granted attributes, samples) before the
  pixels and attaches them with the first 32 differing pixels: the next failure names the input.
  If the contexts differ there, the contract is one context's pixels, not the same pixels from
  any two. `segmented-point-stores.spec.mjs` "flatumap", reduced level: on Windows Firefox 2
  pixels, both on row 359, differed between one store and segments of 4,096 points, with store
  bytes, cameras, level and cells drawn equal; the spec attaches the context (renderer, granted
  attributes, samples) and every draw of both frames (program, mode, first, count, vertex array,
  viewport) of a configuration that differs. On macOS Firefox both patterns timed out (600 s, the
  slow GL above).
- **A slow GPU's cost per pixel.** Only drawing fewer pixels could lower the
  per-frame cost on hosted macOS Firefox (a render scale or antialiasing
  chosen from the measured frame cost). That is a decision about how the
  picture looks, left to the owner.
- **A Chromium page that stops answering for about a minute on a loaded
  machine.** With the machine's load average between 85 and 316 (ten cores,
  other work beside three Playwright workers), a Chromium page now and then
  answered no `page.evaluate` for about 60 s (the spec's 60 s poll for its
  open cells then ended at 0) and went on afterwards: 2 of 198 runs of
  `open-cells-in-place`, `kept-gene-index` and `kept-parts` on main
  (e0aaaebc5), 13 of 426 on the branch that holds the machine, none of 140 in
  Firefox or 176 in WebKit. The page had started (its viewer made, in one
  trace its first frame drawn) and the reads resumed by themselves. Not
  traced; a hosted runner runs one worker, and no CI run of these specs on
  Chromium failed so in the forty runs looked at.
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
  to the test's process as the page hears it. A WebKit run on a Mac a person is
  using can fail this way at any time; the gate's WebKit runs on that machine
  need it left alone, or are read with the annotation.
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
- **The core tier's time is this machine's.** Its margin (median 13.07 s
  against 15 s after wave 3, 11.51 s at wave 1's end) was read at loads of 4.7
  to 24.3 (wave 1's at 4.4 to 7.1), since another project keeps the
  machine at 6 to 13 at rest; a margin read on one run is read against that
  spread. Two folder-scoped text sweeps remain in core files:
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
- **The smoke failure "the sample-dataset selector switches between
  datasets"** (`data-source-coverage-local.spec.mjs:132`, "Loading
  synthetic-development-3d…" at the expectation's end, 2026-11-18) was a browser
  killed from outside at 12:55:03: the test began at 12:55:01.45 and failed at
  12:55:03.69, its expectation having run 0.36 s, not 60 s (the error names the
  expectation's timeout, not the time it waited), and the system log shows every
  Playwright browser of the machine ending within 60 ms of each other, with no
  line naming a cause. No product or test defect: the spec passed 15 of 15
  beside six CPU burners and 5 of 5 beside eight.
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
