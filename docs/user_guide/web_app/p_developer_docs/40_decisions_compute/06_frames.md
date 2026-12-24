# Decision record: Compute, the page's frames while a computation runs

## At a glance

- **What it is.** What keeps the page's frames while a computation runs. The bar is no frame longer than 50 ms
  during any run, in every engine, on both transports, judged where the page draws on a GPU. The page computes nothing and holds no array. The pool is
  two workers short of the cores. A gang's worker count follows the page's own frames (the frame rule). Every
  custom property a script sets is registered as one that does not inherit. The viewer draws no frame it does not
  need.
- **Where it lives.** `app/worker-pool/frame-watch.js`, `app/worker-pool/worker-pool.js`, `rendering/viewer.js`,
  `app/ui/core/published-lengths.js`; the measuring helpers `tests/browser/helpers/compute-run-measure.mjs`;
  browser `compute-scale.spec` and `compute-never-blocking.spec`.
- **What binds it.** The frame rule, not an engine's name, sets the workers. It judges only a wait the page had
  with its thread free. On handed-over buffers a gang's messages go through the page. A kept copy's blobs are read
  with at most 8 MB in flight.
- **Numbers now.** The latest series (2026-11-16, deployed page): Chromium and Firefox hold 17 to 34 ms on both
  transports. WebKit's long frames are listed and traced under Measurements. Earlier series are in {doc}`ledger`.
- **Related.** How the scale spec holds each step: {doc}`02_budgets_and_acceptance`. The gang:
  {doc}`05_engine_and_worker_gang`.

(compute-record-frames)=
## The page's frames while a computation runs

### What it does now

The bar is no frame of the page longer than 50 ms during any run, in every
engine and on both transports ({ref}`compute-record-budgets`). It is judged
where the page draws on a GPU; on a software renderer the frames are
recorded, not judged, since the renderer holds the page's thread for its own
drawing. What keeps
the page its frames:

- **The page computes nothing and holds no array.** The kernels run in the
  pool's workers, the reader worker hands inputs over and takes outputs, and
  on handed-over buffers the page only passes a member's message for another
  on, its buffers transferred ({ref}`compute-record-engine`).
- **The pool is two workers short of the cores**, and the worker count of a
  gang follows the page's own frames (`app/worker-pool/frame-watch.js`): a
  chain during which the page waited over the budget for a frame, with its
  thread free, in most seconds of its runs halves the count for the next.
- **Only what the page waited for counts.** The watch takes the page's own
  part off each frame before anything is concluded:
  - *What held the page's thread.* A heartbeat runs beside the frame clock
    (a timer every 8 ms). Where two answers of the thread (a beat or a
    frame) are 25 ms apart or more (half the frame budget: a hold that long,
    with the display frame after it, is a late frame or most of one), the
    thread was held between them, and that time less one period is taken off
    the frame it fell in. What is left of a frame is how long the page
    waited for it with its thread free (`longestWaitMs`). A frame's own
    length is the shorter of its two clocks: when its callback ran and the
    timestamp the engine gave it.
  - *What the page drew.* The viewer answers the scene frames it has drawn
    and whether the GPU still runs the commands of the last
    (`viewer.getDrawnFrameWork()`, the fence the ambient frame pacer already
    keeps; `app/main.js` hands it to the watch, `setPageDrawingProbe`). A
    frame that closes while a scene frame was drawn since the frame before,
    or while the last is still on the GPU, and the frame after it, are not
    judged at all.

- **A run is judged by its typical second.** A gang takes its cores for as
  long as it runs, so the frames it keeps from the page are late all the
  while; a late frame now and then is something else, and a longer run meets
  more of them. The watch takes the longest wait of each second of the runs,
  and the one half the time is at or over is the run's (`waitMs`). A chain
  under three seconds has no typical one and judges nothing.
- **Every change of the count is a trial** (`learnFromFrames`). Late, the next
  chain takes half the workers. Kept from its frames by the gang, the page
  then waits about half as long; a wait nearer to what it was has another
  cause (another program on the machine, a page composited on the CPU), and
  the workers are given back. Two chains in a row in time double a lowered
  count, and a raise whose chain is late is taken back. A trial that failed
  makes the next of its kind wait twice as many chains. So one run's frames
  cost the next at most about twice its time, and the count always finds its
  way back. It is this page's alone, never kept for the next visit.
- **A custom property a script sets does not inherit.** Every custom
  property the page's scripts set while it is used is registered as one that
  does not inherit (`@property … { inherits: false }`, beside the rule that
  reads it) and set on the element whose rule reads it, with twelve listed
  exceptions that elements inside one part of the page read by inheritance.
  The three lengths other parts keep clear of
  (`--agent-panel-inline-size` and `--agent-dock-block-size` from
  `app/agent/dock.js`, `--select-bar-block-size` from
  `app/ui/modules/select-bar-placement.js`) have eight readers in different
  places; `app/ui/core/published-lengths.js` sets each on every one of them
  (`publishLength`) and gives what is published to a reader added to
  `<body>` later (the opening's panel, the history tour's bar, the camera
  path's transport and caption, the notification cards).
- **A graph released or replaced with no edges shown draws no frame.**
  `setShowConnectivity`, `clearEdgesV2` and `clearKnnEdges` invalidate the
  frame themselves, only when edges were drawn or a k-NN gesture was on
  screen (`rendering/viewer.js`).
- **The viewer draws no frame for the layout it shows.** `setViewLayout` marks
  a frame only when the layout or the active view changes, beside the other
  setters the app pushes unchanged (`SELF_INVALIDATING_VIEWER_METHODS`): the
  view controls push the layout and the active view on every refresh of the
  interface, and a computed `var` column landing (gene selection's
  `highly_variable`) publishes the gene list again, whose refresh pushed the
  layout: on Suo in the test browser (software WebGL) that frame of every cell
  held the page 0.7 to 1.9 s after gene selection landed.
- **On handed-over buffers the page passes buffers of at most 1 MiB, and none
  back**: a buffer larger than the room the page's collector has left starts a
  full collection on the page's thread ({ref}`compute-record-engine`).
- **A run's frames are measured from the page at rest to the page at rest**
  (`tests/browser/helpers/compute-run-measure.mjs`): `runMeasured` waits for
  the viewer to settle and every view to be drawn from its final geometry
  before it dispatches, and watches the frames until the page is at rest again
  after the landing, so a frame of something still under way when a run starts
  is not the run's, and every frame the run causes, its landing's included, is.
  The frame callback records the interval between two frames and nothing else.
  The working set's parts (`_cellucidWorkingSet`, a copy of the memory model's
  parts, `data/memory-budget.js` `workingSetParts`) are read at each change of
  what the model counts (`_cellucidMemoryChanges`, its `onMemoryChange`), so a
  part held between two events of the queue is still counted. The whole report
  (`_cellucidMemory`, which sums every holder of every thread, 5 to 12 ms of
  script) is read once, before the run, for the room the run is planned in.
  Each record says the longest one read of the parts took (`sampledMs`), what
  the measurement's own sampling cost the page's thread.
  The waits for rest are one question each
  (`tests/browser/helpers/dataset-ready.mjs` `waitForPageAtRest`, one
  `page.waitForFunction`): the page looks every 100 ms on its own timer, never
  in a frame, and answers once it is at rest (or, when the wait runs out, with
  what was still under way), so nothing the driver asks lands in the frames
  the run measures. `compute-run-measure-contract` holds it on a page
  stand-in whose clock, frames, timers, queue and memory model it drives.
- **A kept copy is read with 8 MB in flight.** The reads of a kept result's
  blobs hold at most 8 MB between them beside their count
  (`formats/zarr/stores/mapped.js` `BYTES_IN_FLIGHT`, `stores/common.js`
  `createLimiter`'s `bytesInFlight`): a kept array's 4 MB chunks are read
  two at a time, small ranges still sixteen at once, and a read longer than
  the bound runs alone.
- **A worker is one file on a deployed page.** A page served under any name
  but this machine's runs its bundle and starts each worker from one bundle
  file ({doc}`../38_decisions_testing_and_hosted_runners/04_build_code_cache_and_tools`). The pool's workers
  start inside a first run; the gang's workers are ended at each chain's close
  on both transports, which is the one sure release of each worker's arena (the
  memory the model stops counting), and their replacements are started right
  after it, each loading only the program of its run with its first task. No
  worker is started before the first run.
- **The pool starts its workers one a frame** (`app/worker-pool/worker-pool.js`
  `_initializeWorkers` and `_restartGang`, through `utils/next-frame.js`
  `yieldToFrame`): each start waits until the page has drawn a frame since the
  one before it, then runs on the macrotask after that frame; on a page that
  draws no frame (hidden, or hidden meanwhile) and in a worker's thread it is
  the next macrotask. A module worker's start is work on the page's thread: the
  engine's own (making the worker, its address with what the page hands it,
  `startWorker`'s `withHanded`), and under a test driver the driver's hook for
  each worker. Starts a macrotask apart could all land in one frame, since the
  browser draws when it chooses and several ready macrotasks in a row run before
  the next frame; a gang's close puts its eight starts in the frames the run that
  closed it is landing in, the busiest of a run. The frame keeps apart what each
  start does as it is made, not what it brings later: a worker's script reaches the
  page 2 to 5 ms after its start (WebKit takes it on the page's thread), and a frame
  due already, after a rest or a long task, is drawn within a millisecond in every
  engine, so a second worker can be made before the first one's script has come, and
  the two scripts are then one hold. What bounds that hold is the script's size
  ({ref}`testing-decisions-build`). The one loop of these starts
  (`_startOneAFrame`) waits before each start until the page is not being left
  (`utils/page-leave.js` `untilPageStays`), as does a worker replaced after a
  cancelled task (`_replaceWorker`): they are the pool's own schedule, not
  something asked now, so a page being left starts none of them, and they
  come once it shows it stays, never once it is left. Each start's answer is
  taken as it comes: a worker whose script cannot load fails the pool's start
  with what the server answered, once every start has been made, and leaves
  nothing unhandled.
- **Every character the interface writes is one its font holds, and every mark
  is a shape.** A character the page's font does not hold has the engine search
  the system's fonts for one that does, synchronously, inside the layout that
  first shows it (Chromium: `FontCache::FallbackFontForCharacter`). Every mark
  drawn beside or instead of words (a history row's node, flags and toggle, the
  step details' warning, star, lock, fork and copy, the status line's stale and
  memory warnings, the branch picker's marks, the notification icons, the replay
  report's outcomes, carets, checks, crosses, the sidebar toggle, undo and redo,
  the welcome and failure cards' icons, the vote counts) is a shape of one set,
  `assets/css/components/_shapes.css`: a 12-unit SVG file of the site
  (`assets/img/shapes/<name>.svg`) used as a CSS mask over a box filled with
  `currentColor`, on `<span class="shape" data-shape="name" aria-hidden="true">`
  (`ui/components/shape.js` makes it; a page writes it). Each shape is a file of
  its own, not a fragment of one sprite (the engines read a fragment in a mask
  URL differently), and its rule names it directly, not through a custom
  property, so the URL resolves against the stylesheet at any page depth. A page
  whose policy allows images from the site alone (`img-src 'self'`: the 404
  page, the reading pages, the sign-in windows) loads it, where an image written
  into the stylesheet (`data:`) is refused and draws nothing. A
  history row's marks are named by `model.js` `rowMark` and drawn from
  `ui/modules/state/shared.js` `ROW_MARKS`, each naming its shape. A mark is
  decorative; its element says its meaning in words. Characters inside words
  (→ ≤ ≥ ∞ χ η ε θ α ₀₁₂ ← ⇧ ⌘ ★ č ž) are held by a second face of Inter,
  `assets/fonts/inter-symbols.woff2`, declared with its `unicode-range`,
  preloaded and taken up by the page itself once its styles are in
  (`index.html`, `CELLUCID_STYLE_GATE`: a face with a range loads only once
  text needs it, and the text laid out meanwhile would take the next family,
  the search again). The interface decision is
  {doc}`../35_decisions_interface`'s.
- **The history list's rows are measured to the fraction of a pixel**
  (`ui/modules/state/graph.js` `draw`, `getBoundingClientRect().height`), and
  the list scrolls exactly when its rows' total passes its most (its
  `max-height`), not when the total passes the height laid out before the draw.
- **The history row's hover hint is shown for the row under a resting
  pointer**, asked again once a scroll of the list rests (`graph.js`,
  `pointerAt`): the row under the pointer is found when the hint is due
  (`elementFromPoint`), not when the pointer arrived.

#### What is the engines' and the driver's

A frame row, a time or a memory row of the scale spec that is red in Firefox or
WebKit is read against the same page in the same browser build with no driver
attached: the bare harness opens the app as the spec does and drives itself,
with three readings that tell whose a frame is. A heartbeat on the page's thread
(a timer every 8 ms whose gaps over 25 ms are the times the thread was held, the
frame watch's own rule) says whether the page was busy; the Gecko profiler,
started with the browser (`MOZ_PROFILER_STARTUP`) and dumped by `SIGUSR2`, gives
every process's main thread, the compositor, the renderer and the IPC markers in
Firefox; macOS's unified log gives WebKit's and the kernel's memory-pressure
lines, matched to each frame by clock, beside `sample` of the page's process and
its footprint each second. What it found:

- **Firefox under Playwright: every response costs more the more the page has
  had.** Playwright's Firefox driver, Juggler (`NetworkObserver.js` in the build's
  `omni.ja`), gives every HTTP channel of the page and its workers a traceable
  listener, so each response's bytes are read on the parent process's main
  thread and copied into a JavaScript string, and keeps every response of a page
  in `ResponseStorage`, a `Map` it never deletes from; past its 100 MB it evicts
  by walking the `Map` from its start, through every entry it evicted before.
  Handed PCA in Firefox (Firefox and WebKit report no device memory, so the
  page plans from 8 GiB and re-reads the matrix on all 23 traversals, 122,689
  requests) took 327 to 343 s for a price of 105 s. The same QC pass seven times
  in one page took 4.23 rising to 6.38 s through Playwright (also with tracing
  off, no request listener and no persistent context) and 3.07 to 3.33 s flat in
  the same Firefox build with no driver; Chromium through Playwright 2.77 to
  3.12 s. A page on a local server that fetches 60,000 responses of 32 KiB, six
  at a time, takes 2,872 ms for its first block of 6,000 rising to 7,033 ms for
  its tenth (52.1 s) under Playwright, and 1,729 to 2,450 ms a block, flat
  (22.4 s), with no driver.
- **WebKit under Playwright: the Web Inspector records every request.**
  Playwright attaches WebKit's inspector to every page with its network agent
  on; each time the document drops a cached resource it scans every request the
  page made (`NetworkResourcesData::removeCachedResource`), on the main thread,
  and a worker's reads wait for it ({doc}`../38_decisions_testing_and_hosted_runners/measurements`).
  Bare, WebKit's shared Prepare has every frame at most 29 ms (PCA 29 ms against
  61 to 132 through Playwright), its neighbors' frames 18 to 55 ms (49 to 147),
  and a handed Leiden 22 and 19 ms (134 and 92).
- **WebKit: its memory-pressure handler at the content process's 2,048 MB
  limit.** Every WebKit frame over 50 ms in the handed runs, bare, holds the
  page's thread 37 to 64 ms and contains WebKit's "Received memory pressure
  event" or the kernel's "exceeded mem limit: ActiveSoft 2048 MB" line for the
  page's process; the page's main thread is then in WebKit's
  `logMemoryStatistics` and `releaseMemory`. Handed neighbors take the footprint
  from 0.86 to 2.55 GiB in two seconds: each of eight members writes its own copy
  of the latent space, the forest and the snapshots (300 to 400 MB a member),
  because every unit of the search reads every cell's lists; a UMAP from the
  stored graph stays under 1.75 GiB and has no frame over 24 ms. Handed PCA's
  frames are the same handler, and its memory after the run is WebKit's
  allocator keeping a first large run's pages ({ref}`compute-record-engine`,
  Measurements, the handed gang's memory in WebKit): free inside the allocator,
  given back once a later run has reused it.
- **Firefox's late frames are its frame pipeline waiting for cores.** Through
  Playwright, alone, Firefox's handed graph test passes in 3 of 3 runs with every
  frame 17 to 25 ms when the machine's other load stays down, and 3 of 4 on the
  wave's final code: the failing run's longest frame, 92 ms after the first UMAP
  landed, came as another project's processes took the one-minute load from 8.3
  to 15.9. A dose of eight CPU burners makes Firefox's frames long in every UMAP
  (42 to 76 ms during the layout, 66 to 133 ms after it lands) while Chromium
  under the same dose holds every frame at 17 to 33 ms; in the dosed Gecko
  profile the page's main thread used 0.1 to 0.6 ms of CPU in the long frames
  during the layout, and its vsync notifications came 29 to 60 ms apart instead
  of every 16.7 ms. In the bare harness the late frames are the parent's software
  composite (headless Firefox composites on the CPU) of 35 to 114 ms while a gang
  runs (30 to 40 ms with no gang), at the step's turn and at the history list's
  30-second clock; the page relayed 24,641 messages (15.3 GiB) in a first UMAP
  and spent 161 ms in their handlers, none over 4 ms.
- **WebKit, neighbors then UMAP at Suo on shared memory** (2026-12-10, load 6.3 to
  16.8): a 56 ms frame in the neighbors step in which the page's thread did not answer
  an 8 ms timer for 53 ms, with no callback of the page's own (message, timer, animation
  frame, listener) of 12 ms or more in it; and in the second UMAP gaps of 83 and 57 ms
  while the thread answered its timers within 13 to 14 ms. No memory-pressure event of
  the page's process in either: the first is the engine's work on the page's thread, the
  second frames the engine did not present while the thread was free.
- **WebKit, doublets by sample at Suo on handed-over buffers** (2026-12-10, alone): frames of
  62 to 188 ms in each run, as PCA starts on the second part's workers and the gang writes
  its 3.4 GB for the first time; the page's thread waits on WebKit's own locks, with a memory
  event of the page's or the GPU process within 0.1 s; the page's script there takes 5 to 11
  ms. Its repeats are slower than its first runs (708 and 780 s against 537 and 538) by the
  driver: without Playwright 550 then 544 s.
- **Firefox, doublets by sample at Suo, handed over, through its driver** (2026-12-10): a
  repeat of the run takes 1,128 to 1,135 s where the first took 689 to 693, the requests the
  same and the host as fast: the wait between requests grows from 4 to 16–17 ms through
  Juggler (above), and without Playwright the two runs take 539 then 537 s. One row of three
  had gaps of 58 and 75 ms about 20 to 30 s into a run, also with no driver: not traced.
- **Chromium, Palantir's landing at Suo on handed-over buffers** (2026-12-10, 5 of 5 runs): a
  frame of 52 to 96 ms, a forced style and layout of 68 ms when the history list reads a row's
  height. The page's, not the engine's: the layout's font search for a history row's mark,
  fixed (Decisions, 2026-12-12).
- **Firefox, doublets by sample at Suo on handed-over buffers** (2026-12-10, load 5.6 to
  16.1): gaps of 91 to 94 ms at the start of the run fall where the Gecko profiler shows
  the page's main thread waiting for a task (20 ms of its CPU in a window of 180 ms, no
  collection and no script of the page's; the run's one busy worker 39 ms): the thread
  was not held, it was not woken.

#### Frames, the GPU and one Suo opener

- **The frame bar is on main-thread frames.** `tests/browser/helpers/compute-run-measure.mjs` reads the Long Animation
  Frames API where the engine has it (Chromium): the frames over 50 ms that held the page's thread, each with the
  script that held it longest, counted under what the run was doing when the frame started. The gaps between
  animation frames are kept beside it and are the bar where the engine names no main-thread frames (Firefox, WebKit).
  One frame watch serves a run, a gesture (the scrub) and a save (`watchFrames`).
- **Chromium draws on the GPU in the scale spec** (`scripts/lib/browser-launch.mjs`), the whole file.
- **One Suo opener**, `tests/browser/helpers/suo-sample.mjs`: by its link (deployed or not, isolated or not, panels
  open or not) or from its folder, every cell open; used by the scale spec, the never-blocking spec, the clustering
  walk on Suo and workflow 3. CI's `viewers` job runs every spec that imports it in its part `suo`
  ({doc}`../14_testing_ci_and_release_process`).

### Decisions and why

Of 2026-11-15, but the last three rows, of 2026-11-16. Each cause was found
by timing, in the page, every entry of script into its thread and every
WebGL call, and listing what ran inside each long frame.

| Decision | Why | Rules out |
| --- | --- | --- |
| The notification stack's size is a registered, non-inherited property set on its one reader | It was written on the root element, and a custom property is inherited: each card that came, grew or left had every element of the document compute its style again, inside the frame's rendering step (so no script showed in any trace). On the 561,947-cell dataset (5,414 elements) that was one frame of 67 to 78 ms in WebKit for each such change, at rest as well as during a run: the job's card at one second, the read's card, the cards leaving at the end. On a 3,696-cell dataset (4,586 elements) it was 41 to 48 ms, just under the bar, which is why it was only seen at scale | Publishing it only on a phone layout (a phone is where the property is read and where the engine is WebKit); leaving it inherited on the scroll box (the menu holds most of the document's elements) |
| Every custom property a script sets is registered as one that does not inherit and set on the element whose rule reads it; the lengths the select bar and the agents' dock publish are set on each of their readers by one module | The notification stack's defect was one of a class: a property written on the root or on `<body>` at run time has every element of the document compute its style again. In WebKit on a page of 5,478 elements a write of each on the root cost one frame of 80 to 145 ms; registered and set on its readers, 17 to 18 ms. The dock writes its two on each change of the sidebar's class or style and of the window's size, the select bar its one as a selection goes on. `--agent-panel-width`, written by the dock and read by nothing, went with its writer's line | An inherited property on `<body>` (28 to 59 ms a write: `<body>` holds the document); one cut off at the sidebar (it restyles whatever stands beside the sidebar, a floating panel included); handing a registered property down by `inherit` (below: WebKit does not follow it); registering the properties that descendants read (a floating panel's height, the history graph's row columns, the Cell info card's columns, the cell layers' two colors): each would need its readers set by hand for no measured gain |
| The three viewer calls that release a graph invalidate the frame only when something drawn changed | A data-mapping step that changes the graph, a computed graph landing as the mapped one included, turns the edges off, clears the edge layer and drops the k-NN tool's graph, and each of those calls counted as a change of the picture. One frame of every cell followed: 250 to 680 ms in the suite's Chromium, 73 to 113 ms in WebKit, 9 ms in Firefox. Nothing was uploaded or freed in that frame (no buffer or texture call over 1 MB, no WebGL call over 4 ms): the edge buffers were not the cost. The same path serves stored and computed graphs ({doc}`../24_decisions_graph_edges_at_scale`, {doc}`../28_decisions_rendering_layers`) | Slicing the edge buffers' upload and release across frames (the first reading of the profile) |
| (2026-11-18) The viewer marks a frame for `setViewLayout` only when the layout or the active view changes | A gene selection landing redrew every cell for nothing, 0.7 to 1.9 s a frame on Suo where WebGL is drawn in software | Leaving `setViewLayout` under the blanket rule that every public setter marks a frame |
| (2026-11-18) A run's frames and memory are sampled apart: the frame callback records intervals only, the memory model is read at the queue's events and on a timer | Reading the memory model in every frame callback (5 to 12 ms) lengthened the frames being measured; a timer alone counted a chain shorter than its interval (QC flags', about 100 ms) at 0 bytes | One sampler in the frame callback |
| (2026-12-12) A measured run reads the working set's parts at each change of the memory model, and the whole report only once, before the run | The sampler read the whole report at each change, which sums every holder of every thread: one read cost up to 28 ms in WebKit handed and 11 ms in Firefox at wave 5's gate, inside the frames it measured, while the measure needs only the parts | The whole report at each change; a timer |
| (2026-11-19) The handed PCA's long frame is the system's memory compressor, fixed in what the gang holds (the fold), not in the cores | Every PCA wait over 10 ms (17 of 17) fell within 400 ms of the compressor at full stroke, while the page's process's workers ran 0.1 to 1.4 threads; the bursts came when the eight members first wrote their copies of Ỹ. With the fold, the bar held in 10 of 10 handed runs | A core budget during a pass (built, measured, taken out: {ref}`compute-record-engine`) |
| On handed-over buffers a gang's messages go through the page | Firefox routes a message between two workers of one page through its parent process, on one thread (`PMessagePort::Msg_PostMessages`, on the CPU 95% of the late frames' time in a profile), and that thread also sends the page its frame ticks (`PVsync::Msg_Notify`); while it copies the gang's bytes the ticks wait (gaps of up to 80 ms). The page's thread itself was idle: a 4 ms timer on it was never more than 18 ms late. A page's own workers are reached inside its process | Ports between members; smaller pieces (1 MB: 83 ms frames; 64 KB: 282 ms); fewer workers as the only answer (three: 35 ms, at 132.8 s for a UMAP against 76.3 s on eight) |
| The frame rule, not an engine's name, sets the workers | What leaves the page its frames depends on the machine and on what else it runs | A worker count for Firefox, another for WebKit |
| The frame rule judges only a wait the page had with its thread free and nothing of its own being drawn | The rule was built on the longest interval between two frames. That interval is long for two reasons that call for opposite answers: the page was ready and the frame did not come (the gang, or the machine, kept it from the page), or the page made the frame late itself. A person who colors the view by a field, takes a step back or opens a row while a layout runs owes the page a frame of every cell or a layout of the panel; counted, each such action lowered every later computation of the page. Before the change, on the 561,947-cell dataset with a UMAP on 8 workers: in the suite's Chromium two color-by actions gave frames of 10.4 and 11.9 s and the rule answered 1 worker; in Firefox one color-by gave a frame of 82 ms, all of it the viewer's own upload and draw on the page's thread, and the rule answered 5 | Counting a frame only when no action of the page ran in it (the page has no list of its own work: a landing, a restore, a panel's layout); the Long Tasks and long-animation-frame entries (Chromium only); taking the viewer's last frame cost off the next frame (a GPU's pipeline hides the first frames of a burst; the fence says when the GPU has finished); leaving the frames of the page's own drawing in the count with their held time off (where a GPU draws the frame the thread is free and the frame is as late) |
| The thread counts as held from a gap of 25 ms between two of its answers, half the budget | A lower threshold reads a free thread that a busy machine wakes late as held; a higher one lets a hold of the page's own slip through (both measured, "Tried and reverted") | 16 ms (two heartbeats); 34 ms (the budget less a display frame) |
| A frame is as long as the shorter of its two clocks says | Under a mesh of ports Firefox's frame timestamps jump further than its callbacks are apart; the other way round, a callback that a task of under 25 ms puts off reads longer than its timestamp | The callbacks alone (counted 48 ms in Firefox where no frame was over 50 ms by its timestamp); the timestamps alone |
| (2026-12-20) A run is judged by the longest wait of its typical second, not by its worst frame | One late frame decided every later run of the page. Traced on the 561,947-cell dataset in WebKit on 46 cores, four chains in a row taught 44, 17, 2 and 1 worker, and none of their late frames was the gang's: 5 of 1,457 in a UMAP, the page's thread never waiting for a core; one of 459 ms in a Leiden with about 29 cores idle; and, on two workers, the frame behind each pass of WebKit's memory handler, which runs every 30 s once the page's process is large. The same UMAP then took 34 to 538 s. Over every run recorded, the seconds with a late frame were at most 39% in a run over two seconds, and nearly all of them where the page really was overloaded, so the half needs no tuning | The share of time inside late frames (a single 459 ms frame is 3% of an 18 s run, and an overloaded page's 14 to 29%: no constant fits short and long runs); a high percentile of the frames (hundreds of good frames hide one late frame in every second); a larger budget (the same rule with rarer accidents) |
| (2026-12-20) Every change of the count is a trial by halves: a lowering that does not shorten the wait is undone, two chains in time double a lowered count, and a trial that failed makes the next of its kind wait twice as many chains | The page cannot tell the gang from another program or a software compositor by one run's frames, but it can by two: the gang's wait falls with its workers. The guard the rule had for this, the frames before a chain's first run, never judged one: a chain runs as soon as it opens, and the window held no frame in any chain traced. A lowering scaled by the wait went from 17 workers to 2 in one step, and a raise of one worker a time would need over a hundred chains to bring back 44. A halving costs a run at most about twice its time, and is a large enough step for the next run's frames to show whether it helped | The budget over the wait, as before; one worker at a time; judging against the frames of the page at rest (the watch would have to run while nothing does) |
| (2026-12-20) The count is the page's alone, not kept across visits | On 4 and 8 cores with nothing else running, no engine was late in its typical second at any count (Measurements), so what lowers the count is what else the machine ran at the time, which says nothing of the next visit. Kept, one busy hour slowed the runs of every later day | The browser's storage under the browser and its cores, as before |
| A kept copy's blobs are read with at most 8 MB in flight | WebKit serves a worker's `Blob` read through the page's own thread, and the answers of reads that end together are handled there back to back: sixteen 4 MB chunks read at once held the page's thread for the whole read (42 to 48 ms for 256 MB on a bare page; pieces of 51 to 217 ms in the product). The cost is taken in every engine for one implementation: a kept copy is read at 2.7 instead of 4 GB/s in Chromium and 1.7 instead of 2 GB/s in Firefox; in WebKit it costs nothing (83 ms against 80 to 87 ms for 256 MB) | A bound of 4 MB, one chunk at a time (the same frames as 8 MB); a synchronous access handle for the reads (26 to 52 ms for 256 MB where there is a file system, and no Blob at all, but it is exclusive in two of the three engines, and a kept result is read by every tab that shows it); a path for WebKit alone |
| `compute-never-blocking.spec` launches Chromium on the machine's GPU and refuses a software renderer; it holds each action during a run to a longest frame of 100 ms and the frame rule to its count | The spec holds what a person feels of the page while a computation runs, and a person's browser draws on the GPU. The suite's headless Chromium draws WebGL on the CPU, where a frame of every cell takes hundreds of milliseconds at rest and seconds under a gang ({doc}`../38_decisions_testing_and_hosted_runners/03_hosted_runners_and_engines` has the row). 100 ms is what answers a person at once; the frames of the run with nothing done stay the scale spec's (50 ms) | A frame time of a page under computation taken on a software rasterizer; the suite's launch changed for every spec |
| The scale and never-blocking specs open the app as a deployed site (`DEPLOYED_APP_ORIGIN`) in every engine, and the scale spec in a window with a file system | From this machine's own name every worker starts from its sources, tens of module files each, and in WebKit each of those loads crosses the page's thread: a gap of 62 ms on the 95 requests for the pool worker's modules in a first run, 85 and 104 ms on a decode worker's. A person's browser gets the bundle, where a worker is one file. A window that keeps nothing has no file system in WebKit, so a kept result would be a Blob in memory there, as in a private window, not the file an ordinary window keeps ({doc}`../38_decisions_testing_and_hosted_runners/03_hosted_runners_and_engines` has the rows) | Frames of a page served from its sources taken as a person's |
| The handed gang's workers are ended at each chain's close and started again right after it; no worker is started before the first run | On the deployed page the eight starts inside a first run and the eight restarts at each chain's close cost no frame over 50 ms in WebKit (worst gap of the thread 14 ms; Measurements): the frames that fell on worker starts were the sources' module loads. Ending a worker is the one sure release of its arena | Keeping the handed gang's workers across chains; starting workers before the first run |
| (2026-11-22) A page being left starts none of the pool's workers (`untilPageStays` before each start of the pool's own schedule: its start, a gang's restart, a replacement); a worker started on demand (a plot's point worker, the reader) is not held, as it is asked by something running now | Since the starts are one a frame, a gang closed by a run's end still starts workers for about eight frames after the run answers. The determinism spec then changed the host's isolation headers and navigated: the page's `beforeunload` came 1 ms after the navigation began, and the starts after it were answered without the headers, which an isolated page cannot take a worker without. WebKit reports each refusal as an error of the page itself, before the worker's `error` event, whether that event is cancelled or not ({doc}`../38_decisions_testing_and_hosted_runners/04_build_code_cache_and_tools`), so the only cause the app owns is starting a load for a page that is going | Marking the worker's error handled in the pool's `onerror` (WebKit's page error comes anyway); a start waiting for the page in the worker script (a start on demand must not wait for a key press) |
| (2026-11-22) The pool's start takes each worker's answer as it comes and throws the first failure once every start has been made | The start pushed each worker's acknowledgement and went on waiting for the next frame; a worker that failed to load rejected those already started while nothing listened yet (`Promise.all` came after the last start), so a run that said rightly why it stopped also left two unhandled rejections | Awaiting each start before the next (a start would wait for the worker to load, not for a frame) |
| (2026-11-22) The waits for rest of a measured run are one `page.waitForFunction` that the page answers on its own 100 ms timer | The wait polled through the driver (`expect.poll` around `page.evaluate`, and a locator first): Firefox's driver evaluates each question through its debugger on the page's thread, parsing it again, 6 to 9 ms of a frame, and the scale spec waits for rest inside the frames it times | A poll at a longer interval (fewer, not none, of the measurement's own costs in its frames) |
| (2026-11-22) The pool starts its workers one a frame, at its start and when a gang is started again after its close; a close still ends the gang's workers at once | A frame is not a task: starts spaced a macrotask apart could all land in one frame, and a gang's restart lands in the frames a result is being shown in. Under Playwright's Firefox driver each start and each end also runs the driver's hook on the content process's main thread (`FrameTree._onWorkerCreated` → `nsIWorkerDebugger.initialize`, inside the `Worker` constructor). Ending the workers at once keeps the run's end (`close` answers once they are ended) and the memory model's count where they are | Starting the closed gang's workers only when the next task or gang needs them (every next run would wait for eight starts, and the price's start term and the pool's one lifecycle would change, for a share of a frame the pacing bounds); ending the workers one a frame too (their memory counted eight frames longer, the run's end waiting for them) |
| (2026-12-20) The pool's next start waits for a frame alone, not for the script of the worker before it, though two scripts can then meet in one hold | Traced in the three engines: a frame asked for after a rest or a long task came 0 to 1 ms later, before the script. A wait for the script too, given up once two frames begun since the start had passed, kept the scripts apart, but with the server 50 ms away and the script not yet held by the browser, eight workers were ready in 360 ms against 330 in Chromium and 349 against 336 in Firefox (medians of 10, an AMD EPYC 9745), which hold nothing there; without the bound, up to 300 ms later where each start asks the server again. The bundles' smaller script shortens the hold at no cost | Waiting for each worker's script before the next start, bounded by frames or not |
| A kept result is read as a `Blob`, 8 MB in flight; no reader through a synchronous access handle is built | Measured on a bare page: a synchronous access handle reads 256 MB in 18 to 19 ms in WebKit against 90 to 169 ms as `Blob` reads, faster in Chromium and Firefox too (52 and 26 ms against 58 to 133 ms), and never touches the page's thread. But the WebKit hold it was meant to cure falls between the reads, with a file as with a Blob in memory (Measurements). A handle is exclusive per file in Firefox and WebKit while the reader holds a kept result's path shared across tabs, so its reads would open, read and close under an exclusive Web Lock by path, or read the `Blob` while another tab holds the file, and a window without a file system keeps the `Blob` reader anyway: two readers, for a read rate alone (a decision left open) | Two readers of a kept result built for a frame they do not cure |
| (2026-11-20) Firefox's and WebKit's Prepare budgets are set from Playwright runs alone, with the driver's share said beside the handed PCA and chain rows | Through Playwright a request costs more the more the page made (Juggler's `ResponseStorage` in Firefox, the inspector's request records in WebKit), and handed PCA re-reads the matrix 23 times there: the same QC pass seven times took 4.2 → 6.4 s through Playwright and 3.1 to 3.3 s flat with no driver | Timing Firefox and WebKit outside Playwright for the budgets (a second measuring path, planning otherwise than the spec's fixed device); larger reads to need fewer requests (the app changed to hide a test's driver) |
| (2026-11-21) Prepare's budgets of all three engines are reset by the one rule on the wave's final code, from runs at the machine's load of the day (5.8 to 8.0) | The machine's idle load is now 6 to 13 from another project, so runs at a load under 4 cannot be had; a rule applied to some rows and not to others is two rules | Keeping the rows measured at a load under 4 where only the machine moved |
| (2026-11-21) The scale spec's Prepare memory and stored-bytes bars are soft, as its price and frame bars were | A bar red by design (WebKit's "held beyond the model") ended the test before its price, frame and budget bars, which were then never asserted in WebKit's Prepare runs | — |
| (2026-11-21) No engine change for the handed gang's late frames in Firefox and WebKit, nor fewer members to stay under WebKit's threshold | Nothing the engine runs is on the page's thread in those frames (the heartbeat, a counter of the page's message handlers, the profiles), and the relay is a quarter of a percent of the page's thread through a handed UMAP. WebKit's pressure threshold is non-fatal and one engine's; fewer members would make every handed neighbors run slower for a pause of 50 to 90 ms once a crossing. No app change may hide an engine's or a driver's own behaviour | Fewer members on handed buffers; an engine-specific reading of the footprint; fewer page paints during a run |
| (2026-12-12) Every character the interface writes is one its font holds: every mark is a shape of one set, and the characters beyond Latin inside words come from a second face of Inter loaded as the app starts | A symbol the page's font (Inter's Latin subset, then `system-ui`) does not hold has the engine search the system's fonts for one that does, inside the layout of the first element that shows it. Chromium's trace of handed Palantir's landing at Suo names it: the State panel's frame callback measures the row it wrote (`graph.js` `draw`), and that forced layout is `InlineNode::ShapeText` → `FontCache::FallbackFontForCharacter`, 11.6 of its 12.5 ms on a quiet machine, 42 of the frame's 73 ms in a loaded run, 100.6 of 129 ms in another (Measurements). The row Palantir's landing adds is the first folded run of view steps, whose mark was `⋯`. Drawn, the marks also look the same on every system and in every engine | Laying the symbols out once at the panel's creation (the cost moves to the opening, and comes back with any symbol added later); a font of our own holding the marks (a second font file for the marks, and the emoji lock has no outline in any text font) |
| (2026-12-12) Every invalidation before that layout was checked first | The invalidation trace of the landing frame shows a small layout: 20 or 21 objects dirty, the rows the list had just written; the page's other writes of that frame (the field selectors' options, the notification's card, the mapping controls, the memory chip) were laid out by the sidebar anchor's own read, 1 ms each. No property on the whole document was involved, so there was nothing to move off the document: the time was the text shaping of one new row | Keeping a write off the document, as for the notification stack's property: the trace named no such write |
| (2026-12-12) A history row's height is measured to the fraction of a pixel | A row 34.1 px tall measured by `offsetHeight` (a whole pixel) placed the next row 0.1 px into it, and the last one past the list's height, so a list whose rows all fit scrolled by a fraction of a pixel. In Firefox a hover then scrolled the list, and the hint it asked was cancelled by that scroll | `Math.ceil` of each height: a gap under every such row |
| (2026-12-12) The history row's hint follows the pointer through a scroll | A scroll moves the rows under a pointer that stays where it is, and no engine is bound to say so with a pointer event: Firefox dispatches the scroll a Playwright hover makes after the `pointerover` it made, and nothing after it until the pointer moves, so the hint the hover asked was cancelled for good. The hint is now asked again for the row under the pointer once the scroll rests | Not hiding the hint on a scroll (it would then name a row the scroll moved away) |

#### Frames, the GPU and one Suo opener

- **The scale spec draws on the GPU.** A recolour of every Suo cell on the software rasterizer leaves 267 to 317 ms
  between frames with no script in them, and its rasterizer takes the cores the workers are timed on; a person's
  browser draws on the GPU, and what the page's own work costs a person is its main-thread frames.

### Measurements that justify it

2026-11-15 and 16, M1 Pro, the 561,947-cell dataset unless a row says
otherwise; each time beside the machine's load (the one-minute load average
the record holds before and after the run).

**The page's longest frame by what a run was doing** (`compute-scale.spec`,
ms, bar 50). The latest series, 2026-11-16: the page opened as a deployed
site (its bundle, each worker from one file) in a window with a file system,
on the code as built (the frame rule judging only a wait, kept copies read
with 8 MB in flight, Show when done holding a result back under a selection
gesture). "UMAP again" and "Leiden again" are the longest frame of the run
and of its landing:

| | neighbors | landing neighbors | UMAP | landing UMAP | Leiden | landing Leiden | UMAP again (workers) | Leiden again | load |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Chromium, shared | 17 | 17 | 17 | 17 | 17 | 17 | 17 (8) | 17 | 10 → 23 |
| Firefox, shared | 18 | 18 | 18 | 17 | 18 | 17 | 18 (8) | 18 | 13 → 25 |
| WebKit, shared, first | **92** | 19 | **61** | 17 | 18 | 34 | **84.5** (5) | 46 | 21 → 15 |
| WebKit, shared, second | **107** | 28 | 27 | 17 | 18 | 41 | 22 (4) | 32 | 18 → 10 |
| Chromium, handed | 17 | 17 | 17 | 17 | 17 | 17 | 17 (8) | 17 | 15 → 20 |
| Firefox, handed | 18 | 18 | 34 | 17 | 18 | 18 | 34 (8) | 18 | 22 → 19 |
| WebKit, handed, first | **120** | 32 | **140** | 34 | **69** | **96** | 41 (3) | 49 | 17 → 56 |
| WebKit, handed, second | **73** | 22 | **61** | 17 | **198** | 35 | **53** (7) | **57** | 9 → 34 |

Chromium and Firefox hold the bar on both transports. The nine elements'
digests are one value in the six first runs (gangs of 8, 5 and 3) and in
the two second ones, and equal to those of the series before. Both first
WebKit runs had another job's headless Chromium at 100% of a core beside
them (the run's own log saw loads of up to 54), so they are not measurements
of the bar; the second run on shared memory is the quiet one. In it the
search's 107 ms was a wait with the thread free, and the frame rule lowered
the gang from 8 to 4: the second UMAP took 46.4 s where the first took 27.0.
The second run on handed-over buffers rose to a load of 37 during the run;
its 198 ms in Leiden lowered the gang only from 8 to 7, so most of it was
the page's thread not running, and it was not seen in either diagnostic run
of that chain (none, and 51 ms). No budget was widened.

Earlier series, on the code of their day, are in {doc}`ledger`: served from this machine's sources
(2026-11-15), Firefox's search had one frame of 67 ms on shared memory and WebKit's Leiden 189 ms on
handed-over buffers; with a gang's messages through the page and the rule on the longest interval, WebKit's
Leiden reached 217 ms; with them over ports between the members, Firefox's search on handed-over buffers
183 ms; and before the card and the graph frame were cured, Chromium's landing of neighbors took 350 ms on
shared memory and 250 ms on handed-over buffers.

One Chromium run on handed-over buffers at a load of 23 → 29 had a frame of
5.2 s during the neighbors step; it did not come again at any load and its
cause was not isolated.

**The notification stack** (WebKit, 5,414 elements):

| Run | Load | Result |
| --- | --- | --- |
| Every script entry and WebGL call timed | 10 | 5 frames of 70 to 130 ms in Leiden; no script entry of 20 ms, no WebGL call of 4 ms in any |
| The viewer's draws recorded | 18 | the viewer drew no frame in any gap |
| The stack not displayed | 21 | no gap at 1.0 s, during reads or after; neighbors' worst gap of the thread 9 ms |
| Cards without backdrop blur, without their slide | 21 | gaps unchanged (73 to 86 ms) |
| At rest, no computation: a card shown, its text changed, dismissed | 16 | 67 to 78 ms each |
| The same on a 3,696-cell dataset (4,586 elements) | 10 | 41 to 48 ms |
| Plain boxes added and removed | 16 | nothing over 30 ms |
| After the change: a card shown, changed, dismissed; neighbors; Leiden | 6 | nothing over 30 ms; none over 50 ms (worst gap of the thread 11 ms, 25 ms) |

**A custom property a script sets** (WebKit, the same page, 5,478 elements,
at rest):

| What is written | Load | A write costs |
| --- | --- | --- |
| Each of the four lengths on the root, as it was (`--agent-panel-inline-size` 104 to 145, `--select-bar-block-size` 80 to 91, `--agent-dock-block-size` 88 to 104, `--agent-panel-width` 97 to 103) | 55 | one frame of 80 to 145 ms |
| An unregistered probe on the root; on `<body>` | 55 | 33 to 85 ms; 28 to 59 ms |
| A registered length on its one reader (the card stack's height, then read by the phone menu) | 55 | 18 to 19 ms, the idle frame |
| A registered property, in a run in which an unregistered probe cost 65 to 104 ms on the root and 28 to 42 ms on `<body>` | 22 to 32 | 18 ms |
| As built: each of the three lengths published through the module | 20 | 17 to 18 ms (23 ms once, the canvas made 260 px narrower by it); the cards, the canvas and the dock follow it and go back |

Chromium and Firefox do not show the cost at this size (17 to 19 ms a frame
either way).

**The graph frame** (Chromium as the suite launches it, load 8): each of
unmap, map, unmap, map of the stored graph had exactly one frame with draws
(7 calls, 576,108 vertices), and that was the long one, 250 to 283 ms; the
viewer's own pacing measured it holding the thread 265 to 288 ms. After the
change (load 18): unmap, map, unmap, a computed graph landing as the mapped
one, and Leiden had no frame over 50 ms and no frame drawn at all.

**Firefox's port traffic** (a page of nothing but a canvas and workers that
exchange transferred buffers, 16 MB a peer a round, 5.6 GB in 12 rounds for
six):

| Engine (load) | Members | Over ports: ms, longest frame | By the page: ms, longest frame |
| --- | --- | --- | --- |
| Firefox (8) | 6 | 2,733 to 2,882; 100 to 116 | 788 to 856; 18 to 36 |
| Firefox (8) | 8 | 5,174; 301 | 1,332; 27 |
| Chromium (11) | 6 | 570 to 587; 17 | 574 to 629; 17 |
| Chromium (11) | 8 | 1,495; 17 | 1,137; 17 |
| WebKit (20 to 24) | 6 | 517 to 540; 17 to 18 | 482 to 490; 21 to 22 |
| WebKit (20 to 24) | 8 | 581; 18 | 554; 17 |

The same copies with nothing posted: 668 ms, longest frame 18 ms (Firefox,
load 21). A profile of the six-member page (load 6) holds, inside its 11
late frames (817 ms): the page's main thread waiting (781 of 815 samples),
the parent process's background thread on the CPU in
`PMessagePort::Msg_PostMessages` (809 of 815), 169 frame ticks sent and 126
received. In the product (Firefox, handed over, a gang of 8, six in the
search): the search's longest frame went from 183 ms to 50 ms and its step
from 13.0 s to 9.4 s; the frame rule no longer lowers the gang there, so the
second UMAP ran on 8 workers (96.5 s at a load of 69) where it had run on 3
(132.8 s). Chromium: 8.5 s to 8.2 s for the search, frames 17 ms. WebKit:
7.0 s and 7.2 s.

**The two kinds of late frame, as the traces show them** (every entry of
script and every WebGL call timed in the page, a 4 ms ping beside the frame
clock; the 561,947-cell dataset, a UMAP on 8 workers):

| Engine as launched | A frame the page made late | A frame the page waited for |
| --- | --- | --- |
| Chromium of the suite (`SwiftShader`, composited on the CPU) | color-by, undo: 283 to 317 ms at rest, 5.5 to 13.1 s under a gang of 8; the thread held for all of it (the frame is read back on the thread) | once in one walk, 2.3 s (4.2 s by Chromium's own long-animation-frame entry) with the thread free and nothing drawn by the viewer, after a row's line changed: the compositor of a page drawn on the CPU, starved by the gang |
| Chromium on the GPU (ANGLE on Metal) | none over 50 ms, at rest or under the gang, at a machine load of 45 to 87 | none |
| Firefox (GPU) | color-by 66 to 83 ms, undo 83 to 183 ms under the gang at load 48 to 57 (the viewer's render, 41 to 123 ms of it in two WebGL uploads); the thread held for all of it | under a mesh of six and eight workers that exchange bytes over ports (what the handed-over transport did before it went through the page): 150 and 267 ms, the thread answering every 17 to 25 ms all the while |
| WebKit (GPU) | color-by 86 ms (thread held 81) and, one frame later, 52 ms with the thread held 17 ms (the GPU's part of the page's own frame); a row opened: 58 to 88 ms, thread held 52 to 82 ms | 52, 87 and 100 ms with the thread free and nothing done, at load 47 to 55 |

So the thread's held time tells the first kind in every engine but for the
part of a scene frame a GPU, or a renderer in another process, draws off the
thread; the viewer's own fence tells that part. Neither needs an engine's
name, a Long Tasks entry (one engine has them) or a list of the page's own
actions.

**The frame rule after the change.**

- *A page that draws, undoes or restyles teaches nothing.* The same walk in
  each engine: what the watch counted of each action was 17 to 38 ms (the
  13.1 s frame of the suite's Chromium: 17.7 ms), and the count stayed at 8
  in WebKit, Firefox and Chromium on the GPU. On a page of nothing but a
  canvas, eight workers passing 10.5 GB through the page while the page
  holds its own thread 300 ms every 700 ms: longest frame 300 ms (Firefox)
  and 283 ms (Chromium), counted 20 and 17 ms, count 8.
- *An idle page a gang starves still teaches.* In the suite's Chromium the
  count went to 1 in one walk, for the 2.3 s frame the page waited for with
  its thread free: the rule's own case, on a machine without a GPU. In
  Firefox, the port mesh of six and of eight workers (load 12): the watch
  counted 59 and 66 ms and the rule answered 5 of 6 and 7 of 8 workers (by
  the frames' own timestamps the same two runs had 84 and 200 ms). In
  WebKit, a UMAP of the 561,947-cell dataset on 8 workers of an otherwise
  idle page: one frame of 84 ms in the search, a wait, and the next UMAP ran
  on 5.
- *More workers than cores.* 24 workers that exchange nothing on this
  10-core machine made no frame over 50 ms in any engine (50 ms at most in
  Firefox, 17 in Chromium, 20 in WebKit).

**Late frames by the workers on small machines** (2026-12-20; a UMAP of 20
epochs on the 561,947-cell dataset, the count held, Xeon 6248R, WebGL and
WebKit's compositor on the CPU; the wait of the typical second in ms, and the
share of the seconds with a late frame, over both transports where both ran):

| Machine | Workers | Chromium | Firefox | WebKit |
| --- | --- | --- | --- | --- |
| 8 cores | 6 | 17, 0 % | 17, 0 % | 20 to 34, 22 to 33 % |
| | 3 | 17, 0 % | 17, 0 % | 24 to 25, 16 to 22 % |
| 4 cores | 2 | 17, 0 % | 17, 0 to 2 % | 23 to 26, 16 to 22 % |
| | 1 | 17, 0 % | 17, 0 % | 22, 11 % |
| 8 cores reported, 4 to be had | 6, the search and the layout | 17, 0 % | 18, 2 to 4 % | 22 to 23, 24 % |
| | 6, the layout alone | 17, 0 % | 18, 0 to 4 % | **64 to 67, 51 to 82 %** |
| | 3 | 17, 0 % | 18, 0 % | 38 to 44, 20 to 21 % |
| | 1 | 17, 0 % | 17, 0 to 2 % | 31 to 34, 4 to 7 % |

The typical second passes the budget in one place, where six workers and a
compositor on the CPU share four cores, and there it falls with the workers.
The worst frame passes it in every row of WebKit's (82 to 1,971 ms), one
worker's included.

**The rule before and after** (2026-12-20; old and new in turn in one job a
node, twice each; WebKit on shared memory, Xeon 6248R; UMAPs of the
561,947-cell dataset with the count left to the rule; the first run opens
the page, and these are the runs after it):

| Machine | Old rule: workers, seconds | New rule: workers, seconds | Late frames a run, old / new | In 10 s, old / new | Longest, ms, old / new |
| --- | --- | --- | --- | --- | --- |
| 46 cores, 40 epochs | 44 → 8 → 2 → 2 and 44 → 22 → 22 → 10: 6.9 to 53.7 | 44: 6.8 to 7.4 | 0 to 4 / 0 to 8 | 0 to 5.8 / 0 to 11.4 | 63 to 390 / 69 to 116 |
| 8 cores, 20 epochs | 6 → 1, and 6 → 2 → 1: 29.6 to 64.0 | 6: 12.6 to 13.6 | 6 to 10 / 5 to 11 | 1.0 to 3.4 / 3.7 to 8.5 | 155 to 437 / 84 to 223 |
| 4 cores, 20 epochs | 2 → 1: 68.0 to 69.8 | 2: 37.1 to 38.9 | 11 to 14 / 9 to 10 | 1.6 to 2.0 / 2.4 to 2.6 | 270 to 300 / 388 to 417 |
| 8 cores reported, 4 to be had, 20 epochs | 6 → 1: 48.7 to 59.2 | 6 → 6 → 3 → 3 → 6, a raise taken back: 16.7 to 22.6 | 8 to 13 / 11 to 14 on 3, 34 to 55 on 6 | 1.5 to 2.5 / 5.4 to 6.2 on 3, 20 to 30 on 6 | 250 to 299 / 189 to 571 on 3, 230 to 814 on 6 |

Every result was the same at every count. A whole second UMAP after a
Leiden on 46 cores took 23.8 s on 44 workers, where the trace above saw
451.5 s on 2. The price of the new rule is in the late frames of a second:
on 4 and 8 free cores the page has as many late frames a run as before, in
a run two to four times shorter; on four cores of eight it has two to three
times as many over four runs (107 and 135 against 38 and 43), most of them
in the runs on six workers that ask whether the page still needs fewer. A
stricter line would not remove them: on 3 workers there the page is late in
a fifth of its seconds, as WebKit composited on the CPU is on 4 and 8 free
cores at every count, so a line that lowered it would lower those as well,
to the old rule's times.

**A person's own actions while a layout runs** (`compute-never-blocking.spec`
on the code as it is: Chromium on the machine's GPU, renderer `ANGLE (Apple,
ANGLE Metal Renderer: Apple M1 Pro)`; a UMAP of 900 epochs on 8 workers;
longest frame in ms):

| | color, undo at rest | open a row | color | undo | queue a second method | cancel it | the run with nothing done | to its landing | workers after | machine load |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Chromium (GPU) | 17, 17 | 17 | 17 | 17 | 17 | 17 | 17 | 17 | 8 of 8 | 12 to 20 |
| Firefox | 18, 33 | 18 | 33 | 33 | 18 | 18 | 33 | 50 | 8 of 8 | 8 to 80 |
| WebKit | 25, 23 | 19 | 22 | 24 | 19 | 17 | 24 | **65** | 7 of 8 | 28 to 66 |

An action during the run costs what it costs at rest in every engine. What
is left over 50 ms is WebKit's frames while nothing is done: one of 65 ms
here (118 ms in another run), a wait with the thread free, which the frame
rule counts (7 of 8 workers after this run, 4 of 8 after the other).

The same spec on the deployed page (2026-11-16; longest frame in ms):

| | at rest | open a row | color | undo | queue | cancel | the run with nothing done | to its landing | workers after | machine load |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Chromium (GPU) | 17 | 17 | 17 | 17 | 17 | 17 | 17 | 17 | 8 of 8 | 41 → 38 |
| Firefox | not recorded | 17 to 18 | 17 to 18 | 17 to 18 | 17 to 18 | 17 to 18 | 18 | 67 | 8 of 8 | 23 → 40 |
| WebKit | 21, 26 | 22 | 20 | 49 | 20 | 18 | 28 | 42 | 8 of 8 | 38 → 48 |

WebKit's longest frame from the run to its landing, with nothing done, fell
from 65 and 118 ms on the sources to 42 ms. The watch of the first Chromium run counted a longest wait of
17 ms; in the rerun, at a load of 41, it counted a wait of 100 ms while every
frame was 17 ms by its timestamp, and the chain kept 8 of 8 workers.

The same walk before the rule changed, every frame attributed:

| Engine as launched | At rest | With the layout under way | The frame rule after the walk |
| --- | --- | --- | --- |
| Chromium as the suite launches it (WebGL on the CPU: `SwiftShader`), load 38 → 43 | coloring by a field is one frame of every cell (8 draw calls, 1,138,055 vertices) of 267 ms, the page's thread held for all of it | the same frame took 10.4 s and 11.9 s, the thread held for all of it; opening a row, queueing a second method, cancelling it and the run alone had no frame over 50 ms | 1 worker |
| Chromium on the machine's GPU, load 46 → 52 | no frame over 50 ms | no frame over 50 ms in the whole walk (worst gap of the thread 6 to 14 ms) | 8 workers |
| Firefox (GPU), load 40 → 70 | no frame over 50 ms | the first coloring is one frame of 82 ms, the thread held for all of it (the viewer's render 48 ms, 42 ms of it in two WebGL uploads) | 5 workers |
| WebKit (GPU), load 55 → 48 | no frame over 50 ms | coloring 86 ms (thread held 81) and 52 ms; opening a row three frames of 64 to 68 ms (thread held 55 to 61 ms); queueing 83 ms; and with nothing done 100 ms (while the graph is read), 52 ms and 87 ms with the thread free | 8 workers |

**What made the first numbers of that walk wrong.** The first walk reported,
with a UMAP under way in Chromium, an Undo of 2.2 to 2.5 s (300 ms with
nothing running), a color-by of 1.7 s, and 1.3 to 2.3 s for opening a row,
queueing, cancelling and the landing. Three things made them, none of them
the product's:

- *The suite's headless Chromium draws WebGL on the CPU* (`ANGLE (Google,
  Vulkan 1.3.0 (SwiftShader Device …))`) and composites the page in
  software. A frame of every cell holds the page's thread 283 to 317 ms
  there with nothing running; with 8 workers computing, the rasterizer
  shares the cores with them and the same frame took 5.5 to 13.1 s (machine
  load 24 to 50). Firefox and WebKit as the suite launches them draw on the
  GPU (`Apple M1, or similar`; `Apple GPU`).
- *The walk changed its label when an action answered, before the frame the
  action asked for was drawn*, so each frame was counted under the next
  thing done.
- *The walk's own looks were counted as the page's.* Its pictures (the
  sidebar resized to its narrowest and widest and put back) were counted
  under whatever followed them. And a locator assertion that retries
  (`toBeVisible`, `toHaveAccessibleName`, `toHaveText` on an element that is
  not there yet) runs the test's own script in the page at each try: in
  Firefox, with a computation under way, each try holds the page 100 to
  267 ms (99 such frames in a minute of retries; a real pointer and a real
  click hold nothing).

**A worker's reads of a kept copy, in WebKit.** In WebKit each run that read
a computed graph had one or more pieces of 51 to 217 ms early on with no
script in them (no entry of 1 ms; no WebGL call; no allocation). They fell
while the run said it was reading the graph, and in the 600 ms around each
the page's process grew by 500 to 700 MB and the Networking process by
about 100 MB. A kept result is read as a `Blob` (the file of the
origin-private file system through `getFile()`, or the Blob a result is kept
as in memory where the file system refuses, as in the suite's WebKit), its
4 MB chunks sixteen reads at once. A page of nothing but a worker that reads
a 256 MB Blob while the page's frames and thread are watched; worst gap of
the page's thread, and the read's time in brackets:

| How the worker reads | Chromium (load 10) | Firefox (load 9) | WebKit (load 21 to 24) |
| --- | --- | --- | --- |
| nothing | 6 ms | 5 ms | 5 ms |
| 4 MB pieces, one at a time | 5 ms (132 ms) | 6 ms (188 ms) | 6 ms (90 ms) |
| 4 MB, 2 at once | 5 ms (93 ms) | 5 ms (152 ms) | 10 ms (83 ms) |
| 4 MB, 6 at once | 5 ms (57 ms) | 5 ms (128 ms) | 17 ms (70 ms) |
| 4 MB, 16 at once (as it was) | 5 ms (58 to 68 ms) | 5 ms (124 to 133 ms) | 42 and 48 ms, the thread held for the whole read (80 to 87 ms) |
| 16 MB, 6 at once | 5 ms (45 ms) | 5 ms (122 ms) | 58 ms (72 ms) |
| 64 MB pieces, one at a time | 6 ms (110 ms) | 5 ms (160 ms) | 10 ms (74 ms) |

In the product with the bound (WebKit, the 561,947-cell dataset, quiet
machine): the first Leiden after a UMAP has no gap of the thread over 29 ms
in two runs of two (75 ms before, at the same load); a later Leiden still
has one frame of 51 to 53 ms with the thread held 37 to 41 ms (58 to 155 ms
before). Reading the chunks one at a time (4 MB in flight) gives the same,
so the bound is not lower.

**Workers being started, in WebKit.** With every request of the page and its
workers listed around each gap that is left: a gap of 62 ms 1.2 s into a run
falls on 95 requests for the pool worker's modules (`pool-worker.js`,
`numerics/engine/member.js`, …), and gaps of 104 and 85 ms the first time a
row is opened during a run fall on the modules of decode workers started to
read the stored graph's row pointers for the row's price; the second and
third time the row opens no worker starts and nothing is held. A worker's
script reaches it through the page's thread in WebKit like any of its reads.
These runs served the page and its workers from their sources (tens of
module files a worker). On a deployed page each worker is one file, and the
starts cost nothing measurable. The scale chain (a first run of neighbors
and UMAP, Leiden, UMAP again, Leiden at resolution 1.1) on
`deployed.localhost`, against the same chain on the sources; longest frame
in ms by run, a worst gap of the page's thread in brackets where no frame
was over 50:

| Run (load) | First run: neighbors and UMAP | Leiden | UMAP again | Leiden again |
| --- | --- | --- | --- | --- |
| WebKit shared, sources (5 → 9) | 84, and a gap of 62 ms on 95 module requests | 84 | 66 | 56 |
| WebKit shared, deployed (15 → 11) | none (14) | none (29) | one of 82 | one of 56 |
| WebKit handed, sources (14 → 37) | 84 | 189 | 66 | 44 |
| WebKit handed, deployed (12 → 30) | two, of 75 and 58 | none (32) | none (50) | none (29) |
| Firefox shared, sources (30 → 13) | 67 in the search, the gang 8 → 6 | 18 | 18 | 18 |
| Firefox shared, deployed (22) | none (35) | none (16) | none (29) | none (19) |

The pool's eight starts inside the first run, and the handed gang's eight
restarts at each chain's close, had no frame over 50 ms on the deployed page.
Opening a row during a run, whose first price starts the decode workers,
took one frame of 22 ms in WebKit there (the never-blocking walk above).

**What remains in WebKit.** Each long frame left on the deployed page is the
page's thread not running for 40 to 80 ms with nothing of the page in it: no
script entry over 1 ms, no WebGL call, no native call over 3 ms, no request
and no worker started around it.

- *Shared memory: one hold in a run that reads a kept result back* (frames
  of 82 and 56 ms; the thread held 79 ms in two holds, and 42 ms), 0.5 to
  0.8 s after the run is asked, while the run says it is reading the
  neighbor graph.
- *Handed-over buffers: two holds in the first second of the first search*,
  as the eight workers take their arenas: frames of 75 and 58 ms (the thread
  not run for 67 and 51 ms), and of 95 and 69 ms at the same moments in a
  second run.
- *Handed-over buffers: one frame of 198 ms in Leiden*, in the last scale
  run only (above), not named.

Ruled out, each by a run: script, WebGL, worker starts, module loads, the
`Blob` reads themselves, a file against a Blob in memory, sources against
the bundle, and the collector at rest. In a window with a file system, so that a kept
result is a file (load 12 → 23), the hold is still there (72 ms in the UMAP, 70 ms in Leiden, the thread not run
for 62 to 79 ms), and in the Leiden one no read of the file ends or begins
inside the 73 ms: the pair of 4 MB reads before it ends 52 ms earlier, the
next pair begins 58 ms after the hold starts. The hold falls between the
reads. What remains fits WebKit's own work on its main thread as its process
takes much memory quickly; that reading is not proven, and it needs Safari's
own timeline. The page cannot tell it from the system not scheduling its
thread: the frame rule counts it as the page's own time, so the gang is not
lowered for it.

**A kept result read through a synchronous access handle** (a bare page,
WebKit launched with a kept profile so that it has the file system, a
256 MB file, load 10):

| Read | Time | Worst gap of the page's thread |
| --- | --- | --- |
| `Blob`, 4 MB, one at a time | 169 ms | 6 ms |
| `Blob`, 4 MB, two at once (as the store reads) | 90 to 115 ms | 6 to 9 ms |
| `Blob`, 4 MB, sixteen at once | 100 to 117 ms | 41 and 48 ms |
| Synchronous access handle, 4 MB pieces | 18 to 19 ms | 5 ms |
| Synchronous access handle, 64 MB pieces | 33 ms | |

In Chromium and Firefox the handle read the same 256 MB in 52 and 26 ms
against 58 to 133 ms as `Blob` reads, with a worst gap of 5 ms: faster in
every engine, slightly in Chromium and 5 to 9 times in Firefox and WebKit.

Ruled out for those pieces, each with a run: the chain's memory (a 158 MB
and a 700 MB shared buffer and a 700 MB WebAssembly memory made, kept and
let go at rest give no gap of the thread over 40 ms); the collector (its
passes, seen by the weak references they clear, do not fall in the gaps, and
full passes at rest hold nothing); script (none runs in the gaps); style and
layout of the page's elements (the same piece comes in a run on one worker
and in a page of nothing but a canvas).

**Frames during a matrix pass** (2026-11-16 and 17, Chromium unless said,
alone among heavy jobs). The rule above applies to a pass as to any step: the
reader decodes on its own workers and the gang's members take blocks from it,
so the page's thread holds no block. Delivering one Suo traversal (333 MiB) to a
gang passed no 50 ms frame in any engine or transport (the longest 33 ms in
Chromium, 17 in Firefox, 22 in WebKit). The product's Prepare runs drew 17 ms
frames at most: QC metrics and flags on Pancreas, the PBMC and Suo on both
transports; gene selection's five flavours on the three; PCA held resident on
the PBMC and Suo. The exceptions measured: PCA on Suo by genes on eight
handed-over workers (one 150 ms frame, with the browser at 7.2 GB against 3.7
GB priced: each member holds the resident stream and the relay's pieces), two
re-read PCA runs at 33 and 50 ms under load, and WebKit reading a picked folder
of about 10,000 chunk files again and again (51 to 185 ms, growing over the
page's life).

**The relay's frames in three engines with 1 MiB pieces** (2026-11-18; the
relay case of 2026-11-15: six and eight workers exchanging 16 MB a peer a round
for 12 rounds, every byte passed on by the page; load 18 to 20; longest frame
and time in ms; pieces of 16 MB as the relay passed them before, of 1 MiB
now):

| Engine | 6 workers, 16 MB | 6 workers, 1 MiB | 8 workers, 16 MB | 8 workers, 1 MiB |
| --- | --- | --- | --- | --- |
| Chromium | 17 (902; 667) | 17 (1,125; 1,076) | 17 (1,229) | 17 (1,304) |
| Firefox | 42 (1,778); 25 (1,254) | 49 (1,434); 50 (1,318) | 26 (1,951) | 49 (2,486) |
| WebKit | 579 (729); 51 (554) | 20 (707); 40 (677) | 31 (747) | 28 (979) |

No frame passed 50 ms with 1 MiB pieces in any engine; WebKit's 16 MB pieces
did. Pieces cost the relay time in Chromium (+5 to +60 % on this case, which
moves nothing but bytes) and little elsewhere; in the product the relay's time
is a small part of a step. The stream steps on Suo, handed, in Firefox and
WebKit (one run each, not alone, loads 5 to 13; longest frame during the step):
Firefox QC 25 ms, flags 17, gene selection 25; WebKit QC 32, flags 22, gene
selection 45.

**The handed PCA's long frame** (2026-11-19, Chromium, Suo's handed Prepare,
alone). About 1 PCA run in 5 to 10 held one frame of 50 to 133 ms; a trace put
one in a 68.5 ms task of the worker pool's message handler, then the gang's
`onEvent`. With sampling on for every run (each message a worker posts timed in
the page, each `postMessage` the page makes, the page's Long Animation Frames,
its CPU profile at 0.5 ms, a trace of the browser's top-level tasks with each
task's thread time beside its wall time), it is no work: the long tasks run a
few ms of thread time inside tens of ms of wall time (38.9 ms wall and 0.5 ms
thread for a member's message relayed; 81.4 and 9.3 for V8's incremental
marking step; 54.5 and 1.1 for a main frame), and the page's thread waits
wherever it is. A dose of 7 reported cores (5 members, 5 decoders) had no wait
over 4.4 ms in 9 runs, against 7 of 9 with waits at 10 cores, which first read
as the page's thread waiting for a core; but the dose also ran 5 arenas instead
of 8. The system's paging counters, sampled every 250 ms beside the trace,
named the cause: every PCA wait over 10 ms (17 of 17) fell within 400 ms of the
memory compressor at full stroke (free memory at its floor, 40,000 to 129,000
pages compressed in 250 ms, 1 to 2 GB zero-filled), at about 3.7 to 4.7 s into
PCA, when the eight members first wrote their copies of Ỹ, while our workers
ran 0.1 to 1.4 threads. Shared memory, one arena, had no wait in 15 runs. With
the fold (Ỹ never shared) the bar (every frame at most 50 ms, no page wait over
10 ms in a pass) held in 10 of 10 handed runs and 3 of 3 shared, alone at loads
of 2.4 to 5.3; the waits of 10.0 ms left are a synchronous message the browser
receives at a step's start or end ("Receive mojo message", 0.2 ms of thread),
before and after alike. A main frame of about 640 ms wall and 6 ms thread at a
page's first Compute run is headless Chromium's software-GL frame of every Suo
cell, with no worker running.

**The alone set in three engines** (2026-11-21, the wave's final code, each run
alone at a one-minute load of 5.8 to 8.0):

| Test | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| `compute-scale` Prepare, shared | 3 of 3 pass | 3 of 3 pass | 0 of 4: PCA's frame 61 to 132 ms in 3 (the inspector's); once each neighbors' frame 84 ms (the inspector's), gene selection's frame 78 ms, and QC flags' memory price ({ref}`compute-record-run`, Known limits) |
| `compute-scale` Prepare, handed | 3 of 3 pass | 0 of 3: PCA's price 0.32 to 0.33 in 3 (the driver's time); PCA's frame 56 ms once | 0 of 3: "held beyond" 2.75 to 2.82 GB in 3, PCA's frame 88 to 340 ms in 3, neighbors' start 85 ms once |
| `compute-scale` graph, shared | 1 of 1 | 1 of 1 | 1 of 1 |
| `compute-scale` graph, handed | 1 of 1 | 3 of 4 (the machine's load, above) | 0 of 1: neighbors' start 73 ms, the first UMAP's end 61 ms, UMAP again's start 66 ms (WebKit's pressure handler), Leiden 134 and 92 ms (the inspector's) |
| `compute-workflow-counts`, both datasets | 2 passed | 2 passed | 2 passed |
| `compute-never-blocking` | 2 passed | 2 passed | 2 passed |

Each red row beside the bare harness, matched by clock with WebKit's lines: the
handed neighbors' start holds frames of 71 and 74 ms at 15:52:08.999 and
15:52:10.032, against WebContent's "Received memory pressure event: 16" at
15:52:08.989 and the kernel's "exceeded mem limit: ActiveSoft 2048 MB" at
15:52:10.092, UMAP again's start 51 ms at 15:53:17.168 against the next
pressure event at 15:53:17.161, the page process holding 2.78 GiB after the
first UMAP; handed PCA's frames of 69 and 57 ms end at 16:00:19.863 and .980,
against the kernel's limit line at 16:00:20.017, the footprint going from 0.78
GiB before PCA to 2.71 at once and 2.45 four seconds later, 2.15 GB above the
model. WebKit's shared Prepare once had a `seurat_v3` frame of 177 ms through
Playwright while the machine's load rose from 3.6 to 41.6; bare, 19, 23 and 27
ms in three runs alone. Its gene-selection frame of 78 ms came once in four runs
with no pressure line in WebKit's log, four minutes after a dosed probe had
driven the load over 200; bare it is 20 ms. One Firefox handed run had a PCA
frame of 56 ms through Playwright in a 340 s PCA of 122,689 requests; in the
driver's reproduction with 100,000 responses one block of ten had a frame of 59
ms under Playwright and none over 17 ms with no driver.

**The frame after a handed neighbors run in Firefox** (2026-11-22; Firefox 1572,
handed buffers, Suo, Playwright; the one-minute load beside each). The final
gate's round r1 recorded the neighbors' frame after the run at 8, 57, 49 and
25 ms over four runs of 'Suo, handed: Prepare' (loads 3 to 8), against 17 ms in
six of six in Chromium. Gecko profiles of that frame (the gate's 25 ms run, and
two runs with the profiler on from startup, 33 and 17 ms; loads 3.2 to 10.6),
each sample mapped to its source through the page bundle's source maps, show
in the frames after the run:

- the run's landing: the graph mounted (`applyMount`), the mapping controls drawn
  again for the new graph, the history's record of the step (value pool, the
  domains' capture, staleness), the State panel's graph drawn with forced
  layouts (`ui/modules/state/graph.js` reads `clientHeight`, `offsetHeight` and
  `scrollTop` between writes), the session header captured and autosaved: 10 to
  18 ms in the busiest frame;
- the test's own polling of the page at rest (`waitForPageAtRest`: an evaluation
  and a locator, run by Juggler through its debugger): 6 to 9 ms in a frame;
- the driver's hooks for the 8 workers ended and the 8 started: 1 to 2.5 ms in
  each of two or three frames;
- Firefox joining each ended worker's thread (`nsThread::Shutdown`, a nested
  event loop on the main thread, nested up to five deep as the eight threads free
  their arenas);
- the close's own script (`_restartGang`, `startWorker`, `withHanded`): about
  1 ms; incremental GC slices of up to 3 ms.

A frame over 50 ms is several of these in one frame; Firefox alone runs Juggler's
hooks and its evaluations on the page's main thread, joins ended worker threads
there, and lays the State panel out slowest. Probes of neighbors alone again and
again: on Suo's stored `X_pca`, 10 runs, 14 to 25 ms after the run (load 2.3 to
3.7); after Prepare's PCA, 8 runs with the profiler on, 19 to 33 ms (load 2.7 to
8.6); none reached 50 ms. With the starts one a frame, 'Suo, handed: Prepare'
alone in Firefox four times (`HEAVY_ALONE=1 HEAVY_LOAD=8`): the neighbors'
frame after the run was 16, 25, 16 and 25 ms (loads 4.0 to 10.2, 3.1 to 7.2, 3.3
to 8.7, 3.8 to 7.5), every frame of every step at most 39 ms (PCA's, while it
ran); the gate's 57 and 49 ms frames came back in none of 24 runs, with or
without the change. Chromium alone, shared and handed: every frame 17 ms, the
steps as before (QC 2.9 and 3.0 s, PCA 28.4 and 29.0 s; load 7.7 to 13.3).

**What the measurement's own sampling costs** (2026-11-22, the scale spec's
Prepare on Suo, alone, `HEAVY_LOAD=8`; `sampledMs`, the longest read of the
memory model in a run): at rest, Suo open, 0.04 ms (median) and 0.3 ms at most
in Chromium and Firefox; in a run at most 0.17 to 0.30 ms in Chromium (1.4 ms
once, handed neighbors), 0.20 to 0.92 ms in Firefox shared, and 1 to 4 ms in
Firefox handed, whose clock on a page that is not isolated ticks in whole
milliseconds. Firefox draws at the display's rate (120 Hz with the display
awake, 60 Hz when it sleeps), so a frame row before and after a change is
compared only with the display kept awake (`caffeinate -dimsu`), as the gate's
runs were.

**What the sampling costs reading the parts alone** (2026-12-12, the scale spec's
Palantir row on Suo, shared memory, one run alone in each engine; `sampledMs`, the
longest read of the working set's parts, by run of the row): Chromium 0.09, 0.02
and 0.08 ms (load 5.8 to 9.7); Firefox 0.32, 0.16 and 0.34 ms (load 5.5 to 7.5);
WebKit 0.04, 0.04 and 0.08 ms (load 7.0 to 14.4). The same row at wave 5's gate,
reading the whole report, said 0.28, 2.2 and 0.14 ms at most. A page that is not
isolated ticks its clock in whole milliseconds in Firefox and WebKit, so a handed
record says 0 or 1 ms for a read of any length under one.

**A history row's mark and the landing's frame** (2026-12-12, handed Palantir at Suo, Chromium, traced; M1 Pro).
Before, three traced runs: a 73 ms landing frame (load 5.3 to 12.8), 50 ms of it the State panel's frame callback and
42 ms its forced layout; a quiet one (load 3.3 to 9.4) whose layout was 12.5 ms, 11.6 ms of it
`FontCache::FallbackFontForCharacter`; and a 129 ms frame (load 5.3 to 13.9) whose callback was 107 ms, its layout
101.1 ms, 100.6 ms of it the search for a substitute font. First layouts of the marks on the fixture page: Chromium `⋯` 12 ms in a
cold browser, `◆` 4.6 ms, `⏸` 5.4 ms; WebKit `🔒` 31 ms; Firefox `⏸` 7 ms. After, traced (load 6.4 to 12.9): no font
search, the landing's frame callbacks at most 4.4 ms, its largest layout 0.9 ms, no main-thread task over 16 ms in the
run's last part. Five runs alone with the State panel open (loads 2.9 to 21.4): no frame over 50 ms in any step, the
landing's frame 17 ms in each (Palantir 33.4 to 39.0 s, with its maps 59.8 to 70.9 s, trends 3.6 to 5.0 s). The
history list at 10,000 steps and 100 branches (`history-stress.spec`, Chromium alone): opened with 24 rows drawn in
17 ms, frames p95 16.7 ms; a scroll through the list, 122 frames, max 16.8 ms, no long task.

**The interface's characters** (2026-12-12). A sweep of every string literal of `assets/js` (comments aside), the
shipped pages' markup and the stylesheets' `content` found 135 characters outside Inter's Latin face (230 code
points) before; after, none outside the two faces, 21 characters in the symbols face (5,924 bytes). Inter 4.1 lacks
∩ ∪ ⑂ ▣ ⧉ U+FFFD: a combined highlight page is named "A and B" / "A or B", the menu says "Intersection with …" /
"Union with …", the info tips name the marks in words, and `escapeXml`'s replacement character is a code point
(written into an exported SVG, never drawn by the page).

**The Scrub's frame** at Suo, before and after its rung is shown in the frame it runs in:
{ref}`compute-record-clustering-scores`, Measurements.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Starting the closed gang's workers only when the next task or gang needs them | No start after a run at all, but every next run would wait for eight starts it now finds done, and the price's start term and the pool's lifecycle would change with it, for a share of a frame the pacing already bounds |
| Ending the gang's workers one a frame as well | Their memory would be counted for eight more frames, and the run's end would wait for them |
| Slicing the edge buffers' upload and release across frames | The buffers were not the cost: nothing over 1 MB was uploaded or freed in the long frame |
| Smaller pieces between a gang's members over ports | 1 MB: 83 ms frames; 64 KB: 282 ms |
| Blaming the dataset card's redraw, the queue's 200 ms tick, the reader's messages, the viewer, the cards' blur, their slide or their compositing layers for WebKit's 70 ms pieces | Each ruled out with a run (the table above) |
| Allocating the chain's shared buffer as the cause of WebKit's piece at a run's start | Allocating the 158 MB buffer takes 3 ms |
| The frame watch counting the thread as held from a gap of two heartbeats (16 ms) | Under the port mesh in Firefox at a machine load of 36 the thread answers every 17 to 25 ms for as long as the mesh runs (it is free, and slow to wake on a machine eight workers and a busy parent process hold), so each answer took its lateness off the frame: a frame of 150 ms counted 64 ms, one of 267 ms 92 ms |
| Held from the budget less a display frame (34 ms) | It let a hold of the page's own slip through: a 52 ms frame in WebKit with the thread held 37 ms of it counted 51.6 ms. Half the budget lies between the two |
| The frame watch on callbacks alone | Counted 48 ms in Firefox where no frame was over 50 ms by its timestamp |
| Timing only the worker pool's message handler for the handed PCA's long frame | The wait lands in any task; the CPU profiler alone shows a gap, not a function, since a thread that does not run is not sampled |
| Leaving the opening's last frame out of the first run by name | The run now starts from the page at rest, and the frame is the opening's |
| Handing a registered property down by `inherit`: the three lengths published on `<body>`, with `body > *` and three readers one level further in taking them by `--name: inherit` | Chromium and Firefox follow every write. WebKit computes the reader's own value of the property rightly (`getComputedStyle` reads 200px) and resolves the reader's `var()` from the initial value all the same (a width of `calc(1000px - var(--x))` stays 1000 px, also after the element is restyled for another reason; a child in the page, one added later, a fixed one in a layer of its own, one in a dialog, a grandchild, a pseudo-element, a root token taken through `<body>`). In the product the notification cards did not move in beside the agents' panel and the sidebar's width did not follow its drag in WebKit (five specs failed there and passed in Chromium) |
| A bare Firefox handed Prepare as the control for the driver's cost | It planned PCA otherwise (it held the stream, 2.8 GB, on the bare page's own measures) at a five-minute load of 28, so it compares nothing with the spec; the driver's reproduction with no Cellucid code is the control |
| A profile of Firefox's late frame without a dose of load | The profiled run at a load of 11 to 22 had no frame over 32 ms; a dose of burners brought the frame on at will |

### Known limits and open items

- **Characters of the data are still drawn in a font the system substitutes**
  (category names, gene names in other scripts): they are the data's. The
  exported printable report (`history/exports/report.js`) is its own document in
  system fonts; its ★ is held by the symbols face for the contract's sake but
  drawn there by the system.
- **What is WebKit's.** On handed-over buffers WebKit's allocator keeps the
  first large run's pages in the content process's footprint after the run
  (free inside the allocator; a later run reuses them and then gives them back),
  so the scale spec's "held beyond what the model counts" is red in WebKit on
  handed-over buffers, and a page past the content process's 2,048 MB limit
  pauses for WebKit's memory-pressure handler (`releaseMemory`,
  `logMemoryStatistics` on the main thread), up to about 0.2 s once as it passes
  the limit: handed PCA's frames, the handed neighbors' and UMAP's starts on
  Suo, and the neighbors' frame in handed Prepare (62 to 108 ms, bare as well as
  through Playwright, matched by clock to WebKit's log in the final gate's round
  r1); on shared memory the trajectory's diffusion map, spectral start, Palantir and
  gene trends on Suo (52 to 111 ms at wave 2's gate, each in a run with a
  memory-pressure event for that page's process past 2,048 MB, matched by clock;
  the same steps' runs with no event stayed under 50 ms), and the embeddings'
  t-SNE (with its neighbors made first and reading them again), ForceAtlas2 in 3D
  and the neighbors after them on Suo (56 to 170 ms at wave 2b's gate, each in a
  run with such an event; in 3 of 3 runs the content process passed 2,048 MB as
  t-SNE with its neighbors made first ran, 11 to 18 s in). A large dataset passes the limit whatever the app does. These rows are red
  until WebKit gives the memory back; the upstream report, with a reproduction of
  one page thread and no workers and the log lines of the pauses, is "WebKit:
  memory an ArrayBuffer's first allocation commits stays in the process's
  footprint after it is freed" (for bugs.webkit.org, JavaScriptCore or
  bmalloc/libpas). Not measured in Safari itself.
- **What is Playwright's.** Firefox's handed PCA through Playwright is mostly
  Juggler's (its price is a third of its time there, and its budget of 542 s and
  the chain's of 572 s are the driver's more than the app's); the upstream report
  is "Playwright (Firefox): each response costs more the more responses the page
  has had" (for github.com/microsoft/playwright, Juggler's `ResponseStorage`),
  with a reproduction that runs no Cellucid code. WebKit's frames over the bar in
  its shared Prepare and its handed Leiden, and its handed PCA's budget of 283 s
  and chain's of 314 s, are the Web Inspector's that Playwright attaches
  (`NetworkResourcesData::removeCachedResource` linear in every request the page
  made, {doc}`../38_decisions_testing_and_hosted_runners/measurements`). A person's Firefox and
  Safari have no driver attached.
- **A frame bar in Firefox holds only while the machine's other load stays
  down**: its frame pipeline (vsync to the content process, the headless
  parent's software composite) waits for cores other processes hold. It is no
  red row of the scale spec: with the machine still the app's frames hold in
  Firefox's handed graph test (6 of 7 runs since its members make nothing a unit,
  {ref}`compute-record-engine`),
  and the seventh run's long frame came with another project's load rising from
  8 to 16 during it, so a frame row is read beside the range of the machine's
  load through its run, which the heavy-job script prints at the end of every
  run. Why the bare harness's composites cost more than the spec's page's in
  headless Firefox was not traced.
- **The bare harness plans handed PCA to hold the stream in Firefox and WebKit**
  (3.6 GB in WebKit, 30 s) on its own measures, where the spec, on its fixed
  device of this machine's ten cores and eight members, re-reads the matrix 23
  times; a person's browser plans from its own cores and frames.
- **Firefox, with nothing running, had one frame of 67 ms when the graph was
  unmapped** (`mapping.set`), the thread not run for 64 and 94 ms and no
  script of the page over 3 ms in it. Not followed up.
- **The never-blocking spec's own copy of the watch counted a wait of
  100 ms in Chromium at a load of 41** where every frame was 17 ms by its
  timestamp (its rerun on the deployed page); the product's chain kept 8 of
  8 workers. Not followed up.
- **A count cut far by one late frame is slow to come back**: 8 to 2 by one
  wait of 200 ms takes twelve chains, each slower by as much as the workers
  it lacks. The count is kept across visits and its patience is not.
- **A gang that left the page's thread itself no core for 25 ms or more
  would look like the page's own work** and teach nothing. The pool is two
  workers short of the cores, and 24 workers that exchange nothing made no
  frame over 50 ms in any engine on this machine.
- **While an ambient animation draws every frame** (smoke, a pulsing
  highlight, moving particles) no frame is judged and a chain teaches
  nothing.
- **What WebKit does on the page's thread for a worker's reads is held
  time**: it never lowers the count, rightly, since fewer workers would not
  help. The same holds for every burst of reads a worker makes at once in
  WebKit: a picked folder's files (`stores/directory.js`, sixteen at once;
  {doc}`../21_decisions_decoders_and_codecs`) and a web host's ranges
  (`stores/http.js`, by the link's rule; {doc}`../22_decisions_link_model_and_request_planning`)
  are not bounded by bytes. What a run reads of the stored file from a web
  host while it reads a kept graph came with one gap of 76 to 101 ms in
  WebKit (300 chunk requests of 219 KB beside the blob's).
- **The sidebar's width still inherits from the root**
  (`--sidebar-user-width`, written on every pointer move of a drag of the
  sidebar's edge: 57 to 71 ms a write in WebKit on this dataset). It is the
  root's own token `--sidebar-width`, which media rules set there too and
  six parts of the page read, so a script cannot publish it without reading
  the cascade back. Older than Compute. The dock's resize guide
  (`--agent-panel-guide`) inherits within the dock, whose guide line is a
  pseudo-element. An engine without `@property` reads every registered
  property as inherited, as before. The cursor of a panel resize
  (`--dock-resize-cursor` on `<body>`) is registered, but the cursor it sets
  is inherited by every element by its nature.
- **A page whose thread is held holds a round of a gang on handed-over
  buffers for as long** (the page passes the gang's messages on).
- **The frame after a run in Firefox is mostly the landing's and the driver's**:
  the landing's own work (the State panel's list drawn, the mapping controls
  drawn again) and the driver's hooks for the workers ended and started are the
  larger part of it, neither the close's. The State panel's list reads every
  measure before it writes ({doc}`../35_decisions_interface`), and the waits for
  rest ask the page once, so neither adds a forced layout or an evaluation of
  the driver's to that frame.
- **A navigation answered with a download (or no content) fires
  `beforeunload` and then nothing**: the pool's next starts then wait for the
  page's next key or pointer press, as a failed load held then is said then
  (the page-leave rule). A computation an agent asks meanwhile, with nobody
  pressing anything, waits for that press.
- **The suite's headless Chromium draws WebGL on the CPU**, so a frame time
  of a page that redraws every cell is the software renderer's in every
  other spec; `compute-never-blocking.spec` asks for the GPU, and
  `compute-scale.spec` judges frames only when it draws on one (`JUDGES_FRAMES`). On a
  machine without a GPU the page's own compositor can be starved by a gang
  (the 2.3 s frame above), and the rule answers with 1 worker.
- **When edges are shown, replacing the graph changes the picture** and
  costs one real frame of every cell.
- **Outside Compute:** right after the cells open on this dataset the
  spatial tree's upload is one frame of 350 to 700 ms in the suite's
  Chromium (127 draw calls, 59 `texSubImage3D` of 2.1 MB each).
- **The handed gang's fresh pages are still asked of the system at a step's
  start** (4.2 to 4.8 GB zero-filled during Suo's handed PCA, from 9.1 GB
  before the fold), and the test's own Node process holds 1.7 to 2.1 GB of the
  machine's memory (Playwright's traces): on a machine with less free memory a
  compressor burst can still come with a wait. No run alone after the fold
  showed one over 10 ms.
- **In the test browser any frame that draws Suo's 561,947 cells holds the page
  about 0.65 s** (headless Chromium, software WebGL); a step whose landing
  changes what is shown is drawn so there.
- **WebKit reading a picked folder of many chunk files again and again slows
  and passes 50 ms**: a WebKit read-path defect (each configuration of the
  measurement ran in a fresh browser to measure around it).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The frame rule and what it counts | `app/worker-pool/frame-watch.js`; `rendering/viewer.js` (`getDrawnFrameWork`); `app/main.js` (`setPageDrawingProbe`) | `kernel-run-contract` (a frame the page waited for, whole and in part; one its own work held; a thread that answers late all the while; the two clocks parting both ways; one behind its own drawing; a viewer that is gone; late frames now and then and in most seconds; a lowering that helps and one that does not; a raise taken back) |
| Every character the interface writes in its font; a mark a shape; the history list's rows and hint | `assets/css/components/_shapes.css`, `assets/img/shapes/`, `app/ui/components/shape.js`, `assets/css/base/_fonts.css`, `assets/fonts/inter-symbols.woff2` (`scripts/build-font-symbols.mjs`), `index.html` (`CELLUCID_STYLE_GATE`); `app/ui/modules/state/shared.js` (`ROW_MARKS`), `model.js` (`rowMark`), `graph.js` (`draw`, `pointerAt`) | `interface-font-coverage-contract`, browser `history-graph.spec` |
| A script-set custom property does not inherit; the published lengths | `app/ui/core/published-lengths.js`, `app/agent/dock.js`, `app/ui/modules/select-bar-placement.js`, `assets/css/base/_global.css` | `runtime-custom-properties-contract` (the names scripts set against the names registered; the listed exceptions; the module's readers against the rules that read a published length; a property nothing reads) |
| The viewer's own invalidation | `rendering/viewer.js` (`SELF_INVALIDATING_VIEWER_METHODS`, `setViewLayout`), `rendering/highlight-tools.js` (`clearKnnEdges`), `app/ui/modules/connectivity-controls.js` | browser `idle-frame-scheduling.spec` (viewer calls that change nothing drawn, counted with `WEBGL_multi_draw`'s calls) |
| A run measured from rest to rest | `tests/browser/helpers/compute-run-measure.mjs` (`measureRun`, `runMeasured`), `tests/browser/helpers/dataset-ready.mjs` (`waitForPageAtRest`) | `compute-run-measure-contract`, browser `compute-scale.spec` |
| The handed-over transport through the page | `numerics/engine/gang.js`, `member.js`, `app/worker-pool/task-types.js` (`KERNEL_PASS`) | `numerics-engine-contract`, `kernel-run-contract` |
| Workers started one a frame, and none while the page is being left | `app/worker-pool/worker-pool.js` (`_startOneAFrame`, `_initializeWorkers`, `_restartGang`, `_replaceWorker`), `utils/next-frame.js` (`yieldToFrame`), `utils/page-leave.js` (`untilPageStays`) | `kernel-run-contract` (a pool starts its workers one a frame; a pool worker that cannot load fails the pool's start, saying why, with nothing left unhandled), `page-leave-contract`, `one-implementation-contract` (a yield to the next frame waits until the page has drawn it), browser `code-load-failure.spec` (the pool of a page asked to leave starts none of its workers again until the page shows it stays; it says why its worker could not load, leaves nothing unhandled, and the next run starts again) |
| A kept copy's reads | `formats/zarr/stores/mapped.js` (`BYTES_IN_FLIGHT`), `formats/zarr/stores/common.js` (`createLimiter`) | `zarr-folder-reads` |
| A person's actions during a run | | browser `compute-never-blocking.spec` (the hardware path: `scripts/lib/browser-launch.mjs` `browserLaunchOptions`, `requireHardwareRenderer`; the deployed page: `tests/browser/helpers/origins.mjs` `DEPLOYED_APP_ORIGIN`, driven through `window._cellucidActions`, which `app/main.js` sets) |
| Frames against the bar, at scale | | browser `compute-scale.spec` (the deployed page, a window with a file system: `persistentStorage` in `tests/browser/helpers/test.mjs`; the memory model's report through `window._cellucidMemory()`, which `app/main.js` sets) |
| A worker started from one file on a deployed page; the handed gang ended at each chain's close | `workers/worker-script.js`; `app/worker-pool/worker-pool.js` (a gang's workers ended and started again at its release) | browser `compute-scale.spec` |
