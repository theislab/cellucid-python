# Decision record: memory model

This page answers: **"How much memory may the web app use, how is what it
holds counted, what happens when memory is short, and why is it built that
way?"** The full description of the model, its shares and its rules is
{ref}`memory-budgets` in {doc}`06_state_datastate_and_events`; this page
keeps the decisions behind it, the measurements, what was replaced, and the
limits still open. Module paths are under `cellucid/assets/js/` unless they
start with `cellucid`. Update this page in the same change as the code it
describes.

## At a glance

**Audience**
- Developers and coding agents adding a cache, a worker, a per-cell array,
  or anything that holds memory for longer than one call.

**Time**
- Not read whole: start at What it does now; each table can be read alone.

**Prerequisites**
- {ref}`memory-budgets` (the model as it stands).

---

## What it does now

1. **The device** is estimated once, on the page
   (`data/memory-budget.js` `estimatedDeviceMemory`): `navigator.deviceMemory`,
   raised by the JavaScript heap limit × 4 where a report of 8 GiB may be a
   cap, and 8 GiB where the browser reports neither (Firefox, Safari). The
   page hands it to every worker it starts (`connectMemoryWorker`).
2. **The allowance** is half the device, divided among the Cellucid pages of
   one origin (`data/memory-census.js`: Web Locks tell who is open,
   a `BroadcastChannel` what each holds): each page may use what the others
   do not hold, and at least an equal share.
3. **The working set** takes its part first: `CELL_WORKING_SET_BYTES`
   (77 bytes) per open cell, plus named parts (`setWorkingSet`): `'graph'`
   while edges are shown, a worker's `'graph build'`, the page's
   `'cell identity'`, `'filters standing still'` (what the filters that do
   not move show, a byte a cell while at least two narrow the view,
   `publishMovedVisibility`), each reader's `'cell rows N'` (an open subsample's
   rows, runs, inverse and ranks), `'history'` (the typed arrays of the
   action history's value pool that shown state uses: what is shown, the
   head's values, a paused draft, work under way,
   `app/history/dataset-history.js`; the arrays of earlier steps are a
   holder of the share `history`, below), a copy's `'anndata copy <ticket>'` while
   the reader worker writes one (its slabs, its budget, the chunks being
   encoded and the batches posted to the page; the budget is the
   `columnIndex` share, {ref}`browser-anndata-copy`), `'compute'` (a chain of
   kernel programs from its opening until its gang's workers are ended,
   `app/worker-pool/kernel-run.js`: its arena, counted once on a page that
   shares memory with its workers and once a worker on one that does not;
   each scratch buffer on the workers that can run a phase naming it; a
   stream's blocks (on handed-over buffers every member's shares, outside the
   arenas, `chain.js` `streamBytes`); the pieces under way between the
   workers, as the most over two adjacent steps; the pieces of the inputs the
   first member is fed; and the arrays each worker holds for its calls; the
   figure is the chain's peak, its arenas plus the largest of its steps' own,
   computed before it starts by the plan the run follows, a stream held
   resident for the run included), the reader
   worker's parts of a computation (`'compute read <n>'`: what a fill of an
   input holds while it runs, by the one rule of what a fill holds that the
   price adds too (`data/anndata/reader/fill-held.js` `fillHeldBytes`: its rows
   and their lookups, a nullable column's mask, the slabs of what it reads,
   never more than the element holds whole, and the pieces under way, never
   more than the array), and for a graph the check's triangle and the row
   merge, `data/anndata/reader/compute-reads.js`; `'compute read matrix
   <n>'`: what a matrix pass holds, its scope rows, two blocks being made (it
   reads one ahead), the slabs each keeps, the pieces posted and not yet landed
   and the pass rows' lookup on each decode worker,
   `data/anndata/reader/matrix-pass.js`; `'compute held matrix <n>'`: a pass
   a run reads more than once, held packed between its readings in the bytes
   the run's plan gives it, `data/anndata/reader/held-passes.js`;
   `'computed maps'`: the cells and the placements of the scopes of mounted
   computed elements and the rows of a modality whose element is mounted,
   `data/anndata/reader/mounted.js`; `'computed scopes'`: the cell sets the
   computed store holds itself (told for work that has not ended, a result
   kept in memory, or, where nothing lasts, the open history's),
   `data/kept/computed-store.js`; {doc}`40_decisions_compute/08_computed_store`), a Compute
   diagnostic's arrays while its details are open (`'compute diagnostic
   <id>'`, `app/compute/ui/computed-list.js`: let go when its details close or
   its row is drawn anew, which another row's change or a result computed from
   it does not do, and when the row unmounts), a cell-order names digest's
   block of names while it is folded (`data/anndata/reader/names.js`), and `'unaccounted'` where the browser
   measures the page (cross-origin isolated pages of Chromium only: a tab on
   a host that sends the isolation headers,
   {doc}`39_decisions_cross_origin_isolation`; never a notebook widget or
   another frame). The measurement is advice: whatever the browser does with
   the call, the model counts what it counted and the opening goes on.
   While a computation's shared memory lives the measurement is not taken
   (`holdMeasuredSamples`): the browser counts a shared buffer once in
   every thread that holds it.
4. **The caches** divide what is left by `RESIDENCY_SHARES` (summing to
   exactly one). Every cache registers as a holder (`registerResidentHolder`:
   `bytes()` and `trim(budget)`), in whichever thread it lives; workers
   report to the page. When the allowance or the working set changes, every
   share over budget is trimmed (`settleMemory`), cheapest to rebuild first
   (`RELEASE_ORDER`). Decoded chunks of every open store share one budget
   (`formats/io/decoded-budget.js`). The share `history` holds the typed
   arrays of the action history's steps that no shown state uses
   (`app/history/value-pool.js`): past its budget the least recently used
   move to the browser's storage (the saved states' own store of arrays in
   IndexedDB, one array a transaction, dropped from memory only once the
   transaction has committed) and are read back, checked against their
   digest, when a move needs them. Like the selection undo steps it is kept
   to its budget and never emptied by a hidden page: its arrays are the only
   copy of a person's undo data until a write is confirmed. Where storage
   takes none (no IndexedDB, no Web Locks, no room, a refused write) they
   stay in memory, counted, over the budget.
5. **Short of memory.** A refused allocation smaller than the allowance
   (`allocateTypedArray`, heard by `recordAllocationFailure`, any thread) halves
   the allowance everywhere; it doubles back a step at a time on evidence
   (a granted allocation at least as large while the app holds the lowered
   allowance, or the refused size granted when another dataset opens). A
   tab the browser ended mid-opening is found on the next load
   (`app/page-memory.js`, a session-storage mark) and halves it too.
6. **Hidden, frozen, idle.** A hidden page lets every cache but the gene
   index and undo steps go; frozen or in the back/forward cache, the gene
   index too (`app/page-memory.js`). Workers of every pool end after
   `WORKER_IDLE_MS` (10 s) idle (`workers/idle-retirement.js`). So any tab
   switch releases every inactive field: its arrays go and `loaded` is false,
   what was set on it stays (its colors, every category shown, a full range),
   and it is read again when used. The visibility pass reads the arrays of a
   filter that narrows only, which `field/residency.js` keeps resident.
7. **Budgets never refuse.** Each is a residency policy: what is evicted,
   spilled to disk or read again, never what can be opened or shown. No
   budget has a floor or ceiling of its own.

The Python and R servers keep a 64th of the memory this process may use for what a
served store makes (`cache_bytes`, `cellucid-python/src/cellucid/_served_store.py`,
`cellucid-r/R/viewer-api.R`).

## Decisions and why

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-10-20 | **No fabricated limits.** A size or count bound exists only for a real platform limit (one `ArrayBuffer`'s length, a WebAssembly memory's 2^32 bytes, GPU texture size, a protocol field) or to bound untrusted input against what it declares. Every named limit is classified with its reason in `cellucid/tests/size-limit-allowlist-contract.test.mjs`. | An invented "512 MiB browser limit" refused real files and had spread to about ten places. | Refusing, truncating or hiding data because of its size; memory budgets that decide what opens. |
| 2026-10-26 | 77 bytes a cell in the working set, measured, not modeled. | Measured steady at 100M synthetic 3D cells with levels of detail (renderer and GPU processes together, Chromium, M1 Pro): 64.6 bytes of physical memory a cell for the points in 3D (53.3 in 2D), rounded up, plus 4 for the colored field's codes, 4 for one continuous field and 4 for its outlier quantile. On a 16 GB machine (an 8 GB allowance) 100M 3D cells built their levels of detail and 125M went into swap building them, so about 104M cells is what opens. An earlier 54 left out the spatial tree, draw order and GPU overhead, and fitted 148M cells to a 16 GB machine where 125M already swapped. | A per-cell figure nobody measured. |
| 2026-10-28 | **Count bytes, not the heap.** One ledger of holders in every thread replaces heap-percentage pressure. | `performance.memory.usedJSHeapSize` read 10,000,000 before and after allocating 512 MiB of typed arrays (quantized, rarely refreshed outside cross-origin isolation), counts no `ArrayBuffer`, and exists only on Chromium pages: pressure never arrived. | Thresholds on heap percentage; clock-driven cleanups. |
| 2026-10-28 | **Allowance = half the device; the working set first, the caches divide what it leaves.** | Before, the auto-fit and the caches were each sized against the full allowance: at the auto-fit limit they reached 100% of the device (Chromium, 16 GiB Mac: 111.6M cells, 8 + 8 GiB). | Two budgets spending the same bytes. |
| 2026-10-28 | **The page estimates the device and hands it to workers.** | A worker has no heap limit to read: a Chromium that caps `deviceMemory` at 8 gave the worker 8 GiB and the page 14. | Per-thread estimates that disagree. |
| 2026-10-28 | **Pages of one origin share the allowance**, liveness by Web Locks. | Two tabs each assumed the whole allowance. A lock is released by the browser when a page is gone (closed, crashed, discarded), with no timer. | Heartbeats and timeouts. |
| 2026-10-28 | **A refusal halves the allowance in every thread; evidence raises it.** | The browser's refusal is the only memory signal every engine gives; most per-cell arrays are allocated in the reader worker, whose refusals the page did not hear before. | A fixed floor or ceiling on any budget. |
| 2026-11-22 | **The memory model hears allocations through a listener of the allocator's layer.** `utils/large-arrays.js` `allocateTypedArray` and `copyTypedArray` are the one allocator of a typed array of any size, beside `allocateLargeArray`, and tell every grant and refusal of their thread to `onAllocation`, which `data/memory-budget.js` listens to as it loads. | The memory model is the data layer's and the allocation everyone's: a listener in the helpers' layer lets the model hear its thread's allocations, a refusal still halving the allowance in every thread, without the allocator knowing the model or a lower layer importing the data layer. A thread that loads no memory model (a decode worker) has none to tell, as before. | The allocator in `data/`, which the containers' readers below it imported |
| 2026-10-28 | **One idle rule (10 s) for decode, analysis, plot raster and figure-export workers.** | A worker is an engine of its own (tens of MB; the figure-export worker holds WebGL contexts). | Pools that keep workers for the page's life. |
| 2026-10-30 | **Speed and less download before memory, while memory is counted, bounded and explained.** Unexplained memory is a defect. | The product's priority order. Memory above every cell's is acceptable when counted and explained. | Trading time or re-downloads for memory (for example, releasing a subsample's ranks after growth). |
| 2026-10-30 | **An index pass under way counts as held** (`building()` on index access and segments, in the reader's `_heldBytes`), so genes kept for a cell-subset run are never held beside a building gene index past the share. | At 50M, a kept cell subset beside a 50M gene-index pass took the reader worker to 8.7 GB and failed (`Array buffer allocation failed`). | Keeping a run's genes against an unbuilt index's reservation. |
| 2026-10-30 | **Analysis workers' marker contexts are counted at what they hold** (`markerContextBytes`: the codes and the 2-4 B group index each worker builds from them, `heldBytes`). | They were counted at the codes alone (1 B a cell a worker). | Uncounted per-worker indexes. |
| 2026-10-30 | **What a share holds is counted where it is held.** An open subsample's rows and ranks (`'cell rows N'`), the page's cell identity, the view's row pointers (`heldBuffers`, reported under `columnIndex`). What the cell-rows lookups hold is this thread's part of the working set and is let go when the reader closes. | At 50M cells the reader worker held 2.34 GB after collection against 0.6 GB counted, before the count. | Per-cell arrays outside the ledger. |
| no date kept | **A level-of-detail build is admitted against the tab's heap before it starts**, by its peak (retained plus transient, `requireLodBuildHeapHeadroom` in `rendering/high-perf/lod-build.js`), not its settled size; a build in the tree worker is admitted against what this thread receives (typed arrays and about one tree node per thousand points, `LOD_WORKER_RESULT_HEAP_BYTES_PER_POINT`), not the worker's scratch | A build whose peak exceeds `jsHeapSizeLimit` produces no error on Chromium: 40M points with levels of detail did not return after 26 minutes, the engine collecting a multi-GiB heap while the tab stayed alive. A 100M-point 3D load that the tree worker builds was refused by the whole-build projection though this thread receives little of it | Admitting against the settled size; projecting a worker's scratch onto this thread |
| by 2026-11-12 | **Field residency is bounded in bytes**, a share of the allowance (`state/managers/field/residency.js`), and an inactive gene keeps its sparse form alone. | It is what stops "scroll through genes for 10 minutes → tab uses 10 GB"; the earlier entry-count bound did not, because each field object kept its arrays alive. A gene's sparse form is its entries instead of four bytes a cell (40 MB at 10M cells), so browsing genes holds one gene's column at a time. | A bound by entry count. |
| 2026-10-31 | **The page's inactive field data is counted from the cached fields only** (`state/managers/field/residency.js`: each field list indexed by cache key once, the views' gene lists together, then a memory report looks up the cached keys, each view's active field and the user-defined aliases). | The count is asked on every memory report (each worker report, each working-set change); it walked every field of every view, 30,000 genes, each time: 0.5-1.4 s of the page's main thread per markers run at 10M cells (traced). The same answer as the walk, bit for bit (`residency-cached-keys-contract`). | Walking the inventories per report. |
| by 2026-11-12 | **The dimension manager a publication replaced is held beside the publication, not in it,** and retired once that publication's interface has settled (`app/dataset/publication.js`). | A publication lives as long as its dataset is shown, and its stage holds every position, so a replaced dataset's positions would stay in memory as long. | Keeping the replaced manager in the publication. |
| 2026-11-06 | **A released field is no filter, and what cannot be read again is never released.** The visibility pass asks for a field's arrays only when it was read or its filter narrows (`hasCategoryFilter`, `hasRangeFilter`). Stay resident: a hidden category, the missing row hidden, a category's cell count (`_categoryCellLimits`), a filter on a deleted field, and a user-defined field's own arrays (its codes, a pushed column's values; a copy of a file's continuous column reads its values again). | A tab switch trims to nothing, so a field colored once kept `_categoryVisible` without codes and every later pass threw: on 0.9.7 live, "Verifying the branch failed: Observation category field 4 requires exact dataset-length codes", and the same for coloring, undo and jump. A continuous field threw the same way, and a category limited by cell count and a user's own column were lost: a pushed column's values and a duplicated field's codes exist nowhere else (`tests/browser/history-verify-released-fields.spec.mjs`). The check stays for a narrowing filter on a field not read. | Clearing `_categoryVisible` on release (a kept view's copy and every later reader would still have to know); skipping unread fields whatever their filter (wrong visibility). |
| 2026-11-15 | **No measurement of the page's memory while a computation's shared memory lives** (`holdMeasuredSamples`); one under way when the hold is taken is dropped. | The browser counts a shared buffer once in every thread that holds it: it reported several times what the searches held, and the excess would trim every cache. | Sampling during a run on shared memory |
| 2026-11-15 | **A chain of kernel programs is counted at its peak before it starts**, in one arena used step after step (`'compute'`, `app/worker-pool/kernel-run.js`). | Buffers of finished steps were not released by themselves; the plan that prices a chain is the plan the run follows, so the figure is what is held. | A step that relies on the collector; a price and a run from two computations |
| 2026-11-15 | **After a chain on shared memory its arena is kept for the next chain that fits, as a holder of the `analysis` share; on handed-over buffers the chain's workers are ended.** (Replaced on 2026-11-18, below: no arena is kept.) | A dropped arena is freed only when the collector gets to it; ending a worker is the one sure way to give its arena back. | A new arena beside an uncollected one |
| 2026-11-17 | **A stream read on more than one traversal is held only when the room holds a traversal** in the same memory kind, on as many workers as are then over soonest, every copy counted where it is held (`kernel-run.js` `residentPlan`; owner: "only when it fits"), counted in `'compute'` as part of the chain's peak, and **an arena that held one is not kept** after the chain. | Re-reading is 40 to 75 % of PCA's time on most sources; the selected entries cost about 8 bytes each for the run's length. Keeping an arena grown to hold a matrix would keep that memory after the run. | A stream always held; keeping every arena |
| 2026-11-17 | **A live view with no layout holds no position and the renderer no point** (`rendering/viewer.js` `liveShowsLayout`); the per-cell colors, transparency and highlight are kept by the viewer for the first layout. | A file with no embedding has nothing to draw; measured on 561,947 cells, 11.27 MB of GPU stores fell to 4 bytes. | Placeholder positions held for every cell |
| 2026-11-18 | **A computation's arena is held by its gang's workers alone, on both transports, and given back by ending them when its chain closes; it is counted until they are ended and no longer.** The `analysis` share holds no arena: `data/memory-budget.js` names what it holds (an analysis run's genes, its workers' per-cell context, the marker results kept), and no computation's arena is among it. | A buffer the page or the reader was posted lives until that thread's collector comes to it, which an idle page puts off for minutes (0.5 GB measured resident 20 s after both let it go); ending a thread gives back at once what it alone holds. Keeping a let-go arena counted and reusing it would hold the largest arena of a session for the page's life and saves no time (a fresh arena is written faster than a kept one is cleared). The cost is the workers' start before the next chain, 43 to 90 ms from the bundle, what a chain on handed-over buffers paid already. | A kept arena (page-held, counted, reused); an arena kept in the gang's workers for the next chain; the page's own measurement to find a let-go arena (it collects first) |
| 2026-11-18 | **On handed-over buffers each worker holds only its share of a stream's block**, outside its arena, counted at a bound that holds before a block is read (`copies` times a block's entries, with the members' drift). | Handed PCA on Suo held the resident stream in each of eight arenas (6.58 GB counted); each worker's share is about two eighths of a block (4.61 GB counted). | Every block to every worker |
| 2026-11-19 | **What the gang's workers hold is held to what the model counts**, and the scale spec's memory bar is the model's count for a step's computations (3 GiB shared, 5 GiB handed over); the browser's resident memory is recorded, not held to a bar (owner: "Free baseline, then count"). | macOS keeps resident the pages a process's allocator gave back until it needs memory, so the resident peak followed the rest of the machine (Suo's handed Prepare, the same code: 5.45 to 5.66 GiB on a quiet machine, 3.86 to 4.59 under other sessions' pressure). Counted against held, measured per worker in Chromium, found what nobody counted: the loess fit's arrays, a call's partials, the pieces of an input a worker is fed, the arrays made each call. | The resident peak as the bar; `footprint` as the bar (macOS only) |
| 2026-11-19 | **Scratch is counted on the workers that can run a phase naming it, and the pieces under way as the most over two adjacent steps, from what each phase says one of its calls sends.** | Every scratch buffer on every worker and twice every writable byte counted handed PCA's every buffer twice where its largest step moves only one share (4.94 GiB counted, 0.06 under the bar); now 4.38 GiB, its workers holding at most 3.88. | Twice every writable byte |
| 2026-11-21 | **A gang's member makes nothing for each unit it runs, and a fold's tile is its message alone**, so the garbage a member holds while it holds its arena is no part of what the model counts, in any engine. | An engine may let a thread hold its garbage up to about what the thread holds before it collects any (JavaScriptCore counts the arena), so in WebKit a member collected nothing for a run and Suo's shared PCA grew the page's process by 1.2 GB that nothing counted ({doc}`40_decisions_compute/05_engine_and_worker_gang`, the gang's garbage). | Counting a member's garbage (one engine's rule in the model) |
| 2026-11-17 | **A diagnostic's arrays are a working-set part only while its details are open** (`'compute diagnostic <id>'`), let go when they close, when the list redraws and when the row unmounts; a names digest keeps only its 16-character digest an opening. | A diagnostic of every cell (a 561,947-value histogram) is read from the result when looked at, not held beside it; the names are read once a save or check and folded as they arrive. | Diagnostic data kept with the result; the obs names held whole |
| 2026-12-23 | **A page's WebAssembly memories are shared out** (`utils/large-arrays.js` `MEMORIES_A_PAGE`, 120): the decode pool runs on at most a third as many workers, a gang makes at most two thirds (one a worker for its arena, handed over, where a step is a WebAssembly program; one a worker for the kernels of a JavaScript program; on shared memory the gang has one of each, whatever its size). | Chromium 158 grants a page and its workers 125 memories of 32 bits whatever their size, and 61 of 64 bits (Firefox 999 of 32 bits, WebKit more than 1,500), and each decoder and each kernel instance has one. On a page that saw 128 processors and shared no memory, neighbors stopped with "This computation needs 1.2 MB of memory in one piece": its exact search ran on 126 workers, each with its arena in one. | Asking until the engine refuses, which leaves none to whoever asks next; a number of workers for every page |
| 2026-11-15 | **No buffer size is assumed** (`utils/large-arrays.js`): the engine is asked, and an array it refuses is made in a WebAssembly memory, a 64-bit one past 2^32 bytes. | The sizes this page stated were one build's (the measurements below). | A constant for an engine's largest buffer |
| 2026-12-23 | **A buffer the engine makes and does not transfer crosses threads in pieces** (`crossesInPieces`), as a WebAssembly memory's array does; the engine is asked with an empty buffer of the size. | Chromium makes an `ArrayBuffer` of 8 GiB and transfers one of at most 2,145,386,496 bytes: the 3-D positions of 200 million cells (2.4 GB) were made in a worker and never reached the page. | A constant for the largest transfer; pieces for every array (a buffer that moves whole costs nothing) |
| 2026-11-15 | **The history's arrays live in two places**: what shown state uses in the working set (`'history'`), the rest in the share `history` (1/32, taken from `columnIndex`, now 11/32) and past it in the browser's storage, least recently used first (`app/history/value-pool.js`). | The pool held every version of every per-cell array for the dataset's life: each edit of a column of a million cells was another 4 MB that never left, and with computed and pushed arrays (an embedding, a graph of tens to hundreds of MB) a day of work no longer fit. What is shown is drawn (the live state holds the same buffers), so it is not a cache; the rest is. | The history as one working-set part that only grows; a share whose holder cannot trim because everything in it is pinned |
| 2026-11-15 | **Its storage is the saved states' own store of arrays** (IndexedDB `cellucid-history`, `arrays`, with one small record of `held` a pool and an array), not OPFS, though OPFS through a synchronous handle measured several times faster (a prototype of 2026-11-12, three engines: a write of 1.5 to 6 GB/s there against 0.15 to 0.8 GB/s for a typed array as an IndexedDB value). | The autosave writes every array of a kept history there already, so the second tier adds no second copy and, for those, no second write; the array and the record that says a page holds it commit in one transaction, which is what "dropped only after its write is confirmed" needs (a file and a record cannot commit together); a restore reads arrays whole; no worker hop. One array a transaction bounds what the browser holds while it writes (2.3 to 2.9 times the value, measured in that prototype). | A third store; two copies of each array; a drop before a commit |
| 2026-11-15 | **A stored array is kept by a holder record of a page that is alive**, told by a Web Lock (`cellucid-history-pool/<id>`), never by a saved state. | A saved state can be removed in any tab (Stored, Remove all), switched off, full or taken over; the pool's array would go with it and an undo with it. A collect lists the holders, then asks the locks, and removes only holders listed and not locked: a pool takes its lock before its first holder, so one starting between the two reads is never taken for dead. | Undo data whose life depends on the autosave; a heartbeat (timers are throttled in hidden tabs) |
| 2026-11-15 | **Comparisons read shapes, never arrays.** A value with an array out is kept as its shape (each typed array named `{"$array": digest}`, the form the canonical text already gives it); staleness by part, a delete's changed inputs, Verify's canonical hashes and a label's views read shapes. | They run synchronously and often (the State panel asks what is stale after every step); an array read from storage for a comparison would make each of them a wait, and two arrays are the same exactly when their digests are. | A comparison that awaits storage; `pool.get` answering half a value (it throws for a value that is out) |
| 2026-11-15 | **The pool trims in a task of its own**, never in the turn that gave it a value, and the history tells it when what is shown changed. | A capture puts a value before the history names it as shown; a trim in between would move out what is about to be used. | A trim from a write's confirmation in the same turn |

## Measurements that justify it

Apple M1 Pro, 16 GB, Chromium on Metal unless stated.

- **A history array to storage and back** (2026-11-15; the real pool over
  IndexedDB in a page of its own, Playwright's Chromium, Firefox and WebKit,
  persistent profiles, arrays of floats with no pattern). Sixteen columns of
  a million cells (4 MB each, 61 MB): written in 114, 296 and 1,362 ms (the
  first write of a WebKit profile took 1,167 ms of that; the others about
  13 ms each), so 7, 18 and 13 ms a column; read back and checked against
  their digests in 77, 277 and 86 ms, so 5, 17 and 5 ms a column. One array
  of 64 MB: written in 105, 261 and 230 ms, back in 66, 305 and 74 ms. A
  cell set of a million of two million cells (stored in the cell-set
  encoding): 16 to 21 ms out, 10 to 13 ms back. Digesting costs 1.6 to
  1.9 GB/s (0.9 GB/s in Firefox). After each case no byte of the arrays was
  left in page memory. So an undo to a step whose column is in storage waits
  some milliseconds, and one whose 64 MB graph is in storage a tenth to a
  third of a second.
- **A long day, in the contract suite** (`history-pool-storage.test.mjs`):
  about 150 edits of 16 KB arrays with moves and branches under a budget of three
  arrays keep the memory beyond shown state within the budget after every
  step, while more than twenty budgets' worth sit in storage; a reload
  reads none of them until a step is shown.

- **The model replacing heap pressure** (1M cells, 2026-10-28, before →
  after): analysis workers 15 s after a differential expression 11 → 2; a
  tab hidden 15 s holds 191 → 46 MB of array buffers and 1,135 → 921 MB of
  renderer and GPU memory; two tabs' allowance 8,192 MB each → 8,035 and
  8,079 MB; a local dataset left for a sample keeps its reader worker →
  closes it.
- **Differential expression at 10M** (2026-10-28): the tab crashed (renderer
  +2.5 to 3 GB within 2 s); the cause was the reader worker's heap, 4.0 GB of
  about a million one-cell reads in flight, not the analysis workers. With
  every read priced at least one request of the link: Wilcoxon 2.8 s,
  renderer peak 4.5 → 2.4 GB, reader heap 4.0 GB → 4 MB; at a million cells
  the unpriced read held 1 GB of heap for 5.5 s (the pricing:
  {doc}`23_decisions_partial_reading`).
- **Neighbor graphs at scale** (2026-10-30): forward adjacency (8 bytes an
  edge + 4 bytes a cell held) replaced edge records. 50M cells, 349.7M edges
  build and show in 40.0 s (refused before: "Array buffer allocation failed"
  after a 10.4 GB build), `graph` working set 2.9 GB; a k = 15 graph of 50M
  cells (350M edges) holds 3.0 GB and peaks at 3.2 GB while it is built
  (float32 weights); 10M edges reader worker
  peak 6.6 → 3.0 GB, page 2.5 → 1.2 GB. See {doc}`24_decisions_graph_edges_at_scale`.
- **Held against counted** (2026-10-30). Node, reader worker handler, live
  `ArrayBuffer`s after collection against `memoryReport()`:

  | Case | Before | After |
  |---|---|---|
  | 50M Zarr v3, every cell, first k-NN rows | +1,087 MB (two 537 MB tables), 0 counted | +214 MB (array inverse), counted |
  | 10M Zarr v3, 5M uniform share, after opening | 201 MB held, 20 MB counted | 140 MB counted (one `CellRows`) |
  | 10M Zarr v3, every cell, edges + 21 genes, released | 488 MB held, 487 counted | unchanged |

  Browser heap snapshot, 50M Zarr v3 sharded store picked, after edges: the
  reader worker's 2,357 MB were all live `ArrayBuffer`s (no allocator
  slack); uncounted were the open view's row pointers (400 + 400 + 200 MB)
  and a kept index copy's pointers (42 MB), now counted.
- **Page side at 10M** (2026-10-30): a gene crosses from the worker in its
  sparse form when smaller, and inactive genes are kept as that form
  alone; a gene shown on the page 66 to 70 → 6 to 10 ms of main thread,
  a partial answer 146 → 6 ms (Node).

- **The device and the platform's buffers** (2026-10-28 for the buffer sizes, Playwright
  builds on macOS arm64). On a 16 GiB Mac, Chromium 151 reports
  `deviceMemory` 16 and its V8 heap limit is 3.76 GB (about a quarter of
  physical memory), so the estimate past an 8 GiB report that may be a cap
  is 14 GiB, not 8. The largest `ArrayBuffer` an engine grants has changed
  between builds. On 2026-10-28 (Chromium 151): 2,145,386,496 bytes in
  Chromium (2,080,374,783 in earlier builds), 2^32 in WebKit and 2^34 in
  Firefox. On 2026-11-15 (Playwright builds Chromium 158.0.8127.18, Firefox
  159.0, WebKit 27.2): 8 GiB in Chromium, 16 GiB in Firefox and WebKit, for
  an `ArrayBuffer` and a `SharedArrayBuffer` alike. The largest one a
  `postMessage` transfers is a size of its own (2026-12-23, the same builds on
  Linux): 2,145,386,496 bytes in Chromium, one byte more is refused; Firefox
  and WebKit transferred 2^32 + 8, the largest tried. Asking with an empty
  buffer took at most 4 ms and gave the answer the transfer gave. A 32-bit
  `WebAssembly.Memory` holds up to 2^32 bytes on all three and behaves as an
  ordinary buffer for reads, writes, `set`, `subarray` and `slice` (checked
  on each engine at 2^31, 2.6, 3 and 4 GiB); a 64-bit one was granted to
  16 GiB on all three. The code assumes none of these sizes
  (`utils/large-arrays.js`).
- **A computation's memory against what the browser reports** (2026-11-15,
  Suo's neighbour search, 561,947 cells): counted 339 MB on shared memory
  and 1.91 GB on six workers with handed-over buffers (one 318 MB arena
  each). During searches that held 0.7 to 1.6 GB on 8 workers of shared
  memory, `measureUserAgentSpecificMemory` reported 5 to 9 GB. Over four
  steps at 5M cells that each allocated their own buffers, WebKit's
  processes grew from 2.8 to 6.3 GB.
- **The level-of-detail build's heap** (Chromium on ANGLE Metal; `LOD_BUILD_*`
  in `rendering/high-perf/lod-build.js`). Fitted from a 5M, 10M, 20M and 30M
  point curve: the settled heap is 79.8 bytes a point plus 24 MiB with the
  index built and 51.9 bytes plus 20 MiB without it, so the build retains
  27.9 bytes a point plus 4 MiB. The transient term adds the scratch alive
  at the same time: three `Uint32Array(pointCount)` in the ordering pass
  (12 bytes: the points by priority, each one's draw unit and the draw order), the leaves and child chain of `buildNode`
  (about 8.6), and 16 that was a point-count-sized packing scratch at
  calibration and stays as margin until the 40M-point hang is measured
  again (the stores are now gathered on the GPU). The renderer process's own
  cap measured 4,395,630,592 bytes. WebKit rendered the same 40M load and
  Firefox refused it with a stated WebGL `OUT_OF_MEMORY`. A build in the tree
  worker leaves this thread only the decoded tree's nodes: 1.06 bytes a point
  at 2M and 1.53 at 10M after a collection (V8 in Node 26, 3-D, 1,000 points
  a leaf), rounded up to 2. Typed arrays are outside `jsHeapSizeLimit`:
  Chromium accepted 15 GiB of `ArrayBuffer`s with a 4.1 GiB limit (the 50M to
  100M point scale probe of the three engines). A 100M synthetic 3D load in
  the tree worker had 2,121 MiB of heap in use against a 4,192 MiB cap.
- **Requests and bytes only an export reads.** Held requests are bounded by
  the fetched-bytes budget, oldest first: a 21,285-cell export of a 10M-cell
  file held 210 of its 216 fetched MB to its end, and HLCA core's 808 MB
  export peaked at 970 MB instead of 726 MB. A cell export's own bytes are
  read once and not handed to the page's memory of fetched bytes: an export
  of 21,285 cells of HLCA read 812 MB
  ({doc}`25_decisions_exports`).
- **Strings and field walks.** A short ASCII string made a character at a time is a chain of as many pieces until it is first read whole: the names of 1M cells of a 10M-cell Zarr store, 22 characters each, held 391 MB of heap built so and 91 MB made whole (`formats/zarr/codecs/vlen.js`). Count loops that walked every field for every cell and re-derived each filter's state were most of a categorical field switch at 5,000,000 cells; filters that can never hide a cell are left out of them (`state/managers/field/summary.js`).
- **A day of use holds nothing more** (2026-11-11, Chromium, demo catalog
  2-D and 3-D datasets opened in turn): one round is a dataset opened,
  coloring by a gene, a field and a category, a filter, two kept views
  cleared, every analysis opened in a window (two run) and closed, a panel
  floated and docked, a highlight, a figure export, a camera path played,
  smoke and edges on and off, a subsample read and every cell again, two
  agent turns and New chat, three undos and redos. From the fourth round on,
  rounds of the same dataset end with exactly the same listeners, abort
  controllers, live WebGL objects (one context), observers and intervals,
  one reader worker and the byte cache's worker once the pools have retired
  their idle workers, and no frame requested at rest. The heap still grew 0.3 to 0.9 MB a round, all of
  it V8's compiled code and the browser's performance timeline (heap
  snapshot diff). `tests/browser/day-of-use-lifecycle.spec.mjs` keeps it.

## Tried and reverted

| What | When | Result | Would need |
|---|---|---|---|
| Heap-percentage monitor (75 / 85 / 95%), the dimension manager's own heap check, a 5-minute periodic cleanup | replaced 2026-10-28 | Blind on every browser (above); the cleanup cleared caches on a clock whatever the memory. | Nothing: the ledger replaces them. |
| Releasing a subsample's rank arrays after the last growth step | 2026-10-30 | Built, then removed: the next Apply had to rank again, seconds at 50M. The ranks stay, counted in `'cell rows N'`. | A case where those bytes are unexplained, which they are not. |
| The inverse of an open subsample's rows always as a hash table | replaced 2026-10-30 | 1.07 GB at 50M cells, uncounted. Now the smaller of the table and a 4-byte-a-row array (200 MB), counted. | — |

## Known limits and open items

Real platform limits the model designs around (details in
{doc}`28_decisions_rendering_layers`, its decision rows under "Stores, orders,
trees and the frame" and its section "The point stores in detail"): one `ArrayBuffer`
(a size of each engine's and build's own; an array the engine refuses is
made in a WebAssembly memory, `utils/large-arrays.js`), and the largest one it
transfers to another thread (a larger one crosses in pieces, so it ends no
opening: 250 million 3-D cells, the most the synthetic data make, open and
turn in Chromium on a Tesla V100 of 32 GB, the page holding 7.3 GB and the card
5.2 GB); a 32-bit
WebAssembly memory's 2^32 bytes (past it a 64-bit memory, where the engine
makes those); Firefox and Safari report no device
memory (taken as 8 GiB; a tab ended mid-opening halves it).

Open:

- **One large array in IndexedDB.** A history array of hundreds of MB (a
  pushed graph of a million cells) takes seconds to write in Firefox and
  WebKit and is read whole; the autosave writes the same record. Moving the
  `arrays` store's large records to OPFS files is one change for the
  autosave and the pool together.
- **A save reads the history whole.** A session file, a named save and a
  shared file are written from memory (`history.readWhole()`): every array
  in storage is read back for the write and let go after it, so for that
  moment the page holds what it held all the time before the second tier.
- **A history array held twice.** A step's parameters and the state it made
  can hold the same bytes in two buffers (a pushed column and the field it
  became); both are counted, and both leave memory together once neither is
  shown.
- **WebKit counts removed records.** `navigator.storage.estimate().usage`
  did not fall in WebKit after 125 MB of arrays were collected (it fell to
  0 in Chromium and Firefox).
- **50M reader worker, held against counted.** After the pointer fix, a
  168 MB read held in a promise and about 250 MB of arrays with no owner in
  the snapshot (about 418 MB in all) were still unattributed at 50M (not
  reproduced at 10M).
- **Not counted** (stated in {ref}`memory-budgets`): GPU objects beyond the
  working set's measured share (kept views' color stores, highlights, edge
  geometry), sharded Zarr shard indexes, and the read activity log's
  operations under way.
- **A subset read's short-lived buffers** in the reader (about 1 GB of
  transient `ArrayBuffer`s at 10M during a differential expression) are not
  in the ledger.
- **Firefox during differential expression**: about 870 MB more than
  counted, unattributed (analysis buffers held account for about 55 MB at
  2.28M cells; attributing the rest needs a per-thread measurement).

## Where the code and tests live

| Concern | Module(s) | Tests |
|---|---|---|
| Device, allowance, working set, shares, ledger, refusals, report | `data/memory-budget.js` | `cellucid/tests/memory-budget-contract.test.mjs`, `cellucid/tests/memory-pressure-release-contract.test.mjs` |
| Pages of one origin | `data/memory-census.js` | `cellucid/tests/memory-census-contract.test.mjs` |
| Hidden, frozen, ended mid-opening | `app/page-memory.js` | `cellucid/tests/interrupted-opening-contract.test.mjs`, `memory-pressure-release-contract` |
| An unseen page nobody asks anything of | `app/page-rest.js`, cellucid-python's `_agent_viewer.py` | `cellucid/tests/page-rest-contract.test.mjs`, cellucid-python's `tests/test_agent_viewer.py` |
| Worker lifetimes | `workers/idle-retirement.js` | `cellucid/tests/worker-idle-retirement-contract.test.mjs` |
| Decoded chunks' shared budget | `formats/io/decoded-budget.js`, `data/anndata/decoded-chunks.js` | `cellucid/tests/decoded-chunks.test.mjs` |
| Allocations that report refusals | `utils/large-arrays.js` (`allocateTypedArray`, `onAllocation`), `data/memory-budget.js` (listens) | `cellucid/tests/per-cell-allocation-contract.test.mjs` |
| Files a dataset list converted where nothing can be stored | `data/listed-stores.js` | `cellucid/tests/listed-stores.test.mjs` |
| Open rows and ranks counted | `data/anndata/reader.js` (`_cellRowsPart`), `data/anndata/views/cell-subset.js`, `data/subsample.js` | `cellucid/tests/cell-rows-lookups-contract.test.mjs` |
| Analysis memory | `app/analysis/shared/gene-stream-runner.js`, `app/worker-pool/worker-pool.js`, `app/analysis/data/data-layer.js` | `cellucid/tests/analysis-gene-reads-bounded-contract.test.mjs` |
| A chain of kernel programs | `app/worker-pool/kernel-run.js`, `numerics/engine/chain.js`, `data/memory-budget.js` (`holdMeasuredSamples`) | `cellucid/tests/kernel-run-contract.test.mjs`, `cellucid/tests/memory-budget-contract.test.mjs` |
| Auto-fit against the allowance | `data/anndata/subsample-plan.js` | `cellucid/tests/scale-auto-fit-budget.test.mjs` |
| The history's arrays: what is shown, the share, storage | `app/history/value-pool.js`, `app/history/autosave.js` (`poolStorage`), `app/history/autosave-store.js` (`held`, `planCollect`, `deadPools`), `app/history/dataset-history.js` | `cellucid/tests/history-pool-storage.test.mjs`, `cellucid/tests/browser/history-pool-storage.spec.mjs`, `cellucid/tests/memory-budget-contract.test.mjs` |
| Page holders and per-cell array ownership | `app/state/core/data-state.js` (inactive fields, unshown layouts, cell identity), `app/state/managers/field/residency.js`, `app/state/managers/per-cell-array-ownership.js` | `cellucid/tests/view-memory-ownership-contract.test.mjs`, `cellucid/tests/residency-cached-keys-contract.test.mjs`, `cellucid/tests/browser/kept-views-memory.spec.mjs` |
| Lifecycles: nothing kept from one round of use to the next | every owner's teardown (`assets/js/ARCHITECTURE.md`, Rules that hold everywhere) | `cellucid/tests/browser/day-of-use-lifecycle.spec.mjs` |
| Named limits and their reasons | (every module) | `cellucid/tests/size-limit-allowlist-contract.test.mjs` |
| A copy of the open dataset (working-set part, budget) | `data/anndata-reader-worker.js` (`writeAnnDataCopy`), `data/anndata/write/copy.js` | `cellucid/tests/anndata-copy-contract.test.mjs` |
| Server caches | `cellucid-python/src/cellucid/_served_store.py`, `cellucid-r/R/viewer-api.R` | — |

## Related pages

- {ref}`memory-budgets` in {doc}`06_state_datastate_and_events`: the model,
  its shares and a table of budgets per device.
- {doc}`09_data_loading_pipeline_and_caching`: caches, kept data and
  browser memory.
- {doc}`20_read_path_architecture`: memory as a cross-cutting concern of the
  read path.
- {doc}`28_decisions_rendering_layers`: GPU memory and `ArrayBuffer` limits
  (the point stores in detail).
- {doc}`21_decisions_decoders_and_codecs`: decode workers and their memory.
- {doc}`23_decisions_partial_reading`: what a share costs, memory included.
- {doc}`24_decisions_graph_edges_at_scale`: the graph's working set.
- {doc}`26_decisions_served_store_and_widgets`: the servers' caches.
