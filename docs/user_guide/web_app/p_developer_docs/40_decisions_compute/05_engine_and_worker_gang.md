# Decision record: Compute, the engine and the worker gang, on both transports

## At a glance

- **What it is.** How a kernel runs. A kernel is a program (`numerics/program.js` `defineProgram`): its buffers,
  its phases of units, and a plan. One of three executors runs it with the same bytes out: inline, as one member of
  a gang, or as a gang on the page's pool. On a cross-origin isolated page the gang shares memory. Elsewhere it
  hands buffers over, and the page passes a member's messages on. The page also holds the price of time and memory,
  streams read while a program runs, folds, and the frame rule that sets a gang's workers.
- **Where it lives.** `numerics/program.js`, `numerics/engine/` (`inline.js`, `member.js`, `gang.js`, `chain.js`,
  `layout.js`, `held.js`), `app/worker-pool/` (`worker-pool.js`, `pool-worker.js`, `kernel-run.js`, `frame-watch.js`),
  `utils/machine.js`. Tests: `numerics-engine-contract`, `kernel-run-contract`, `compute-methods-contract`, browser
  `compute-determinism-*.spec`.
- **What binds it.** Shared memory is a transport, not a second algorithm (2026-11-11). Memory is shared where the
  page is isolated (2026-11-12). A unit declares what it writes and a guard holds it to that; one arena a chain,
  laid out before the first step; a price is the plan the run follows (2026-11-15). Handed over, two snapshots are a
  pair and a graph read by rows is held by rows (2026-12-09); a chain is planned in the room less what the reader
  holds beside it (2026-12-10); each member holds its own parts of owned state, and no more than two blocks of a
  stream are on their way at once (2026-12-20). Handed over, a call is about two messages a member, through the first
  (2026-12-20); rows a later step reads as they were written stay where they are, a result lies whole on the first
  member alone, and a member's arena is as long as the steps it runs in (2026-12-23).
- **Numbers now.** Measurements is a dated log, each entry measured on the code of its day: the neighbor search of
  the 561,947-cell dataset first (3.2 to 3.8 s on 8 shared workers in each engine), what a handed gang holds last (label
  propagation there 3.86 GiB on 8 workers, 6.51 before).
- **Related.** The frames the page keeps while a gang runs: {doc}`06_frames`. The matrix pass that streams a
  matrix: {doc}`07_matrix_pass`.

(compute-record-engine)=
## The engine and the worker gang, on both transports

### What it does now

**A kernel is a program** (`numerics/program.js` `defineProgram`): its
buffers by name and role (input, state, output, a worker's scratch), its
phases of **units** (a unit is a piece of the data: a range of rows, a tree,
a resolution), each unit declaring the byte ranges it may write, and a `plan`
that calls the phases in order and reads only the run's shape, its
parameters and the merged numbers its calls answer. A program never asks how
many workers run it. Three executors run one with the same bytes out
(`numerics/engine/`):

| Executor | Runs a program | Used by |
| --- | --- | --- |
| `inline.js` `runInline` | in the calling thread, one unit after the other | tests, scripts, and as what a gang's bytes are compared with |
| `member.js` `runMember` | as one worker of a gang | a pool worker that is posted a start |
| `gang.js` `runGang` | by starting one member on each worker it is handed, hearing progress, and stopping the gang | the page's pool |

**Two transports, one implementation.** On a cross-origin isolated page the
gang shares memory: the run's arena is one `SharedArrayBuffer` (or a shared
WebAssembly memory), which the gang's first member makes and posts to each
other member over a port of its own that the page makes and hands both ends
of (`gang.js`, `holders`; `member.js` `homeOf`); members take units from a
shared counter and meet at a barrier after each phase call (`control.js`).
On any other page (a notebook frame can never be isolated) each member makes
and holds an arena of its own on buffers handed over. After a call each peer
sends the first member one message: the bytes of the ranges it wrote and its
units' partials. The first member merges the partials and answers every peer
with what they merge to and the bytes of them all, in pieces of at most 1 MiB
(`handoff.js` `PASSED_PIECE_BYTES`), each in a buffer of exactly its length;
a piece of half that or more goes round the gang from its writer instead, and
an output's ranges go to the first member only (`member.js` `Mesh`). So a
call is about two messages a member, whatever it sends. What
one member posts for another goes to the page as an event of the run, and
the page passes it on at once to the other member's worker with the same
buffers transferred again (`KERNEL_PASS`, `member.js` `deliverToMember`).
The last member a buffer reaches gives it back at once (`releasePiece`): no
buffer travels back to its writer. The page reads nothing of a message,
copies nothing and keeps nothing, and neither the page nor the reader worker
is ever posted a computation's arena, on either transport.

**A computation is a chain of programs in one arena** (`engine/chain.js`
`planChain`, `engine/layout.js` `chainLayout`): the arena is laid out for
every step before the first runs, with each buffer's lifetime, so a later
step reads an earlier step's output where it lies (a `link`) and no step
waits for the collector to free the one before it. The arena is a 64-bit
WebAssembly memory when the whole chain passes what a 32-bit one holds
(65,535 pages).

**An array reaches a run or leaves it as a handoff** (`engine/handoff.js`):
a port it crosses in pieces of whole rows of about 16 MiB, under credit (a
window of 2 pieces, then one more for each piece done), between the reader
worker (`data/kept/handoff.js` `openTarget`) and the gang's first member, on
both transports. The first member copies what it is fed into the arena
(`member.js` `Intake`): on shared memory the run starts once it has every
input, at a barrier; handed over it passes the same bytes on down the gang in
pieces of at most 1 MiB (short rows as whole rows, as many as a piece holds;
only a row longer than a piece is cut within it). An output leaves the first
member over a port (`sendArray`). A piece a thread is through with is
detached at once (`releasePiece`), which frees it without waiting for an idle
thread's collector. The page holds no array on either transport.

**An output's NaN.** Each piece of an output the first member hands out,
and of an output stream it hands on, is a copy whose every NaN is the quiet
NaN (`handoff.js` `outputPiece`), and `runInline` returns its outputs so:
one NaN in every engine, whatever bits a file or an operation gave it
({ref}`compute-record-numerics`, a NaN in an output).

**How long an output is handed out.** A step's output is handed out (its
first member sends it over its port as its reader asks) for as long as the
chain's arena holds it as its step left it, and no longer: through every step
up to the last that reads it in place, the steps between included, and not
past the step before one that overwrites it (an input of that step declared
`consumed`). An output no later step reads is handed out through its own
step only. `layout.js` `chainLayout` says it of each output (`heldUntil`),
from the same lifetimes it lays the arena out by; `chain.js` `heldOutputsAt`
is what a step's first member keeps handing out (`member.js`), and the page's
chain answers it (`kernel-run.js` `Chain.heldUntil`), which the run reads to
take an output before the first step that drops it starts
({ref}`compute-record-trajectory-numerics`, Palantir as a method). A sender
that stops before an array is whole (stopped by its signal, or failing) says
so on its port, `{gone, kind}`, and its receiver fails at once with those
words (a cancellation stays one of its kind). When a step starts, member 0
stops handing out every earlier output the step does not keep, with words
that name the output, its step and the step that started; a read of such an
output, begun before or after, fails at once. A read of an output whose
workers are ended (the chain closed, a run stopped or failed, the pool failed
or ended) fails too: each output's receiving port is given its sender's life
(`handoff.js` `holdSender`), which the chain aborts, and a port passed on to
the reader worker is read under a signal joined with it
(`anndata-reader-client.js` `computedPut`).

**One pool** (`app/worker-pool/worker-pool.js`: one worker a core less two)
does all CPU work of the page side: the analyses' tasks and the kernel
programs. A gang is held for a chain (`holdGang`); a member goes back to its
worker's own tasks between a kernel's units, so an analysis sent during a
computation is answered while it runs.

**From the page** (`app/worker-pool/kernel-run.js`): `priceChain(steps)`
answers what a chain costs here before it starts (time, the bytes held at
the peak, the workers, the transport, a `limit` when it may not finish),
`openChain(steps)` → `chain.run(i, {inputs, signal, onProgress})` →
`chain.close()` runs it, and `runKernel` runs one program on arrays the page
holds. **A price is the plan the run follows**: the workers, the bytes and
the layout come from one function. A chain's memory is counted from its
opening until its gang's workers are ended (the `'compute'` part of the
working set, {doc}`../27_decisions_memory_model`). After a chain whose steps
ran, its gang's workers are ended, on both transports (`Chain.close`): that
gives its arena back at once, and the close answers when the pool says they
are ended (`restart`, `onEnded`); the next chain holds its gang once new
workers have started in their place (`lastClose`). A run is stopped, and a
member that fails ends its run, by ending the gang's workers on both
transports too: a member waiting for a piece nobody will send can be stopped
no other way. An arena the engine refuses (`layout.js` `makeArena`: a
`RangeError` of code `ARENA_REFUSED` with the bytes asked for) lowers the
memory allowance (`recordAllocationFailure`) wherever the member that was
refused ran.

**A pool worker loads the code of what it runs** (`pool-worker.js`,
`numerics/programs/index.js`). Every chain starts its gang's workers afresh,
so what a worker loads to start is paid on every chain. A member loads the
program of its run and no other (`loadProgram`; the list of programs is their
loaders, `loadPrograms` every one), and the analysis tasks' code comes with
the first analysis task: a worker that runs one kernel loads the engine and
that program (about 20 to 30 modules from the sources) instead of every
program and every analysis operation (97). Every analysis task waits on that
one load, so tasks still run in the order they came; a run's messages that
come while its program loads are kept for it. In the bundle every program is
in the one file.

**The worker count follows the machine, never an engine's name**: the pool's
size, what each program takes (`workers(transport, poolSize, S)`), the
memory the page may use, and the page's own frames
(`app/worker-pool/frame-watch.js`). Only a frame the page waited for with
its thread free, and with nothing of its own being drawn, is counted: what
held the page's thread is taken off each frame, and a frame that closes
behind the viewer's own drawing is not judged
({ref}`compute-record-frames`). A chain is judged by the typical second of
its runs, never by its worst frame: where the page waited longer than 50 ms
for a frame in most seconds, the next chain takes half the workers. Every
change of the count is a trial: fewer workers that do not shorten the wait
are given back, two chains in a row in time double a lowered count again,
and a raise that makes the page late is taken back; a trial that failed
makes the next of its kind wait twice as many chains. A chain under three
seconds judges nothing. The count is kept in the page's memory alone, so
each visit starts with every worker. A result is the same at any count.

**A share is planned with the choices of every cell** (`kernel-run.js` `planFor`). The plan makes its choices against
the room (what the memory model's allowance leaves, less what the reader holds beside the chain, below): the most
workers whose plan fits, then each output stream it would
spill held instead where the room holds all of it, then what it reads of the matrix more than once held between its
readings. Where that leaves something to be spilled or read again, it plans the same on one worker fewer, and one
fewer again until nothing is, and takes the plan that is over soonest (`roomPlan`, below). That last is a ladder of two rungs: the reader holds each such pass packed, whole or its first blocks
({ref}`compute-record-held-pass`), and a stream read on more than one traversal is held resident in the gang's own
slots where the room holds that as well. The resident stream saves the packing, the unpacking and the posting, at
about three times the packed bytes, so it comes second; a pass that then has one reading left is not packed. Each buys time with memory, and on handed-over buffers a worker holds nearly the whole arena (all but a pair's
partner, the other workers' parts of owned state, what is held by rows and what the first alone holds, below), so a plan on W workers
holds about W times what one holds. Made share by share, the choices fall as the share grows, and the bytes fall with
them: t-SNE at 400,000 cells handed over priced 25% on 4 workers at 4.11 GB and 50% on 1 at 1.80 GB. So a chain of a
share of the cells is planned with the choices of the same chain on every cell of the dataset (`price.js`
`wholeOf`: the run's plans at `scope.datasetCells`, every size scaled, every rule asked again, `plansAt`): on the
workers that chain's plan takes, at most, and holding only the streams it holds (`heldKeysOf`, a stream named by its
step, its program and its name). Under one set of choices every count of a plan grows with the cells, so a share never
costs more time, memory or download than a larger share, and every cell is planned as it would be alone. The price and
the run ask the same whole (`priceChainSteps(steps, {whole})`, `openChain(steps, {whole})`; a method's second part by
`secondPartOf`), so the run holds what its price said. No byte of a result changes: a result is the same at any
number of workers and whether a stream is held or read again.

**Except where every cell fits on no number of workers.** Where the plan of every cell holds more than the room on any
number of workers (a dataset too large to run whole in that browser), there is no plan of every cell to bound a share
by, and each share is planned as it is alone (`planFor`: the most workers, and streams held, its own memory allows).
Its time and download still never exceed a larger share's (of the plans its room holds it takes the one over soonest,
and a larger share's choices are among them); its
memory may: on shared memory by a worker's own parts, on handed-over buffers by up to an arena a worker. The check
(`compute-methods-contract`) states this one exception, and holds there that each share's plan is its plan alone.
A method in two parts decides it for each of its chains: a part whose every-cell plan fits is bounded by it.

**The reader's fills are planned beside the chain** (`kernel-run.js` `planFor`). While the reader hands a step its
inputs it holds them beside the chain's arena (`price.js` `fillsHeldOf`), and the price's peak is the chain plus the
most it holds in one step. Those fills follow the plan: a plan on fewer workers holds a stream in larger pieces. So each
plan tried is judged with the fills of that plan itself (`price.js` `fillsBeside`): a worker more, an output stream kept
and a stream held resident are taken only where that plan and its own fills fit the room, and a room between the chain
with a stream held and that plus the fills reads the stream on every traversal and fits. The run opens its chain with
the same judgement (`run.js`, `price.js` `fillsOf`). The plan of every cell that bounds a share's is chosen beside
every cell's own fills, as a run of every cell would choose it, so a share is never bounded by a plan its whole would not
take. Planning is a sequence of steps the page runs in slices of about 12 ms (`finishStepsInSlices`), so a price that
tries many plans holds no frame.

**Prices compared are taken in one state of the pool.** A chain's price counts what the run waits for the pool's
workers to start where they are not running when it opens (`kernel-run.js` `poolStartMs`, `worker-pool.js`
`WorkerPool#startWaitMs`): nothing while they run, all of a start not begun, and of a start under way what is left of
it then. A chain's close ends its gang's workers and starts new ones in their place, so for that start's length every
price is taken at a later moment and counts less of it: the price is a function of its inputs and of the moment, by
design, because it is the time until the result of a run opened now. The page prices one run at a time; nothing in the
product compares two prices taken at different moments (the smaller-share search bisects on memory, which the clock
does not move).

So the share rule ("a share never costs more than a larger one") is a statement about prices in one state of the pool,
and every test that compares the time of two prices takes them there: after `closesSettled()` (no close under way), or
compares `ms - startMs`. The share check of the planner (`kernel-run-contract`, "a share is planned with the choices of
the plan of every cell") also asserts that every share it compares waits the same start, so a comparison made during a
start fails at once, on any machine, instead of only when the machine is slow enough.

**Time is priced from the runs nearest a shape, by worker count.** A
program's `work` states, for every phase, its count and how many times its
plan calls it at most (`calls`); work done inside another phase's calls makes
none of its own. A step that reads what an earlier step of its chain makes is
laid out for all that can hold, and its work is counted by what it is expected
to hold (`expected` of the output it reads, `numerics/program.js`; the step's
`expectedS`, `engine/chain.js`): a graph of neighbours has room for two entries
a neighbour listed and holds about three quarters of them. A run keeps, for each phase on the number of workers it ran
on, its latest runs (`kernelRuns`, `'<program>.<phase>@<workers>'`, each
`[calls, count, ms]`, sixteen at most, kept across visits under
`cellucid:kernel-runs:v2`; `noteKernelRuns`). A phase's stated time is the
engine's part a run (`STATED_PHASE_NS.run`: once in a run that calls the
phase, its code made ready on workers each chain starts anew and its first
call's way through it), a part a call (`.call`) and a part more for each
member of the gang past the first (`.member`: the gang's barrier, and on
handed-over buffers what each member is handed for the call and posts back), a
part a partial value (`.partial`: every unit's partial values, merged on one
thread after the call), a warm-up a program may state for a phase (`warmup`,
nanoseconds once a run: what its code takes to come up to speed on every
worker of the run's fresh gang, all at once), and the program's rate a count of
one worker (the gang's time a count times the workers the phase ran on, the
parts taken out) divided among the workers. Shared memory: 0.45 ms a run, 8 µs a
call, 10.5 µs a member, 4 ns a partial value; handed over 1.05 ms, 5 µs, 65 µs
and 6 ns. A price of a phase on the workers it
would run on now (`kernel-run.js` `priceOfRuns`, `shapedMs`) places it among
that number's runs by its stated time: each measured shape is taken at the
median of its times, the shapes in the order of their stated times, each no
less than one stated cheaper (a running maximum); a shape between two is
priced on the line between their times, by its stated time; one below or above
them all at the nearest one's time scaled by the stated times. The rule is one
function, `utils/measured-times.js` `nearestMeasuredMs`, which a run's own parts are
priced by as well (`price.js` `sizedMs`, {doc}`11_run_queue_and_price`). So a
shape the page ran is priced at what it took,
and the price never falls as the stated time grows: a share never costs more
than a larger share. On a number of workers never run, each number that ran
prices the shape and a part every run has and a part divided among the
workers, fitted over them (neither below zero), estimates it, `estimated`;
before any run, the stated parts alone, `estimated`
({doc}`11_run_queue_and_price` has the price's own parts beside the
programs). A program's stated rate of a phase is the nanoseconds
one worker takes for one count as one of a gang of every worker the pool runs
(the gang's measured time a count times its workers), the geometric mean of
what Suo and the PBMC measured in Chromium on this machine's gang (8 workers;
the neighbour search 6 on handed-over buffers), so a first price on the
largest and on a mid-sized file of workflow 1 is off by the same factor at
most; a phase only one of them reaches takes its own. A phase quicker than a
worker's clock (a tenth of a millisecond on a page that shares no memory) is
kept as measured at 0, not dropped, so a second run of it is priced from what
the first measured.

**A phase's time is its work; every phase and exchange a plan makes is work
its program states.** A member starts a stream call's clock once the block it
reads is whole and answers its waits for blocks apart (`waitMs`): before, a
phase that read a stream measured how fast the blocks came (QC metrics'
`cells` measured 111 ns an entry on Suo, of which its work was 6). A
program's `work` (`numerics/program.js` `StatedWork`, `workOf`) names each
phase its plan calls with a count of what one call costs, each exchange of
owned state the plan makes (`{ exchange, buffer, count }`, `exchangesOf`), and
the work of one phase done inside another's calls (`{ phase, count, by }`,
`workWithinOf`: PCA's readers making log1p values where they read them, priced
at `values`' rate on the workers of the phase it is done by, and kept apart
from that phase's own measured time). A contract test runs every program's
examples and fails a phase called that its work does not state or that has no
rate on a transport; a guarded run in one thread fails an unstated exchange.
On handed-over buffers a member times each exchange; a run learns its time a
byte of the buffer by the workers it ran on, and a price counts each stated
exchange at its buffer's bytes: as measured on that many workers, else the
nearest number scaled by the part of the buffer the first member receives,
else `HANDED_EXCHANGE_NS`. On shared memory nothing moves. A chain opened
while the pool's workers are not running waits for them to start, and the
price counts that wait once, as it will be when the chain opens (`startMs`;
`worker-pool.js` `startWaitMs(afterMs)`). A start not begun (a new pool, or
one whose idle workers ended) is the run's to make: all of it. A start of n
workers takes n times what the latest such start took a worker
(`worker-pool.js` `startOf`); on a page that has made none, what the latest
start took a worker on this machine (the measure `workerStartMs`, kept across
visits under the browser and its cores, `cellucid:worker-start:v1`); on a
machine that has measured none, 17.5 ms a worker (`STATED_WORKER_START_MS`).
The pool starts its workers one a frame, so a start is about a frame of a
shown page a worker. A start under way (the pool's own, or a gang's, whose
workers a chain's close ends to give its arena back and starts again in their
place) counts for what is left of it when the chain opens: what such a start
takes, as above, less the time since this one began, less what the run spends before it
opens its chain (`priceChain(steps, {opensAfterMs})`, the part of its
action's own time that comes first, `price.js` `actionMs`). The two go on at
once, so the run waits for the longer, not for both; the same moment of the
same run gets the same price. A remake is priced for after its chain closes
(`priceChain(steps, {ownBytes})`): before, the open chain's memory counted as
taken, and a handed PCA's remake was priced on two workers, at 183 s for a
50 s run.

#### A stream: an input read in blocks while a program runs

A program may read a **stream**: an input delivered in blocks while it runs,
into a few fixed slots of the arena, traversal after traversal (the expression
matrix of a pass, {ref}`compute-record-pass`). The program declares the stream
(`streams: { X: { traversals } }`), its parts (`role: 'stream'`, one of them a
4-element `i32` head `[first major, end major, entries, traversal]`) and the
phases that read it (`stream: 'X'`). Whoever reads the matrix cuts it, not the
program: a run is handed the cut as integers and a plan, which the program's
`shape`, `plan`, `writes` and `weight` read. A stream call's partials are
integer counters, checked at run time in every executor: a float merged once a
block would depend on where the blocks are cut, and the cut follows memory.

A program may also keep **owned state**: a state buffer cut into parts, part
`u` written only by unit `u` of a phase that owns it. On handed-over buffers
such a call posts nothing of the buffer, and its unit `u` may read part `u`.
The parts are read where they live: by a call that owns the buffer, by a fold
through the units that own it (below), or on the first member after the plan
step `['gather', name]`, which posts each member's parts to it for a call that
runs there (`numerics/program.js` `EXCHANGES`, the one exchange; `runsOnFirst`). Nothing
makes the parts visible to every member. On shared memory a gather costs
nothing (every call ends at a barrier).

Handed over, a member holds its own parts of owned state and no others; the
first member holds the buffer whole in a step whose plan gathers it
(`program.js` `gatheredOf`). The parts lie in the arena's tail, beside a pair's
(below), and units index them at `i − c.from[name]`. So nothing but an owning
call may write the buffer, and the guard and the gang refuse any other write
(`owned-write-not-owning`). A pass declares its cells' totals owned by genes,
where a row unit writes them; by cells the grains write them, and they are plain
state. A step on one member lays owned state out as plain state, where space
is free: nothing differs between arenas there. A WebAssembly program keeps no
owned state, for its kernels take whole buffers, and no buffer lies over it.

Blocks reach the gang by one protocol on both transports. The filler (the
reader worker, or `fillStream` from blocks a thread holds) posts each block in
pieces of 1 MiB of whole elements, then its head (`openStreamWriter` →
`target.deliver`), and the page passes each on as it passes a member's message
(transferred, held by nothing):

- **Shared memory.** The first member copies the pieces into the block's slot
  and stores that the block is ready (`control.js` `readyBlock`), which the
  other members wait for in timed waits that look at a stop and go back to their
  messages (*No worker sleeps on*, below). The
  first member, which nothing can tell that a piece came, goes back to its
  messages every `LEND_EVERY_MS` and at every look of the barrier (`Control`
  `receives`).
- **Handed over.** Each member is delivered its own share of the block, the
  entries its units read (below), and holds it outside its arena.

The first member, starting the first call of a fresh block, names which block it
is at, and the release reaches the filler as `free(at − 1)`: it fills a block
only once its slot is free. The last member a block reaches says it landed
(`{ stream, landed }`, through `gang.js` to the target's `landed`; every member
its share, handed over), and the writer counts what it posted and has not landed
(`inFlightBytes`), which the reader's working set counts. A block the gang freed
has landed in every member (each passed every call naming it), so the writer
stops counting it on the release as well as on its landing, whichever word
comes first. It posts a block only while fewer than two are under way
(`STREAM_WINDOW`), however many slots are free: a stream held resident, whose
slots are all free from the start, is posted as one read block after block is,
and the gang never waits for what this holds back, since a block that has landed
makes way for the next whether or not the gang has read it. A pass reads one block ahead (`READ_AHEAD` = 2, `numerics/engine/handoff.js`;
`reader/matrix-pass.js` `streamMatrix`): two blocks are read at once, each into a
block of its own, so the next block's requests go out while this one is decoded,
cut to its pass rows, cut into shares, waits for its slot and is posted. The
pass counts both blocks and what each block's reads keep in its working set, by
the one function the price calls too (`fill-held.js` `passHeldBytes`,
{ref}`compute-record-pass`); a read ahead of a pass that ends early
or fails settles before its store is let go.

`Chain.run` makes the control block before the gang starts, starts each
stream's fill beside the gang, and on every path (done, a plan that ends early,
a failure, a stop) stops a fill still under way and waits for every fill to
settle before it answers or throws. A fill that fails stops the run, and its
error is what the run throws.

**Slots.** A stream is given 2 slots (`STREAM_SLOTS`), or a traversal's blocks
when it has fewer; a slot is the cut's largest block, at most 2^21 entries.
**A stream held resident.** A program that reads its stream on more than one
traversal (PCA: 13 by cells, 23 by genes; gene selection's second read) reads
the matrix once where the memory room holds one traversal for the run, and on
every traversal where it does not; the two give the same bytes. The rule is the
engine's and a program declares nothing: a stream is resident when its slots
hold every block of one traversal (`numerics/program.js` `isResident`, through
`residentSlotsOf`); a stream with no blocks has nothing to hold, so neither
`residentPlan` nor `outputsHeldPlan` asks it for slots. The filler then writes
the first traversal only, a call of a later traversal reads
the block its first traversal left in the same slot (`heldBlockOf`), and each
executor writes the slot head's traversal word before the call's units run.
Handed over, a member keeps its share of every block of a resident stream and
the first member posts no release. The decision is the page's plan
(`kernel-run.js` `planFor` → `residentPlan`): the workers are chosen as before,
then, of the streams the plan of every cell holds where the chain is of a share
of them (the share rule above), each stream a step reads on more than one traversal is given a whole
traversal of slots if the chain, every copy of the stream counted where it is
held (the one copy in the shared arena; every member's shares handed over,
`chain.js` `streamBytes`), still fits the room (the memory model's allowance
less the rest of the working set) **in the same memory kind**; the stream that
saves the most re-read blocks is tried first. The room is the one bound (the
owner's "only when it fits"). Which number of workers it is asked for is a
question of time: see *Fewer workers, where that is sooner*, below. The price
says which way the run goes (`residentBytes`, already in `peakBytes`; each step's `reads`). Nothing
of a held stream reaches the computed store.

**Fewer workers, where that is sooner.** On handed-over buffers each worker holds
an arena of its own, so the most workers that fit often leave no room to hold
what is read again, and fewer would. `roomPlan` starts at the most workers whose
plan fits, and times it by the rates the price uses (`timesOf`). It also times
what the same workers would take with everything held, whatever the room
(`leastMs`): the least time they can take. That is a sketch of a plan, its steps
and their layout alone, so it costs a small part of one: most of a plan's work is
the shares of the streams' blocks, which no time asks for. Where the plan takes
its least time, which is nearly every run, it is the plan. Where it does not,
fewer workers are tried in the order of the least time each can take in the room
their arenas alone leave, a sketch again, and the plan over soonest is kept, the
more workers on a tie. The search ends at the first whose least time is no less
than the soonest plan's: no other can be sooner. So less room never makes a run
sooner, which the contract walks (`compute-run-contract`). A program that states no rate has no
time, and runs on the most workers. The search answers which plan is over
soonest, and nothing else: a run that fits its room is not given fewer workers to
take less memory. Where only whether a run fits is asked, the first plan that
fits answers (`fitOnly`): the most cells a run that does not fit would fit at are
found so (`app/compute/price.js` `smallerOf`), and priced in full once found.

**A value made once a run, in place.** A program whose stream is held resident
may make what every later traversal reads of an entry once, in place over the
block, instead of on every traversal. A phase says so by naming the parts of its
stream's block it overwrites (`overwrites: ['val']`, `numerics/program.js`).
Such a phase does nothing else: each unit declares the entries it writes
(element ranges of the parts, which `layout.js` `unitWrites` turns into bytes of
the call's slot), writes no other buffer, hands back no partial, and has no
`reads`, `weight`, `owns` or `merge`; it may not overwrite the block's head, nor,
where the block is cut into shares, its `ptr` or `minor`. Each entry it writes
is made from that entry alone (its parts, its major and minor, and state the
call does not write), so on shared memory the members make the one block's
entries between them, and handed over every member runs every unit of the call
over the share of the block it holds (`member.js`): a member makes exactly the
entries it holds and holds no other copy. It still posts each peer that it is
through, as after any call, so no member starts a later call (and so frees a
block) before every member has passed this one. The write guard (`inline.js`)
hands such a unit the block in its slot and fails it if it changes any byte of
the block but the entries it declares. A run's shape is told whether it holds
its stream resident: each stream's integers carry `resident` (`isResident`),
from the slots the run is given, never from the cut, and no byte of a result
may follow it (the comparison runs every example both resident and read on
every traversal). PCA's `values` phase makes each block's log1p values in place
once the first traversal's readers of the block have read its counts, and every
later traversal's readers read the value as made, told so by their call
(`readsMade`); the bits are those of the value made where it is read (one
function, `valueOf`), and a cell left out becomes NaN, which a reader skips as
it skips any value that is not finite. A run that reads its stream on every
traversal makes each value where it reads it, as does a run of Pearson
residuals (a float64 value, which `val` cannot hold without doubling every
stream) or of stored values.

**A stream's entries kept.** A program may keep the entries of its stream in a
form of its own while its first traversal goes by, and read them there from
then on (`numerics/program.js` `keptOf`, `engine/keep.js`; PCA by genes,
{ref}`compute-record-prepare`). It says how many bytes they take at the most and
about how many it expects. The plan gives room for the most, or what is left of
the memory where that is less, before a pass is held packed or a stream resident
(`kernel-run.js` `keptPlan`): kept, nothing is unpacked, posted or waited for
again. The plan steps past the blocks kept (`['kept', stream, blocks]`), the
reader is told and reads them no more, and what found no room is read on every
traversal. No byte of a result follows any of it: the comparison runs every
example with room for all, for a part and for none.

The room is for the most and not for what is expected because a guess that falls
short by a tenth costs a tenth of the matrix read again on each of 22 traversals,
and because a buffer that is made and not written takes no memory: 2 GiB made
zeroed and left alone added 0 to 36 MB to the page in Chromium, WebKit and Firefox
(Linux, both kinds of buffer).

**Kernels on a memory outside the arena.** A WebAssembly program runs with its
whole arena in the kernels' memory, so it can neither own state nor read a
stream, and an arena past 4 GiB needs 64-bit memory. A program that says
`tileKernels` runs on JavaScript's buffers as any other and calls the kernels on
a small memory outside its arena: its scratch declared `forKernels` lies there,
and a unit copies a tile of its rows in and out. On shared memory the gang has
one, a slot a member, which the first member makes with the arena
(`engine/layout.js` `Layout.kernels`, `engine/scratch.js` `kernelScratchIn`).
Handed over, each worker holds one of its own for its life (`kernelScratchHere`),
a shared memory because the module imports one, though nothing shares it.

**Every core during a pass.** A step that reads a stream runs on the same gang
as any other step (every worker the pool, the frames and the memory allow), and
the reader decodes the pass's chunks (Zarr's and HDF5's alike) on every decode
worker it runs, as `background` tasks behind the page's own reads. Together they
may ask for more threads than the machine has cores. Taking the cores apart (a
budget `W + D ≤ cores − 2` with a decode lease) was built again and measured on
Suo's Prepare: it cost 3 to 14 % on the pass steps and left the handed PCA's
page waits as they were, which were the system's memory compressor
({ref}`compute-record-frames`).

#### Each member holds its share of a stream (handed-over buffers)

A phase that reads a stream says what each of its units reads of a block
(`reads`: whole majors, or of every major the entries whose minor is in a
range; `numerics/pass/stream.js` has the four kinds a pass program has: a
grain's rows, a run of genes, a gene unit, a row unit). A member on
handed-over buffers runs the units `share.js` `unitRunsOf` gives it, the one
assignment every member and the filler compute, so before a block is read it
is known what each member's units will read: its **share** of the block, the
union over the phases that read the stream (`streamSharesOf`), of those the run
calls: a phase whose work states no calls for the run's shape and parameters
(`workOf`: `calls: 0`, or no entry) reads nothing (`streamReadersOf`;
`SharesMade` keeps its cuts by those readers). The filler cuts
each block into the members' shares (`cutShare`: every major of the block
kept, each with the entries of it the share holds, ascending by minor as in the
block) and posts each to its member alone, through the page. A member holds
each share outside its arena, in arrays the size of the share, gives a slot's
arrays back when its next block's first piece comes and all of them when the
run ends, and refuses a unit whose read it was not delivered (a read or a
weight that follows anything but the block fails there, not silently). A stream
whose phases say nothing of their reads goes whole to every member. The write
guard of `runInline` hands each unit only what it says it reads, so a unit that
reads more gives other bytes in the comparison of every example.

A block of whole rows (one part beside the head: an output stream such as
Palantir's `D`, a row a waypoint and an element a cell) is cut the same way:
its rows are its majors and a row's elements its minors, so a unit that reads a
range of every row's elements (`into.minors`) is delivered, of every row, the
elements from the first its member's units read to the last (`cutShare`,
`pointAtShare`), and finds element `i` of row `r` at
`(r − head[0]) · c.row.D + i − c.from.D`. No phase overwrites such a block. Before,
such a stream went whole to every member and every member held it whole, so the
planner cut the gang by memory: Palantir's order and fates ran on 13 handed-over
workers in Chromium (6 in Firefox) where shared memory ran 88.

The plan counts a stream's shares apart from the arenas (`chain.js`
`streamBytes`, `share.js` `shareHeldBytes`): of one way the phases split a
block among the members, an entry is in as many shares as members cover one
point of its majors plus one of its minors (1 for a pass program's phases), so
the gang holds at most `copies` (2 for a pass program) times a block's entries,
and each member its `ptr` and head. Members drift: member 0 frees block `c − 1`
once it starts block `c`, the slowest member holds blocks `c − slots … c − 1`
and the fastest up to `c + slots − 1`, so where the slots take block after block
the gang holds parts of `2 × slots` blocks; the count is that bound, capped at
every member holding its blocks whole (unchanged for a stream held resident). A
member makes a slot's head with that slot's first block. What is on its way to
those slots is counted apart, where the stream is filled (`postedBytes`: two
blocks' shares at most), and a plan is judged with it ({doc}`11_run_queue_and_price`).

#### What a phase uses, said by the phase

Every phase of every kernel program makes two declarations
(`numerics/program.js`), and neither has a default:

- `scratch`: the scratch buffers its units use, by name (an empty list where
  they use none). A unit is handed those and no other; a name that is no
  scratch buffer is refused, and so is a scratch buffer no phase names. The
  write guard refuses a unit that touches a scratch buffer its phase does not
  name.
- `sends(S, bytes)`: the most bytes one call's units write that cross to other
  workers where no memory is shared, from the call's `writes` of state,
  outputs and consumed inputs. It leaves out an owned buffer's parts in a call
  that owns it, which stay with their writer, and the outputs of a phase whose
  calls run on the first member (said of the phase, `first: true`), and is 0
  for a phase whose units write scattered elements (`writes: 'scattered'`) and
  for one that overwrites its block.

Which members can run a unit of a phase is known before the run
(`numerics/engine/scratch.js`): on shared memory a call of `U` units is taken by
the first `min(U, members)` members, so a one-unit phase (a decomposition, an
eigen problem) runs on member 0 in every call; on handed-over buffers a
scattered call and one of a phase that says `first` run on member 0, a call that
overwrites its block on every member, a weighed phase anywhere, any other phase on the same members in every
call. A member makes a JavaScript program's scratch buffer only when it runs a
unit of a phase that names it, and gives it back when the run ends; a
WebAssembly program's scratch lies in the arena, on shared memory only in the
slots of the members that can use it. The plan counts each scratch buffer on
the members that can make it (`scratchHeldBytes`). Every executor holds each
call to what its phase says: in one thread a call's declared writes are summed
and checked on every call; handed over, member 0 sees every byte a call sends
and checks it.

**What a chain counts.** What a step holds beside the arenas is given back when
the step ends: its streams' shares, its scratch, the pieces its calls send, the
pieces of its inputs as they are fed, and the arrays its executors hold for its
calls. So a chain's peak is its arenas plus the largest of its steps' own, not
the sum of each part's largest over all steps. The pieces under way on
handed-over buffers (`chain.js` `meshBytesOf`): a member makes its pieces of a
call once it has every peer's partials of the call before, so two calls in a
row are under way at once, with the parts a run of gathers between them moves;
the plan counts two calls of the phase that sends the most (a phase its work
calls once at most cannot follow itself: one call of it, beside the next
largest), nothing of a buffer held by rows, and every buffer
the work states a gather of, once. A run of exchanges of owned state names a
buffer once (`startPlan` refuses a second). The pieces a member is fed (`feedBytesOf`): of each input fed over a
port, as many pieces as the receiver lets be under way, and handed over the
pieces between members: member 0's down the gang, of an input fed or linked,
and each sender's of windows held by rows, at most `PASSED_WINDOW` pieces of
`PASSED_PIECE_BYTES` a sender (every member where windows are exchanged), and
never more than the inputs. What members hold by rows (`StepPlan.heldBytes`,
below). The arrays a member holds
for its calls (`callBytesOf`). An arena that is a WebAssembly memory holds whole
pages, so it is counted in whole pages.

#### A phase makes no array

No phase of any kernel program makes anything a run: not an array, a view, an
object, a string or a closure, in its units, its merge, its declarations
(`units`, `weight`, `writes`, `reads`, `tile`, `sends`) or what they call. A
unit reads its ranges as numbers, tells its declarations to the sink it is
handed, works in a scratch buffer its phase names, sized from the shape, copies
element by element, and runs a long piece of work in steps (a unit makes
nothing, below); a solver works in its caller's work (`householderQr`,
`symmetricEigen`, `loessFit`); what a phase hands on is in a state or output
buffer. An array a unit makes is garbage on the worker that ran it, uncounted, until
that worker's collector comes to it, which an idle worker may put off for
minutes. Nor does an executor make one a call (`engine/inline.js`
`CallBuffers`, `engine/share.js` `UnitRuns`, `engine/member.js` `Mesh`): a
unit's partial, the call's answer, every unit's partials and the weights and
bounds of a handed call's unit runs are held for the run, sized for the
program's largest phase, and each call is handed views of them; a member's
peers' partials are written where their units are as they come, into one of two
arrays by the call's parity (a peer is never more than one step ahead).
Everything a member makes for a run (these, its scratch, its streams' shares
and their cut) is given back when the run ends, but its arena. A call's answer
is the plan's until its next call. `tests/numerics-programs-sweep.test.mjs`
watches every phase of every program, and of the compared toys, under every cut
of every example (`tests/helpers/arrays-made.mjs` `madeWhile`: a typed array, a
buffer, a view, the iterators destructuring, spreading and `for … of` take, and
what the arrays' own methods make), and `tests/numerics-programs.test.mjs` holds that an executor makes no more
arrays for 40 rounds than for 4;
`numerics-held-memory-contract` holds that each member, when its run answers,
holds no buffer it made for the run but its arena.

#### The gang's garbage

A gang's member makes nothing for each unit it runs, and a unit's body makes
nothing (the engine README's ninth rule). What an engine lets a thread hold of
its garbage before it collects any is the engine's: JavaScriptCore sizes it from
what the thread's heap holds and counts every `ArrayBuffer` and
`SharedArrayBuffer` its objects reference at full size, so a member that holds
its arena collects nothing for a run; V8 and SpiderMonkey collect a young
generation of a few MB. A model that counted the garbage would need one engine's
rule, so a member makes none, and holds what the plan counts in every engine:

- A unit is awaited only when it lent its worker to its messages (`member.js`
  `runUnit` answers at once, a promise only then); the barrier and the wait for
  a stream's block answer at once unless the worker went back to its messages (`control.js`
  `arrive`, `awaitBlock`), and their views of the partials are made once a
  phase; a call's scratch views are taken without a closure each call;
  `numerics/program.js` `unitReadOf` checks a unit's read without copying it.
- On handed-over buffers what the units of a call write is gathered in two lists
  the member keeps for its run (`layout.js` `unitWritesInto`, `RangeList`,
  `WrittenRanges`), which join their ranges in place and, full, send what they
  hold on before the call is through (`Mesh` `sendRound`, `sendKept`), so a list
  never holds more than its 16 ranges. A piece sent early is written by its
  peers as any ring piece is (the units of a call read nothing another unit of
  it writes), and the call's partials come round the ring after it, so no peer
  goes on before it has written it. The plan counts the two lists
  (`chain.js` `callBytesOf`, 512 bytes a member handed over), and a member
  reports them in what it held for its calls.
- A fold's tile is its message, and a fold's unit reads its ranges as numbers
  (the fold, below).

What a member still keeps is the platform's part of each message it receives
(its event and its data, about 1 KB in Node), since it collects nothing while
it holds its arena; the groups of a fold that flows on and the two-message
exchange of a call that sends nothing keep those messages few (below). The
scale spec reads the browser's footprint once its allocators have given back
what a run let go (`settledFootprint`: read again until a reading is no lower
than the one before), before PCA and after it, and keeps the reading at once
beside it (`afterPcaAtOnce`): WebKit's allocator keeps the pages of a freed
arena for about half a second before it returns them, and reuses them
meanwhile, and no page-side signal says when the memory goes (the workers' Web
Locks are granted 1 to 3 ms after `terminate()`), so the model counts the chain
until its workers are ended and the spec reads the footprint once it stops
falling. `numerics-held-memory-contract` holds a member to making nothing a unit
(below, Measurements), and `numerics-engine-contract` holds what a fold call
passes: its tiles down the gang and its finished tiles round it, and no other
message.

#### A unit makes nothing

No unit of any kernel program, no declaration of a phase and no helper either
calls makes an array, a view, an object, a string or a closure on a run: a
gang's member holds its arena, one engine (JavaScriptCore) then collects
nothing its thread makes for the whole run (the gang's garbage, above), and a
unit runs thousands to millions of times a run. Rule 9 of the engine README
says it, with that reason, and names this page.

- **Ranges are numbers.** Every range helper answers two numbers, its first
  and past its last: `numerics/pass/grain.js` `grainFirst`/`grainEnd`,
  `groupFirst`/`groupEnd`, `geneRunFirst`/`geneRunEnd`,
  `rowUnitFirst`/`rowUnitEnd`; `numerics/pass/stream.js`
  `geneUnitsOf`/`geneUnitFirst`/`geneUnitEnd`, `blockFirstRow`/`blockEndRow`;
  and each program's own (PCA's `runFirst`, neighbor-weights' `rangeFirst`,
  neighbor-exact's `unitRowFirst`/`unitRowEnd`, …). No range helper answers an
  array.
- **Declarations are told to a sink.** `writes(S, a, u, P, into)` tells each
  range (`into.write(buffer, from, to)`), `reads(S, a, u, P, into)` its one read
  (`into.majors(from, to)` or `into.minors(from, to)`), `tile(S, a, t, P,
  into)` its range (`into.tile(from, to)`), and each answers nothing. The sinks
  are kept by the executor for its run: `layout.js` `WrittenRanges` (which
  checks each range against the buffers and gathers it as bytes of the arena as
  it is told), `numerics/program.js` `UnitRead` and `FoldTile` (`FoldTiles`
  keeps one). An answer of any value, a range answered as an array among them,
  is refused, naming the unit, in every executor.
- **A long unit runs in steps.** A unit answers `AGAIN` (`numerics/program.js`)
  to be run again with `c.step` one more (`unitStep`; `member.js` `stepUnit`);
  between two steps its worker reaches its checkpoint. A step is a call and
  makes nothing, where a generator made its object and an iterator result at
  each checkpoint (about 33,000 a neighbor search on Suo). The long units step:
  neighbor-search's `orderTop`, `trees`, `init`, `reverse`, `join` and
  `recall`, neighbor-exact's `search`, neighbor-weights' `inCount` and `inFill`,
  hvg-pass's `fit`, and leiden's `iterate`, which keeps where it stands (its
  level, stage, draws and counts) in a scratch `progress` of 12 numbers. A
  generator `run` is refused when the program is defined.
- **The helpers work in their caller's arrays.** `linalg/householder-qr.js` and
  `linalg/sym-eigen.js` work in one flat work and answer where they left their
  result (`householderQrQAt`, `householderQrRAt`, `symmetricEigenValuesAt`).
  `loess.js` `loessFit` takes the points at an offset of its arrays, its span
  and degree as numbers, and lays the small solve's parts (c, V, σ, the norms
  and the order of the singular values) in its work. `order-stats.js` has
  `sortInPlace` (a range of values in `TypedArray.prototype.sort`'s order: NaN
  last, −0 before +0; the whole array goes to the engine's sort) and
  `orderByKey` (positions by a key, NaN last, ties by a second array and then by
  position, so several keys sort as passes, the last first); `rankDescending`
  is one of it. Each is an introsort (median of three, Hoare's partition,
  heapsort past `2·log2(n)`, insertion below 16) that makes nothing.
- **The programs.** PCA's Pearson census of distinct totals sorts in place and
  lays each group's cells by a counting sort (no comparator closure);
  hvg-pass's `distinct` sorts each slot's run in place; seurat_v3's order is
  `orderByKey`; hvg-select's order by the flavour's keys is passes of
  `orderByKey` over its key table (no comparator, no key objects); QC's `place`
  writes each family's numbers and, by cells, each share straight to its
  output, an output at a time (its view taken once a call by a name made once a
  thread); by genes, where a row's shares come at once from its heap, a run of
  1,024 rows' shares waits in a scratch `placed`; latent-columns, neighbor-exact
  and neighbor-search copy element by element; neighbor-search's top levels lie
  in a scratch `top` (no node objects); leiden's stream is a counter of draws of
  one key (`rng.js` `makeStream`'s stream, the same draws); a call's arguments
  are read by index.
- **The inline executor too.** `runInline` keeps its sinks for the run;
  unguarded, its lists count and empty rather than grow, as a member sends
  theirs on.

`tests/numerics-programs-sweep.test.mjs` runs every unit, declaration and
helper of every program and toy under every cut inside
`tests/helpers/arrays-made.mjs` `madeWhile`, which counts what a script can see
made: typed arrays and buffers, views, the iterators that destructuring,
spreading and `for … of` take, and arrays' own makers. It fails on the programs
as they were before this rule (their destructured ranges) and passes on every
program now.

#### A fold: a sum over owned parts where they live

A phase may fold into a state buffer (`numerics/program.js` `Fold`, every
executor): each tile of it is one sum through the phase's units in unit order,
unit `u` adding to what units `0 … u − 1` left. In one thread each tile's units
run in order; on shared memory a worker takes a tile and runs every unit over
it; on handed-over buffers each member takes a tile from the member before it,
adds its own units' rows and passes it on in the same buffer, and the last
member sends the finished tiles round. PCA's second traversal (`genes`, Z_g =
Σ x·Ỹ in ascending pass row a gene) and Pearson's group sums (`groupFold`) fold
through the row units that own Ỹ, each over its own rows, so the order of every
sum is the order it had and no member needs Ỹ whole: no member reads another's
rows of Ỹ, a member holds its own rows of it, and only member 0 receives the
rest, once, for the scores. After the fold no program made a `share` (a step
that posted every member's parts to every peer), so the step went: owned state
is read by a call that owns it, by a fold, or on member 0 after a gather.

On handed-over buffers a tile is its message and nothing more: an array of the
folded buffer's type, copied to and from the arena element by element, with no
range arrays, views or promise made for it unless a member waits for it
(`member.js` `foldHanded`, `Mesh` `groupOf`; `numerics/program.js` `foldTileOf` answers
the program's checked range). The last member gathers the finished tiles in the
range list it keeps for the run, and only it posts at a fold call's end: its
finished tiles come round once every member has passed every tile, so they say
every member is through (`foldWaitsFor`). Fold calls one after another into the
same buffer whose tiles lie apart (`layout.js` `FoldTiles` `apartFrom`: PCA's
`genes`, block after block of a traversal) **flow on**: a member starts the next
call once it has passed its part of this one, and collects this one's finished
tiles only before the call after the next. A fold answers the plan nothing, so
the member steps the plan before the fold runs and knows whether the next call
flows on; where such a call reads a fresh block of a stream, the last member
says the blocks before it are free (it finished the fold after every other
member had passed its part), elsewhere member 0 does. In a run of calls that
flow on, member 0 cuts each call's tiles into `4 × (members − 1)` groups
(`member.js` `FOLD_GROUPS_A_MEMBER`, `groupTilesOf`), and each member passes on
each group as it was passed it, one message a hop: the last member starts a
quarter of a call after the first, a wait the calls before and after fill. A
fold call alone still passes a tile a message, since its every hop holds the
call up. A member holds two calls' tiles (`FoldTiles`, three integers a tile of
the program's largest fold call), which `chain.js` `callBytesOf` counts. A fold's
unit makes nothing: PCA's `genes` and Pearson's `groupFold` read their unit's
rows and their tile's genes as numbers (`numerics/pass/grain.js` `rowUnitFirst`,
`rowUnitEnd`; `numerics/pass/stream.js` `geneUnitFirst`, `geneUnitEnd`; the program's
own `runFirst`), not by destructuring a pair a helper answers, since a fold's
unit runs once a tile (about two million times in a handed PCA on Suo).

**A call that sends nothing is two messages a peer.** A call of a phase that
sends nothing on handed-over buffers (owned state written where it lives, a
block overwritten in place, a scattered call) has each member post its
partials to member 0, which merges them (the same `mergeParts` over the same
partials in unit order) and answers each peer (`Mesh` `answer`): `2 (m − 1)`
messages a call instead of `m (m − 1)`. A member that wrote bytes in such a call
is refused, as `requireSent` refuses one that sends more than its phase says.

**A latent made in the run, read where it lies.** A neighbor search permutes
its latent's rows in place (its input is `consumed`), so a later step that reads
the same latent (UMAP's start, linked two plans back to PCA's scores) cannot be
linked to it. A kernel's `chain(resolved, shape, fed)` is told which inputs a
step of the run makes and with how many columns (`fed`, from the maker's
`widths`); neighbors read a fed latent through `numerics/programs/latent-columns.js`
(the first `d` columns of each row, copied; no float changes), which also gives
the search rows of its own width when `n_pcs` is below PCA's. UMAP reads a copy
only where its start takes fewer columns than were made. The copy holds `4nd`
bytes, in the chain's layout and so in the price.

A new rate: `passEntryNs` (`utils/machine.js`), what the filling thread spends
on an entry, measured by `Chain.run` from each fill's reader time.

#### A pair: two snapshots, one held whole a member (handed-over buffers)

A program that writes two state buffers in turn, each call that writes one
reading the other at any cell (label spreading's two snapshots of F), declares
them a pair (`numerics/program.js` `pairOf`: `pair: { with, part }` on each, the
same type and length, part `u` the elements `[u · part, (u + 1) · part)`). A call
writes one of the pair at most, unit `u` part `u` of it only, by a phase of a
unit a part and no weight, so unit `u` runs on the same member in every call that
writes either; the guard and the gang refuse any other range (`layout.js`
`WrittenRanges.requirePart`).

On handed-over buffers each member holds the one written last whole and only its
own parts of the other. The layout puts the pair's second buffer past every other
buffer its step holds (the arena's tail, `chainLayout`; owned state lies there
too; a step on one member has no tail), so the members' arenas differ by their tails alone (`layout.arenas`) and
every other buffer lies at the same bytes in each. A call that writes one is
handed this member's parts of it to write and the other whole (`member.js`
`TailHeld`); once its units are through,
the parts are copied into the whole buffer, which no unit needs any more, and
from then on the whole buffer is the one written. A peer's piece that comes
before then waits at the member, unwritten and not passed on, with every piece
of the ring after it, in the order they came (`Mesh.passed`): no piece is written
into the whole buffer before this member's units have read it, and the ring keeps
its order. Each piece lies at one member at a time, so no more are under way than
without a pair. Units index a pair's buffer at `i − c.from[name]` (0 where a
buffer is whole: one thread, shared memory, the one written last).

On shared memory and in one thread both lie whole among the other buffers. Guarded
in one thread, what a handed member does not hold is poisoned (`inline.js`), so a
program that reads it gives other bytes there and the comparison fails
(`toy-pair-late`). The plan counts each member's own arena (`chain.js`
`heldBytes`: the sum of `layout.arenas`, in pages where a memory), which the price
and the memory model read.

#### Held by rows: a graph's entries, each member its own rows' (handed-over buffers)

A program that reads, or writes, a graph's entries (its columns, its weights)
only at the rows each unit is about declares them held by rows
(`numerics/program.js` `heldOf`: `held: { entries: 'indptr' }` on an input or an
output, the row pointers a buffer held whole). Every phase that touches them says
its units' rows (`rows: (S, u) => [from, to)`) and has no weight, writes no
scattered elements and folds nothing, so each member's rows are known before the
run (`engine/held.js` `heldRowsOf`: the hull of its units' rows; two members' rows
never overlap). A unit indexes the entries at `e − c.from.indices`.

For a step on more than one member the plan decides what is held by rows
(`heldOfChain`), by where the entries come from:

| The buffer | How a member gets its rows |
| --- | --- |
| An input fed over a port | Member 0 takes it whole outside its arena (a graph's entries come before its last row pointer), then sends each member the entries of its rows and gives the whole back |
| An input linked to an output whole in member 0's arena | Member 0 sends each member its rows from there |
| An output that exactly one later step reads, on as many members, by rows of the pointers its writer made, each member's rows being the ones it wrote, and the run's caller does not read (kept) | It has them: its window is the one it wrote, and nothing crosses |
| Such an output whose reader cuts the rows apart from its writer (exchanged) | Each member keeps the hull of what its units wrote; as the reader starts, the members send each other what each wrote of the others' rows |
| An output no later step reads | The first member holds it whole, in its arena's tail. Every other holds the hull of what its units write to the end of the step, since a later call may read it or write in it again, and sends the first what each call wrote |

Eight programs declare it: `label-spreading` and `tsne-layout` read their graph so
(`programs/graph-input.js` `graphByRows`), `ordered-graph` writes its output so,
`neighbor-weights` and `neighbor-graph-weights` write the graph they make so and the second
reads the stored neighbors so, `tissue-neighbors` writes its graph so where it is counted
first, and `cell-rows` writes the cells' rows that `nmf` reads, both by one cut
(`cell-rows.js` `cellRunsOf`). A graph any unit reads
anywhere (`graph-order`, `ordered-graph`'s input, `kept-share`, and every other
program's) stays whole in every arena. The windows lie outside the
arenas, and the plan counts them beside them (`held.js` `heldBytesOf`: a fed input
twice, member 0's whole and the windows; a linked, kept or exchanged one once; an
output's windows from the step that writes it to the step that reads it, that one
too where the rows are exchanged, so they are held twice in it). On
shared memory and in one thread the graph lies whole in the arena. Guarded in one
thread, each unit is handed its own rows' entries alone, so a program that
indexes from entry 0 fails the comparison (`toy-graph-sum-whole`).

**What only the first member needs.** Handed over, only the first member hands a result out, so
no other holds one it need not write in place. An output written by rows and read by no later
step is collected (the table above). Where the rows of a result are made apart from where they
are put (the lists of the tree's order against the graph's rows), the lists are owned state,
gathered, and put by a phase that says `first: true`: its calls run whole on the first member,
which is cheaper than sending every list to every member, and on shared memory every member
takes its units. An output only such calls write says `first: true` too and lies on the first
member alone; the guard and the gang refuse another call's write (`first-output-write`). The
chain says which outputs its caller reads (`StepRequest.wanted`, of `app/compute/chain.js`
`outputsWanted`), so one that a later step reads by rows as well stays whole.

**A member's arena is as long as the steps it runs in** (`chainLayout`): a step one member runs
makes no other's longer. A chain is laid out twice, its buffers in the order they are declared
and those a later step reads first, so lowest, and the shorter is taken: what outlives its step
then lies under what the step alone needs, and a member of the next step holds no more than that
step's top.

**Pieces between members are counted, and no more are under way than counted.**
Member 0 sends an input down the gang (fed, or linked to an earlier step's
output), and each sender a window of a buffer held by rows, with no more than
`PASSED_WINDOW` (4) pieces of at most `PASSED_PIECE_BYTES` (1 MiB) under way: the
member a piece ends at says it has it (`member.js` `Credit`).

#### The kernels' warm-up

V8 runs a WebAssembly function first in code it compiles at once (Liftoff), and compiles it again, optimised
(TurboFan), once it has run a number of its instructions; a call runs to its end in the code it started in. A gang's
first long calls ran in the first code, the more slowly the more members ran them: in Chromium on shared memory, a
neighbor search's first unit of recall took 1.1 to 1.5 s on 34 workers against 12 ms for the next, and a page's first
search of 200,000 cells 3.3 s against 0.7 s for the next (Measurements). So the last member of a gang of two or more,
the first time its worker meets the kernels' module for a memory width, instantiates it a second time on its arena and
runs, in 256 KiB the layout keeps for it past the chain's buffers (`engine/layout.js` `WARM_BYTES`, `Layout.warm`),
each C file's warm-up, `warm_neighbors` and `warm_paths` (`scripts/wasm-numerics/`, `member.js` `warmKernels`):
every kernel on a problem of its own (256 cells of 16 dimensions and 64 queries past them; a ring of 256 vertices),
four rounds, a kernel whose loops do little a call called more often. V8 has then optimised every kernel whose time
is in its loops, and every instance of the module, every member's, runs that code. Each export is compiled
`noinline`, so the warm-up calls the kernel a run calls. The warm-up takes about 7 ms in Node, in a worker, never on
the page; on shared memory the last member runs it while it waits for the first to be fed. Firefox and WebKit run it
too, and are no slower. A warm-up that an engine stops ends no run: it is said on the console, and the run goes on with
the kernels as they are. A browser test whose pages said so fails (`tests/browser/helpers/what-pages-said.mjs`
`expectNoFailedWarmUp`).

(compute-record-no-worker-sleeps-on)=
#### No worker sleeps on

On shared memory a member waits in two places: at the barrier of a call, and for a stream's block (`control.js`
`arrive`, `awaitBlock`). Two rules hold there, in every engine:

- **A member sleeps at most `WAIT_MS` (20 ms) and then goes back to its messages for one task,** whether its worker is
  lent or not, before it sleeps again. A wait that ends sooner makes nothing and awaits nothing.
- **No member makes a WebAssembly memory while others may wait for it.** The first member makes the gang's memories,
  the arena and the one for its kernels' scratch, before it posts either (`member.js` `homeOf`), and the warm-up runs in
  the arena. A chain has two memories at the most, whatever its gang.

They are there for WebKit, where a gang could stop for ever. JavaScriptCore collects garbage beside a thread's program,
and marks with one pool of helper threads (up to seven) for every heap of the process, so for every worker of a page. A
worker that falls asleep in `Atomics.wait` with a collection under way holds it where it is until it is back at its
messages, and the helpers that mark for it stay with it. WebAssembly memories bring both sides of that about. The
fourth to the eighth a process holds each start a whole collection beside the program of the worker that made it. Past
eight, a worker collects its garbage before it gets its memory, and waits for that; where a collection of its own is
under way beside its program, that one waits for helpers to mark, and none comes. When the others sleep until that
worker arrives, none of them ever moves. A gang of eight held ten memories: its arena, one a member for its kernels, and
the warm-up's, which the last member made while the others were at the barrier.

Either rule alone ends that wait. The first holds whatever makes a worker collect while others sleep, also what is no
part of the gang (a decoder's memory while the gang waits for its block, another task a member is lent to); the second
leaves no cause for it inside a gang, and spares WebKit the whole collection it does for each memory past its eighth.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | Shared memory is a transport, not a second algorithm | The kernels are deterministic, partitioned work, so a result never depends on threads; where memory cannot be shared the same kernels run on handed-over buffers | Two implementations of a kernel |
| 2026-11-12 | Memory is shared where the page is isolated | Prototypes at 561,947 cells: the neighbor search is 2 to 4 times faster and holds 0.7 to 1.6 GB against 4.0 to 6.8 GB on 8 workers (copied, the workers sent each other 7.5 to 14.6 GB of rows a run); UMAP is 1.4 to 1.9 times faster (one shared copy of the positions stays in the processor's cache, eight private copies do not) and about 500 MB lighter; Leiden's ladder about 600 MB lighter at the same speed | Handed-over buffers everywhere |
| 2026-11-15 | A unit declares what it writes, and a guard holds it to that | On handed-over buffers a member must post exactly the bytes it wrote; a unit that wrote elsewhere would give a result that depends on the transport. The one-thread executor runs every example under a write guard | A program trusted to write only its own |
| 2026-11-15 | One arena a chain, laid out before the first step | Steps that allocated their own buffers left the finished ones to the collector: WebKit grew from 2.8 to 6.3 GB over four steps at 5 million cells in a prototype | A step that relies on the collector |
| 2026-11-15 | A price is the plan the run follows | The workers, the bytes and the layout are computed once, by the same function, so what was said before Run is what runs | A price worked out beside the run |
| 2026-11-25 | An output is handed out while the arena holds it unchanged (`heldUntil`, from the layout's lifetimes), not while the starting step links it | The rule before was too strict and too loose: it dropped an output a later step reads whenever a step between did not link it, though the layout keeps its bytes (Palantir's chain hung in Node and in a page), and it kept handing out an output the starting step overwrites (a read of the first search's distances after the step that consumes them returned 2,916 of 3,000 values changed, with no error). The lifetime the layout computes is the one true answer | The links of the starting step |
| 2026-11-25 | A sender that stops says why on its port (`{gone, kind}`) before the port closes; only `sendArray` (the engine's outputs, the page's fills) says it | A reader of a dropped output waited for ever: the sender closed its port, and the wire has no word for it. The sender that stops is the one thread that knows, and the port closes only once the receiver answers, so the word is not lost with a port in transit. A filler's failure is said through its call, which stops the read by its signal | A signal on the page's side as the only word (the member that drops it knows first, whichever thread reads); `gone` from every filler that fails (two threads saying one failure in an order neither keeps would make the error the page reports flaky) |
| 2026-11-25 | A read whose sender's worker is ended fails with it: each receiving port holds its sender's life (`holdSender`); the pool's restart of a gang is woken when the pool fails or ends (`_close`, `holdGang`'s `lost`) | No message comes from an ended worker, and a pool that failed meanwhile never answered a restart, so the stopped run and its chain's close hung | A timeout |
| 2026-11-15 | Links are given when the chain is opened; a fill is `(target, signal)` | The layout needs the links. A fill's signal aborts when the run stops or fails: without it a stopped run left a sender waiting for ever | Links named at each run; a fill with no end |
| 2026-11-15 | A member goes back to its worker's tasks between units | An analysis sent to every worker during a search came back in 5 to 53 ms in every engine on both transports | A second pool for kernels, each sized for the whole machine |
| 2026-11-15 | A port is closed only after its end was answered | Firefox loses a message posted on a port closed before it is joined to its other end: an empty input's end, sent and closed in one task, never arrived (the one hang of the first browser run). Ports in use are also held from module-level sets, so no engine collects one whose only holder is its own handler | A sender that closes after its last piece |
| 2026-11-15 | A chain on handed-over buffers is closed by ending its workers (on both transports since 2026-11-18, below) | It is the one sure way to give their arenas back; it costs 60 to 240 ms | A release message that leaves the memory to each worker's collector |
| 2026-11-15 | A held worker is never replaced or retired; a cancelled task on one comes back at the next checkpoint | On a page that shares no memory it holds its part of the run | The pool's idle rule applied to a member |
| 2026-11-15 | The worker count follows the page's frames, by the frame budget over the longest wait for a frame (replaced on 2026-12-20: by the typical second of a run, in halves, each change a trial, {ref}`compute-record-frames`) | Frames grew about as the workers did (Firefox on handed-over buffers over ports: 142 to 175 ms at 6 workers, 92 at 5, 108 to 117 at 4, 33 to 43 at 2 or 3). Lowering by one worker a chain from the pool's size did nothing while the search's own cap of 6 was under it, and needed four chains to settle | A worker count by engine name; one worker fewer a chain |
| 2026-11-15 | A raise that the next chain takes back doubles the wait before the next raise | A machine that holds only so many workers is asked for more ever more rarely | A probe every other chain for ever |
| 2026-11-15 | Rates are stated by a program until a machine has run it, for each transport (`rates: {shared, handed}`, `numerics/program.js` `TRANSPORTS`; one code path reads them, `kernel-run.js` `stepTime`), as the middle of the three engines (what a stated rate is: the row of 2026-11-19 below) | A first run needs a price. The first build stated one number a phase, the slowest engine's shared-memory figure: it priced a first UMAP step on shared memory at 2.1 to 2.7 times its time (70.7 s said, 26.4 to 33.3 s taken in Chromium and WebKit) and neighbors on handed-over buffers at about half. A single UMAP price within a factor of 2 of every record would have to lie between 41.8 and 52.8 s, with no margin at either end, so each transport has its own. Restated from 32 records, every first price is 0.59 to 1.44 of the time taken ({ref}`compute-record-run`). The machine's own rates replace them from its first run | No price before the first run; one number for both transports; the slowest engine's shared figure for both |
| 2026-11-15 | Measured rates are kept by worker count | The frame rule changes the workers between runs, and a phase does not scale linearly on every transport. Kept as worker-time and divided by the next count, a UMAP after a run that lowered the gang from 8 to 3 was priced at 8/3 of what was measured (176.5 s said in Firefox, 115.5 s in WebKit, against steps of 83.6 s and 55.6 s on 8 workers). A count that never ran now says it is an estimate | One rate a phase as worker-time; a scaling curve stated in code (a number of one machine and transport) |
| 2026-11-15 | On handed-over buffers a gang's bytes go through the page, in every engine | Firefox routes a message between two workers of one page through its parent process, on the thread that also sends the page its frame ticks: over ports six workers exchanging 5.6 GB took 2,733 to 2,882 ms with frames of 100 to 116 ms; passed on by the page 788 to 856 ms with frames of 18 to 36 ms. Chromium and WebKit are equal or faster by the page ({ref}`compute-record-frames`). One path for all engines | Ports between members; a path by engine; a hub worker with the members as its children (the pool's workers are the page's) |
| 2026-11-15 | No measurement of the page's memory is taken while a computation's shared memory lives | The browser counts a shared buffer once in every thread that holds it: it reported 5 to 9 GB for searches that held 0.7 to 1.6 GB on 8 workers, and the excess would trim every cache | Sampling during a shared run |
| 2026-11-15 | No buffer size is assumed | The largest `ArrayBuffer` an engine grants has changed between builds ({doc}`../27_decisions_memory_model`); the engine is asked, and an array it refuses is made in a WebAssembly memory, a 64-bit one past 2^32 bytes | A constant for an engine's largest buffer |
| 2026-11-15 | Nothing is refused for its size | A price names a `limit` (the memory the page may use; a 64-bit memory the browser lacks) and the run stays the person's to start; an allocation the engine refuses is the limit | A cap on cells |
| 2026-11-16 | A program may declare a streamed input, delivered in blocks during a phase into fixed slots; one protocol change, the same for both transports | A pass reads a matrix far larger than any arena would hold whole, and the engine already runs phases on both transports | A page-side pass driver; the matrix copied into the arena |
| 2026-11-16 | A stream call's partials are integer counters, checked at run time in every executor | A float merged once a block would depend on where the blocks are cut, and the cut follows memory | Float partials on stream calls |
| 2026-11-16 | The rule "every input and output at scope rows" is held by the comparison | Output lengths and bytes must be equal under every cut, orientation and slot count; a static check cannot see a row space | A static check |
| 2026-11-17 | On handed-over buffers every block goes to every member (replaced on 2026-11-18: each member its share, below); two slots of 2^21 entries (16 MiB) | No frame passed 50 ms in any delivery measured; the relay of the blocks costs 3 to 9 % of a traversal with work. A third slot was faster in no engine; 64 MiB slots were 2 to 3 times slower everywhere, and 4 MiB slots quadruple the calls for at most 30 ms | A relay by owner; three slots; 4 or 64 MiB |
| 2026-11-17 | The slot count is the run's, not the program's | It changes no float, the comparison varies it, and a resident stream is then a choice of the plan | A `slots` field in a program |
| 2026-11-17 | Handed-over runs by cells keep every member (no cap at 2) | With PCA's real kernels two members is the slowest choice in every engine (1.9 times six members in Chromium); the exchange of per-row state is 2 to 23 % of a run, not a quarter of a step as a stand-in had suggested | A lowering `workers` hook for cell-major programs |
| 2026-11-17 | No core budget during a pass: the gang keeps its size (cores − 2) and the decoders theirs | Over six (engine, source) cells of a PCA prototype, every worker and every decoder had the smallest worst case against each cell's best (+17 %), the rule's default of 6 workers and 2 decoders the largest (+80 %, Firefox on the 10x `.h5`); oversubscribing cost no frames in Chromium and Firefox (17 to 25 ms longest) | `W + D ≤ cores − 2`; a decode lease |
| 2026-11-17 | A stream read on more than one traversal is held resident only when it fits: the room the plan has in the same memory kind holds one traversal (owner, 2026-11-17: "only when it fits") | Re-reading is 40 to 75 % of PCA's time on most sources and engines; holding the selected entries costs about 8 bytes an entry for the run's length | A stream always held; a threshold constant |
| 2026-12-23 | Of the numbers of workers a run fits on, the plan takes the one that is over soonest where the most would spill or read again for want of room | On handed-over buffers each worker holds an arena of its own, so the most workers leave the least room for the matrix. PCA on a page that says 8 GB: a million cells × 2,000 genes took 1,250 s on 6 workers that read them 23 times and 290 on 2; two million × 1,000, 1,362 on 2 and 380 on 1. Of 2,400 plans (every method that reads a matrix, on four datasets in 2 to 8 GB) 16 change, each foretold 1.25 to 2.5 times sooner | The most workers always, whatever they then read again; the fewest that hold everything; a setting |
| 2026-11-17 | No program declaration for residency | Residency changes no float, so every stream read more than once may be held; a declaration would restate `traversals`, and a program that forgot it would re-read silently | A per-program flag |
| 2026-11-17 | The arena of a chain that held a stream is not kept after the run (since 2026-11-18 no chain keeps its arena, below) | The kept arena saves the next chain a wait for the collector; keeping one grown to hold a matrix would keep that memory after the run | Keeping every arena |
| 2026-11-17 | A latent the run makes is read by a copy step where a search permutes it (`latent-columns`), listed in the kernels of neighbors and UMAP | A later step reading the same latent cannot be linked to an output a search overwrites; listed in the kernels, a change of the copy remakes their kept results | A copy step inserted by the chain (in no kernel's code fingerprint) |
| 2026-11-17 | A JavaScript program's arena takes a WebAssembly memory when the engine refuses the buffer; the plan is not marked wide ahead | The engine's own refusal is the limit; marking every plan past 4 GiB wide would refuse arenas the engine grants | A fabricated limit |
| 2026-11-18 | Measure each part of a price and price their composition; no factor fitted to a total. A phase's time is its work (a stream call's clock starts once its block is whole, its waits answered apart); every phase and exchange a plan makes is work its program states, held by a contract over every program's examples | A price errs only where one part does, and the part is named; a multiplier fitted to totals would hide which part is wrong. Before, a phase that read a stream measured how fast its blocks came (QC metrics' `cells`: 111 ns an entry on Suo for 6 of work), and phases a plan called had no stated rate | A factor fitted to the totals; rates left to the first run |
| 2026-11-18 | A computation's arena is held by its gang's workers alone, on both transports, and given back by ending them when its chain closes; it is counted until they are ended and no longer. The page and the reader worker are never posted it: what a run is fed reaches the first member, and what it gives leaves it, over ports | A buffer the page or the reader was posted lives until that thread's collector comes to it, which an idle page puts off for minutes (0.5 GB measured resident 20 s after both let it go); ending a thread gives back at once what it alone holds. Keeping a let-go arena counted and reusing it would hold the largest arena of a session for the page's life (the page and the reader cannot be ended) and saves no time: a fresh arena is written faster than a kept one is cleared. The cost is the workers' start before the next chain, 43 to 90 ms from the bundle, what a chain on handed-over buffers paid already | A kept arena (page-held, counted, reused); an arena kept in the gang's workers for the next chain; the page's own memory measurement to find a let-go arena (it collects first) |
| 2026-11-18 | An arena the engine refuses lowers the allowance on both transports (`ARENA_REFUSED`), wherever the refused member ran | Only the page's own shared arena was recorded before | Recording the page's refusals alone |
| 2026-11-18 | Every buffer the page passes on holds at most 1 MiB (`PASSED_PIECE_BYTES`): a member's bytes for its peers, an input sent on down the gang, a stream's piece | The page holds each buffer it passes as its own memory until its collector next runs, and a buffer larger than the room the collector has left starts a full collection on the page's thread. On a bare page passing 22 GiB in 45 s: in 34 MiB buffers 73 full collections (72 started by the allocation limit), in 1 MiB buffers 3 (none by the limit), and 40,000 messages of 16 bytes 4 (none by the limit): the bytes of one buffer drive the collections, not the count of messages. Handed PCA on Suo went from 255 full collections (252 by the limit) to 9 (none by the limit) | Fewer, larger messages a member a round (the count is not what collects); a relay off the page's thread (the bound holds the frames on the page's thread in all three engines); ports between members (Firefox's frames, the row of 2026-11-15) |
| 2026-11-18 | What a member sends its peers is the bytes it wrote, in buffers of their own length, and the last member they reach gives them back at once; nothing is given back through the page | A member reused any buffer given back to it that was at least as long as its next write, so a call that wrote a few kilobytes sent a 34 MB buffer a share of PCA's rows had left, and a buffer given back rode the ring to its writer: handed PCA on Suo passed 290 GiB through the page for 24 GiB of writes. Before that, each member sent every peer a copy and kept one buffer a peer (member 0 held 456 MB on Suo's PCA, about 3.6 GB over 8 members, counted nowhere) | A buffer pool of fitting sizes per member (memory the model does not count, and the page still passes every buffer back once); fewer members (it hides the cause and slows every run) |
| 2026-11-18 | On handed-over buffers each member is delivered and holds only its share of a stream's block: the entries the units it runs read, said by each phase (`reads`) and cut by the filler (owner: "Each worker holds its share") | Handed PCA on Suo held the resident stream in each of eight arenas (6.58 GB counted). A pass program's units read either whole majors or a range of minors, so a member's share is about two eighths of a block: PCA counted 4.61 GB with it | The room as the bar (PCA re-reads the matrix, 47 to 68 s); the bar moved to counted memory without changing what is held; member 0 cutting shares for the others (it would hold and pass every block whole) |
| 2026-11-18 | A share is held outside the arena, in arrays the size of the share, made as its pieces come and given back when its slot takes the next block | A share's size is known only once the block is read (a member's minors are spread over every gene of a block): a slot laid out in the arena would have to hold the whole block to be safe | Slots in the arena sized to the largest share; the count by an estimate of each share (memory held could exceed it) |
| 2026-11-18 | The count of a stream's shares is a bound that holds before a block is read: `copies` times a block's entries | It needs no read, and held never exceeds counted | Counting each member's share after the first traversal (a run's plan and price come first) |
| 2026-11-18 | A pool worker loads the code of what it runs: the program of its run, and the analysis tasks' with the first one | Every chain restarts its workers. In Firefox from the sources a chain spent 0.76 s (handed) to 0.89 s (shared) restarting eight workers of 97 modules each, and `compute-determinism.spec` passed its 90 s; with the analysis code loaded on its first task a restart took 0.28 s, with the run's program alone 0.12 s. In the bundle every program is in the one file, as before | A longer time limit (hides the cost); keeping workers between chains (ending them is what gives the arena back); modules revalidated instead of refetched (0.33 s a chain: the cost is loading and compiling, not the bytes) |
| 2026-11-19 | A run of exchanges of owned state names a buffer once, and a member gives back each call's partials once merged | A second exchange of one buffer moves nothing the first has not, and the count of the pieces under way rests on it. A call's partials (a few hundred KB a call on gene selection) were left to each member's collector, counted nowhere | Counting a buffer once for each exchange of a run; leaving partials to the collector |
| 2026-11-19 | Every phase declares the scratch it uses and the most one call sends; scratch is made and counted only on the members that can run a phase naming it; the pieces under way are the most over two adjacent steps; a chain's peak is its arenas plus its largest step's own | The plan counted every scratch buffer on every member and the pieces under way as twice every writable byte, a sound bound that counted handed PCA's every buffer twice where its largest step moves only the exchange of Ỹ to every member (which the fold later took out): handed Suo PCA was counted 4.94 GiB, 0.06 under the 5 GiB bar, and the plan had no room for its eigen problem as scratch. Now 4.38 GiB, its workers holding at most 3.88 | A bound of twice every writable byte; a probe call to tell a scattered phase; any member taking a one-unit call on shared memory (then which members make a scratch buffer changes from call to call) |
| 2026-11-19 | A stream's held bytes are counted with the members' drift: parts of `2 × slots` blocks where the slots take block after block | A fast member takes its next block while a slow one still holds the blocks it has passed; the count with every member on the same blocks under-measured, which the held-memory contract found | Every member on the same blocks |
| 2026-11-19 | No phase of any program makes an array, and no executor makes one a call; everything a member makes for a run is given back when the run ends | An array a unit or an executor makes is garbage on its worker, uncounted until its collector comes to it, and a collection on a member's thread during a pass is the step's time. A watch over every program, example and cut found arrays made in gene selection, UMAP's start, Leiden's labels, QC and the neighbour search's recall, and in every executor's calls (127 arrays for 40 rounds against 19 for 4 in one thread, 87 against 15 a member) | Leaving them to the collector; a watch of the constructors alone (`slice`, `map` and the like build their answer without one) |
| 2026-11-19 | PCA's and Pearson's sums over Ỹ fold through the row units that own it (`Fold`), so no member of a handed PCA reads Ỹ whole | Each product's `genes` phase ran by gene units, which read 99.5 to 99.8 % of Ỹ's rows over a traversal, so every member needed Ỹ whole: 8 × 259 MiB at Suo written for the first time in one second (2.2 GB zero-filled), the system's memory compressor at full stroke and the page's thread waiting 12 to 84 ms ({ref}`compute-record-frames`), and 1.86 GB passed through the page a product. A fold keeps every sum's order (ascending pass row a gene), so the bytes are the same | Pacing the first writes of Ỹ (the same 2 GB asked of the machine, only spread out) |
| 2026-11-19 | The pieces a member is fed and the arrays it holds for its calls are counted by the plan | The scale spec measures what the pool's workers hold of array buffers, garbage included: UMAP again held 17.48 MB above its count on one worker, a piece of an input fed over its port with a second queued, which the reader counted at the sender and nobody at the receiver | A margin on the measure |
| 2026-11-19 | A phase may overwrite its stream's block in place (`overwrites`), and does nothing else; handed over, every member runs every unit of such a call over its own share, and the call keeps its exchange of partials | A value every traversal of a resident stream reads is made once; a separate buffer of made values doubles what a held run keeps of its values (it measured Suo's shared PCA step past its 3 GiB bar in 2 of 5 runs), in place it costs nothing. A member's share is the union of what its units of every phase read, so the entries one phase's units read are not all it holds: an entry made from itself alone is made by each member that holds it, and nothing travels. A member that went on without the exchange could start a later call, free a block and have its slot refilled while a peer still overwrites it | A made value in a buffer of its own; values made once a block on every traversal (slower on eight workers); refusing the in-place write handed over |
| 2026-11-19 | A stream's integers carry `resident`, from the run's slots | A program makes a value once only where its first traversal's blocks stay; the cut cannot say it (the plan chooses the slots after the cut), and no byte of a result follows it | The cut naming residency |
| 2026-11-19 | A reader of made values is the same phase as one that makes them, told by its call | Two names priced a resident plan and a re-reading plan from different rates, so the plan of a smaller room was priced faster than holding the matrix; one name keeps the two at one rate, and a reader's making is priced as the values phase's work inside its calls (`workWithinOf`) | Two phase names |
| 2026-11-19 | The core budget during a pass came back and was taken out again: (8, 8) stands | Built on a dose of 7 reported cores, under which the handed PCA's page waits went away. It cost 3 to 14 % on Suo's pass steps (shared PCA +8.6 %), and the handed waits stayed (12 of 14 runs): every one of 17 fell within 400 ms of a burst of the system's memory compressor, our workers at 0.1 to 1.4 threads. The dose had moved memory (5 arenas, not 8) with the cores | `W + D ≤ cores − 2` with a decode lease |
| 2026-11-19 | A program's stated rate is one worker of a full gang, the geometric mean of Suo's and the PBMC's measured rates (Chromium, this machine) | Stated rates were one worker's, measured alone, and a price divides them among the workers: phases that do not divide evenly (memory-bound products, a call's own time on each of eight workers) were priced under on the full gang (Suo's PCA at 0.76 and 0.80 of its time). A rate a count differs with the file's size (UMAP's `solve` 180 ns at Suo, 54 at the PBMC), and the geometric mean holds both within the same factor | Rates measured alone; rates fitted to Suo alone (the PBMC's UMAP priced near twice its time) |
| 2026-11-19 | A phase quicker than the clock is a measurement: a 0 ms phase, exchange or traversal is kept | `noteKernelNs` dropped `!(ms > 0)`, and the recall from storage dropped a kept 0, so a second Leiden on handed-over buffers was priced "estimated" now and then | Dropping a 0 |
| 2026-11-20 | The `share` plan step is removed: owned state is read by a call that owns it, by a fold through its units, or on the first member after a `gather` | After the fold no program of the app made a share; a step only tests reached is dead code. Every program's bytes and plan counts are unchanged (221 program digests and 39 toy digests the same; every app program's plan, under every cut, on 1, 3 and 8 workers over both transports, counts the same bytes in every part). The stated rate of an exchange is a gather's (0.16 ns a byte for a member receiving the whole buffer) | Keeping `share` as the engine's one way to make owned state readable by every unit |
| 2026-11-21 | A gang's member makes nothing for each unit it runs, rather than having its garbage counted | In WebKit a member that holds its arena collects nothing for a run (JavaScriptCore counts the arena in what the thread holds), so about 300 bytes a unit (an async function a unit: its promise, its continuation, an `await` of each) grew the content process by 1.2 GB through Suo's shared PCA, paged the machine and held frames of 104 to 231 ms. What an engine lets a thread hold before it collects is that engine's; counting it would put one engine's rule in the model | Counting the garbage in the model; a WebAssembly memory for the arena (JavaScriptCore counts it too) |
| 2026-12-25 | What a member's heap allocates is held by the least of several runs, up to 50, and not by one run after three warm ones (`numerics-held-memory-contract`); a unit's bound is what an empty array or an object of one field takes, 32 bytes, and no longer 128 | With V8's optimizer held up for one second the measured run met code not optimized yet in 6 of 10 tries, for two seconds in all ten, as one gate had met it unprovoked; the least of several was under the bound in every try. A bound of 128 also let one object, one empty array or one promise a unit pass, which is what the contract is about | More warm runs (as many as the slowest machine needs, on every machine); the optimizer on the member's own thread (V8's flag is the whole process's, and the suite's files share one) |
| 2026-11-21 | A unit is awaited only when it lent its worker; a full range list is sent on before the call is through | A promise is made only every `LEND_EVERY_MS` at most, so a member answers its messages as before, in the same bytes. A call's units may write more ranges apart than any bound the plan knows (PCA's `foldP` writes one range a row of `T`), so a list that could grow would hold what no plan counts | A list that grows with the call's ranges |
| 2026-11-21 | The scale spec reads the footprint once it has settled, and keeps the reading at once beside it | WebKit's allocator reuses a freed arena's pages and returns them about half a second later: four workers holding a 1 GiB buffer ended, then a worker that wrote a new 1 GiB buffer at once, left the footprint at 1.05 GiB, not 2.1; Web Locks held by the workers are granted 1 to 3 ms after `terminate()`, before the memory goes | Waiting for the workers' Web Locks before the chain's memory is let go |
| 2026-11-21 | A fold's tile is its message and nothing else, and only the last member posts at a fold call's end | A handed PCA on Suo passes about 54,000 messages through the page, 43,000 of them fold tiles of 1.4 KiB, and a member that holds its arena keeps each one it receives. In Node a middle member allocated 3.75 KB a tile before, about 2.5 KB after, against 1.1 KB that receiving and posting such a message costs a thread that does nothing else. The finished tiles reach the last member only after every member before it, so they prove every member is through: the others' empty partials to each peer ((members − 1)² messages a call) went. Same bytes | Batching a fold alone's tiles (it would wait a batch at each of its seven hops and lose the pipeline the fold is built on) |
| 2026-11-21 | A fold's unit makes nothing; fold calls over tiles apart flow on, their tiles passed in `4 × (members − 1)` groups a hop; a call that sends nothing is two messages a peer, merged by member 0 | In WebKit (macOS `heap`, the system allocator) two thirds of a handed PCA's growth was two arrays a run of `genes`' unit, which runs once a tile (about two million runs): 91 to 99 bytes a run in JavaScriptCore's shell, 1.8 after; V8 removes such arrays, so no count in Node shows them. The rest was messages: 21,975 a PCA before, 14,373 after (8 members, by genes, 50,000 × 1,000), the same 646 MB passed in the same time. A group of B tiles makes the last member start (members − 1) × B tiles late, which a call alone pays and flowing on hides; `2 × (members − 1)` groups would make a stream's blocks free half a call later. Member 0 knows every member is through a call only once it has collected it, which with flow-on comes after it starts the next block, so the last member frees the blocks. Member 0's merge is byte for byte the one every member made | Groups without flow-on (every group size slower; a whole call as one message three times slower); `2 × (members − 1)` groups |
| 2026-11-21 | Every range a unit reads is two numbers; what a phase declares (`writes`, `reads`, `tile`) is told to a sink the executor keeps for the run and answers nothing | A unit may write several ranges of several buffers, so ranges answered as numbers would take a function a buffer and an index; a sink takes one call a range and checks it as it is told, and the read and the tile tell theirs to the same kind of kept object, so every declaration has one form. JavaScriptCore's interpreter counted 79 of 92 phases and 86 of 92 declarations making more than 8 bytes a unit run, most of it one destructured range (96 bytes) | Ranges answered as arrays; declarations answered as numbers through a function a buffer |
| 2026-11-21 | A long unit runs in steps (`AGAIN`, `c.step`), and a generator unit is refused when its program is defined | A generator is the language's suspension and makes an object each time it is resumed (about 33,000 a neighbor search on Suo, each held by a member that collects nothing); a step keeps the checkpoint where it was, and a unit that must remember more than `c.step` says (leiden) keeps it in its scratch, which no other unit uses before it is through | Generator units |
| 2026-11-21 | The solvers' works are flat, and the sorts the programs take are one allocation-free introsort in `order-stats.js` | One scratch buffer a solver, with offsets computed from the problem's size, keeps a program's declaration as it was (`qr`, `eigen`, `loessWork`) and makes no view. The introsort's order is a total one, so its answer is the engine's sort's and the comparator's (checked on random data with NaN, −0, +0 and ties) and the same in every engine | A view a part of the work; a comparator sort over a view |
| 2026-11-21 | The CI check of "a unit makes nothing" is the sweep's watch (`madeWhile`), in Node; no JavaScriptCore check | No engine's CI runner both keeps and counts such allocations: V8 removes them when it optimizes and boxes doubles when it does not; JavaScriptCore's interpreter counts them, but only in a debug log with no stable format, with one-time counts of 100 to 300 KB, and on macOS alone. The watch fails on the programs as they were and passes now; an object literal or a closure no script sees made, and the rule, the review and the survey hold those | A JavaScriptCore check in CI |
| 2026-12-03 | A phase states its calls beside its count (`calls`), and the contract and a guarded run refuse one called more often than it says | A price needs a run's calls before it runs, and the plan is steered by what the kernels answer: the density's calls follow its groups (69 at Suo by cell type), not its count | The calls of the latest run a count |
| 2026-12-03 | A phase is priced from its measured runs, placed by their stated times with a running maximum, the ratio of time to stated time interpolated geometrically | A phase's time a count moved by 20 times between the density's shapes at Suo on one page: part is a cost of each run (each chain starts its workers anew) and of each call, part follows nothing the program counts. Ordered by stated time, a geometric interpolation between two times in order is monotone, so a share never costs more than a larger share (the owner's rule for Compute) | A part a call and a part a count fitted for each phase from the page's runs (replayed: up to 6.5–9.5 times off); with a part a run too (5.6 times); the nearest run in calls and count, each scaled from its own run (2.1–3.1 times at worst, but two shares nearest two runs can price the larger one lower) |
| 2026-12-03 | The engine states a part a run and a part a call for each transport | Fitted over every program's examples run on the page's pool in Chromium, each a fresh chain as a page's are | A fixed constant a phase folded into its rate a count |
| 2026-12-03 | The engine states a part a member and a part a partial value beside a run and a call | A call's time on Pancreas grows with the gang (shared 18 → 82 µs, handed 70 → 460 µs from 2 to 8 members) and with the partials it merges; one constant priced a 2-worker handed page 3 to 4.5 times on every one of ForceAtlas2's 5,500 tree calls | Restating the programs' rates alone: no rate prices 2 and 8 workers within 2× |
| 2026-12-03 | A rate is one worker's time a count, taken from the page at the large shape (Suo), the parts taken out | The count part is most of the time there; a phase of one unit (the tree's front, the convolution's tables) measured as the gang's time times the gang was priced 18 to 370 times its time; Node benches under load and a mean of a small and a large shape fold call costs into the count | Node benches; the gang's time times the gang |
| 2026-12-03 | A program may state a phase's warm-up, added to the engine's part a run | The code of a heavy phase comes up to speed on every worker of every run's fresh gang (the density's convolution 25 to 50 ms of a run in the page); no count holds it, and the engine's part is the same for every phase | A larger engine part a run for every phase; a warm-up measured by the page (it is the first run's, which then prices by its own runs) |
| 2026-12-03 | `graph-eigen` states the calls of one large segment where the graph's segment starts are not known yet | Linked in a chain, the price sees only graph-order's declared n + 1 starts, whose bound would price hundreds of segments a connected graph never has; where the starts are known (a guarded run), the bound | The bound everywhere |
| 2026-12-04 | A share's chain is planned with the choices of the same chain on every cell of the dataset: its workers at most, and only the streams that plan holds (resident or an output stream held) | The owner's rule holds for memory: a smaller share never holds more than a larger one. Each choice trades memory for time and is taken where the room holds it, so made per share the choices fall as the share grows and the bytes fall with them; on handed-over buffers by a whole arena a worker (t-SNE at 400,000 cells: 25% on 4 workers 4.11 GB, 50% on 1 worker 1.80 GB). Where a worker's bytes are not divided by the workers, no share may take more workers than every larger share does: the fastest plan that keeps the rule over every count of cells is every cell's. Every cell keeps its own plan, so a large share is as fast as before | The most workers the room holds, chosen for each share (a sawtooth in bytes); bytes compared only between plans on equal workers (the planner never promised it, and the owner's rule asks it); a budget of the whole's bytes for each share (two shares under it still fall: 25% on 3 workers against 50% on 1) |
| 2026-12-04 | Where every cell fits the room on no number of workers, a share is planned as it is alone (the most workers and streams its own memory allows) | The owner: "Strict, except no-fit". A dataset too large to run whole in that browser has no plan of every cell to bound its shares by; strict, every share ran on the one worker every cell would need (t-SNE on Suo's planted shape in a 4 GiB room, shared: 10% 95.4 s on 1 against 16.8 s on 6) | Strict everywhere (shares of a dataset that cannot run whole on one worker, 5.7 times slower); a share planned on every cell's most workers and refused where it does not fit there (a share that fits would get a limit) |
| 2026-12-04 | The whole is every cell of the file (`scope.datasetCells`), for a subsample opened as for a selection | A subsample is a share of its file: an opening of more cells is a larger share, and is planned alone | The open cells as the whole (two openings would each be planned alone, and a smaller opening could hold more) |
| 2026-12-05 | A phase whose units may run on fewer workers than the pool has may state its rate as `{alone, perOther}`: one worker alone, and what each other worker running it adds; a time measured on one number of workers is carried to another slowed as the rate says | Leiden runs a resolution a worker. Its stated `iterate` was one resolution on one worker; a ladder's eight rungs at once ran 1.68 to 1.72 times slower each in one page (579 and 600 ns a count against 345 and 349 alone, shared and handed), so the ladder's first price was 0.48 to 0.50 of its time, and after one resolution had run, a ladder priced from it divided that pace among eight workers (0.62 to 0.64). One number states one pace: at the ladder's, one resolution alone is priced near twice its time | One number of a full gang (one resolution then near the bar's other end); a table of worker counts (a machine's own) |
| 2026-12-05 | A planning makes each stream's shares once (`share.js` `SharesMade`, one a `planFor`), works them out in arrays kept through the blocks, and a run's ticket is priced once | A handed-over run's price planned the chain on each worker count it tried and again for each stream it tried holding, and worked out every stream's shares in each plan from scratch (a unit's read as an array, each phase's split keyed by its text); its ticket priced the run twice (`pricePlans`, then `priceOfPlans`). Doublets of Suo's 25 samples, handed over, held the page's thread 60 to 94 ms at its start | Yielding between the plans tried (the price is asked synchronously by every reader of it); a shares cache kept across plannings (keyed by arrays that are made again each planning) |
| 2026-12-09 | One rule prices a size from the measurements nearest it, for a kernel's phases and for a run's own parts (`nearestMeasuredMs`): on the line between two measured sizes, in place of the geometric interpolation of 2026-12-03 | The two copies differed between two measured sizes (a phase by the geometric ratio, a part by the line). Replayed on the records of the price by runs, the line's worst error was 5.46, 2.95 and 4.46 times against the geometric 5.46, 3.12 and 4.48: never worse, better in two of three. The line rises with the stated time as well, so a share still never costs more than a larger one | One copy each, kept in step by hand; the geometric rule for both (it priced a landing at 73.6 ms where the line and the measured median give 128) |
| 2026-12-09 | A pair of snapshots on handed-over buffers: each member holds the one written last whole and its own parts of the other, in its arena's tail; the parts it writes are copied into the whole buffer once its units are through, and its peers' pieces wait at it until then | Handed over, every member held the whole arena, so a plan's bytes grew by an arena a worker: label propagation at Suo (69 classes, two float64 snapshots of 310 MB) held 6.51 GiB on 8 workers, over the 5 GiB bar. The same bytes come out, and the shared-memory path is untouched | A member's arena of the whole layout; the snapshots' block bounded by the gang (every block but the first runs twice); a halo of the neighbours' rows (it covers most of a nearest-neighbour graph in file order) |
| 2026-12-09 | A graph's entries held by rows on handed-over buffers, for inputs fed and linked and for an output read by one later step by rows; a buffer read anywhere stays whole. The pieces between members go under a credit of four, which the plan counts | t-SNE's peak is `neighbor-graph-weights`, whose graph read by rows is fed, so holding only the link from `ordered-graph` to `tsne-layout` by rows moves no worker. Holding fed and linked inputs too moves t-SNE reading a graph of n × 90 entries from 3 workers to 4, and label propagation's graph from the whole on every member to its rows. A linked input went down the gang all at once and the plan counted none of it | Every buffer but a pair's partner whole on every member; a layout of each member's own (outputs on member 0 only, steps that read anywhere on member 0 alone: a larger change of the transport, left open) |
| 2026-12-09 | A phase whose work states no calls for a run reads nothing of a stream, so a handed member's share leaves it out | `matrix-totals` declares reads for its per-gene phases; a run that sums no gene calls neither, yet each member was handed the whole block for them. That a phase is called no more often than its work states is a fact the engine already holds a program to (a guarded run refuses one more call), so the share can rest on it | A declaration of its own |
| 2026-12-23 | A phase of a stream that the work does not name is one it states no calls of: it reads nothing, and a guarded run refuses the plan that calls it | `hvg-pass` states the totals of a model of them only for the flavours that have one. Counted as a reader all the same, that phase had every other flavour hold each entry twice, once for the member that reads its gene and once for the one that would read its row: gene selection on Suo's sample held 5.0 GB of the matrix for 2.5 | Counting a phase the work does not name as a reader (it was, for toy programs that called phases they did not state; they state them now) |
| 2026-12-09 | The stated handed-over rates of `graph-eigen`'s phases divided over the gang grow with the gang (`{alone, perOther}`), from the page on 2 and 8 workers | Node's rates at 8 members priced a gang of 2 at up to 3 times its time ({doc}`04_neighbor_search` has the other rates stated again with them) | One number a phase |
| 2026-12-10 | Each plan tried is judged with the reader's fills of that plan, and planning yields between plans, in slices of about 12 ms of the page's thread (in place of the synchronous planning of 2026-12-05) | The room was left for the fills of an earlier plan while the plan then chosen held the matrix on fewer workers, whose fills are larger: handed doublets at Suo went over their room though a plan that fits exists, and 116 plans were tried on the page's thread to find fewer cells (3.6 s in Firefox). Now about 17 ms of planning in slices | Moving the planner to a worker (the plans are small once the first that fits is found); a cap on the plans tried |
| 2026-12-10 | A chain is planned in the room less what the reader holds beside it (`planFor` `besideBytes`), by the price and the run alike; the plan of every cell bounding a share is chosen beside every cell's fills | A run fits where the peak its price says does ({doc}`11_run_queue_and_price`), so a room holding the chain with a stream resident but not the fills beside it said "may not fit" where reading on every traversal fits: PCA at the least room it reads again in priced its peak at 96 MB in an 80 MB room. Planned beside the fills, that room reads again and fits | The fills left outside the room (a run the engine can do priced "may not fit"); the fills reserved and the whole bounded by a plan chosen without them (a share of 2,000 cells took 3 workers in a room whose every-cell run takes 2) |
| 2026-12-14 | In the tests' gang of Node threads, a member's thread says a piece of an input has landed before it posts what its member said as it took the piece (`tests/helpers/node-gang-passes.mjs`); the credit of four stays as it is | The member a piece ends at says it has it (`took`) as it copies it, and the gang's thread, which passes that to the sender, counted the piece landed only on the thread's next message. A thread the machine ran late let the sender's next piece be counted beside the one already copied: 5.0 MiB under way where the plan counts 4.0, on one run of the contract suite on a 4-core runner. Members that stall 20 ms after each piece did so on every run (5 of 5), and none with the order changed (5 of 5). The credit itself never lets a fifth piece go: a piece is sent only on a credit taken, and given back only once it is copied | A tolerance of one piece; counting a piece landed when its `took` passes through the gang's thread (a member's `took`s do not come in the order its pieces were passed when a window's pieces wait for its row pointers, so the bytes counted off would be another piece's) |
| 2026-12-14 | The tests' gang starts each member thread by importing its module's URL, query and all (`tests/helpers/node-gang.mjs` `startNodeGang`) | Node runs a thread started from a file URL from the file's path alone, so the module's own URL has no query: `?clock=still` never reached the watched member of the held-memory contract (its members read Node's clock), and a test could not start members that stall | Options through `workerData` (one more way for a member module to be told how to run, beside the query the pool's toy workers already read) |
| 2026-12-20 | On handed-over buffers a member holds its own parts of owned state, in its arena's tail; the first member holds the buffer whole where its step gathers it. Only an owning call writes it, in every executor | A browser that reports no device memory (Firefox, WebKit) plans in 3.95 GiB, and six whole copies of the doublets' second part left no room for Suo's matrix, so it was read on 27 passes, not 4. No member ever read another's parts: they were memory for nothing. The tail is each step's own, past what that step holds, not past the whole chain: past the chain, t-SNE's arenas grew where their peak is another step's. A step on one member has no tail: there it put owned state past the step's top, where it had shared free space, and t-SNE's layout on one worker held 34.5 MiB more | Fewer workers in that room (slower, and the copies stay); holding part of the matrix (a second way to read a stream); a higher allowance where the browser reports none (a guess about the machine) |
| 2026-12-20 | A stream's writer posts no more than two blocks that have not landed (`STREAM_WINDOW`), however many slots are free, and a plan counts those two (`postedBytes`) in place of every slot | A stream held resident has all its slots free from the start, so a whole traversal could wait in the members' messages beside the slots it goes into, and a plan had to count the matrix twice (704 MiB more at Suo on six members): it refused to hold a matrix that fits. Two is what the slots of a stream read block after block already allow | Counting less than could be under way (the plan would no longer bound what is held); pieces on credit, as inputs have (a second protocol for what landings already say) |
| 2026-12-20 | A phase whose units are cut for the largest call it is given and whose calls can cover less weighs each unit by its part of the call, 0 past it: graph-eigen's phases over a segment's rows, abundance-test's `profiles` and `fits`, palantir-fates' `neighbors` and `chain`, the grid convolution's passes and copies (which t-SNE runs), neighborhoods' `refine` and `kth`, neighbor-search's passes over finite rows, its trees and its recall sample, pca-krylov's `foldP`, shortest-paths' last block of sources, nhood-counts' `count` (`tests/numerics-handed-shares.test.mjs`). A count only an input buffer holds is read by an earlier phase's unit, answered to the plan and handed on as the call's argument: nhood-counts' `totals` says how many neighbourhoods there are | Handed over, a call's units are dealt before it runs, by count where no weight is given: the units past the call went to the last members and its work to the first. HEAD's programs against the weighed ones on 8 workers, in the page, medians of 6 runs, Chromium / Firefox / WebKit: a diffusion map's eigen solve on a graph of four parts (200,000 vertices) 8.6 / 13.9 / 9.3 s to 5.7 / 9.1 / 6.6 s; the convolution at t-SNE's grids for 561,947 cells (150 to 648 points a side in a room of 972) 1.87 / 2.19 / 1.73 s to 1.59 / 1.89 / 1.69 s; abundance-test and palantir-fates unchanged (within 5 %: their unbalanced phases are short). On shared memory units come from a counter and no weight is read. No result changed: the determinism records of every engine on both transports are the same | A weight that reads a buffer (every member deals the units before the call, and one member alone may hold what it would read); grids far below t-SNE's smallest (20 to 216 points a side), where spreading a call costs as many messages as it saves work (WebKit 13 % slower) |
| 2026-12-20 | On handed-over buffers a call is about two messages a member: each peer sends the first member what its units wrote with their partials, and the first member answers each with what they merge to and the bytes of them all, sending a piece on as soon as what has come fills one. A piece of half of `PASSED_PIECE_BYTES` or more (`ROUND_PIECE_BYTES`) goes round the gang from its writer as before; the first member's copies of shorter pieces, sent to several members at once, are at most `COPIED_DOWN_BYTES` (8 MiB) together, which the plan counts (`meshBytesOf`, and the first member's list of ranges in `callBytesOf`); two members send each other their part. While its units write a pair, the first member's shorter pieces go round too: what goes down the gang is read from the whole buffer, which takes the parts written only once the units are through. Both choose the way bytes take, never whether they are sent | Every call that sent a byte was a ring from every writer and each member's partials to every peer: `members × (members − 1)` messages, which the page passes on one at a time, however few bytes they carry (1,122 a call on 34 members, 7,656 on 88). The gate's timed lane at Suo measured the waypoints' `pick` 196 s in Chromium and 304 s in Firefox handed over against 0.6 to 1.5 s shared, the density's `clear` and `read` 25 to 29 s against 0.1 to 0.2 s, ForceAtlas2's tree phases 18 to 36 s. On 34 members a density call that clears its slots went from 14.3 to 1.5 ms (Measurements, "A call's messages") | Each member's bytes to each peer; whole pieces alone round the gang (measures level with half a piece), or every piece (up to 12 times slower); copies down the gang without a bound (a plan then counts them all, and takes fewer workers), or none (a chain, up to 2.4 times slower). The sweep is in Measurements, "The first member's two thresholds" |
| 2026-12-20 | A stream's block of whole rows (one part beside the head) is delivered by share, as a sparse block is: of every row, the elements the member's units read (`c.row`, `c.from`) | Palantir's `D` (a row a waypoint) went whole to every member and every member held it whole, so the planner cut the gang by memory: at Suo, Chromium handed over ran `palantir-order`'s `scan` and `update` and `palantir-fates`' `project` on 13 workers (20.4, 20.6 and 20.2 s) against 88 shared (0.26, 0.35 and 0.37 s), Firefox on 6. Each of those units reads a range of cells of every row | A program's own copy of its rows by cells (a second layout of `D`); whole rows refused on a phase that says its reads |
| 2026-12-20 | A unit that reads a call's arguments once a cell or more copies them first, into scratch or locals | A call's arguments are a frozen array (`numerics/program.js`), which JavaScriptCore reads far slower than a typed array: the density's `scale`, reading two a cell, took 18 to 21 ms on 34 WebKit workers at Suo where reading them from state took 4 to 6; Chromium and Firefox were level | Unfrozen arguments (a unit could change what the next unit reads); the extents in state, written by a call a group (handed over, a call is messages) |
| 2026-12-21 | The last member of a gang of two or more warms the WebAssembly kernels once a worker and memory width, before its units (`member.js` `warmKernels`, the C files' `warm_neighbors` and `warm_paths`) | V8 runs a call to its end in the code it started in, and a gang's first long calls ran unoptimised: a page's first neighbor search on 34 workers in Chromium took 3.3 s, warmed 1.2 s, the next 0.7 s; a first search of 6,000 cells 755 ms, warmed 612. A run that starts at once pays nothing: the warm-up runs in a worker while the first member is fed (Measurements) | A warm-up from the page (a module fetched and compiled for every page, never knowing when the optimised code is in); V8's flags (not the page's to set); shorter calls (a search's calls are 128 rows already, and the optimised code still came late under 34 members); every member warming (each would run the same problems unoptimised at once) |
| 2026-12-24 | What stops the kernels' warm-up ends no run (`member.js` `warmKernels`): it is said on the console, once a worker and memory width, and a browser test whose pages said it fails | The warm-up computes nothing a run needs, and its trap ended the computation. WebKit's build 2388 on macOS (arm64) once stopped `warm_paths` with "access to a null reference". No code of the kernels can earn that: it is what the engine calls an access below the lowest address a process may use (4 GiB on macOS), so the memory's base was lost, not an index. An access past the memory reads "Out of bounds memory access". Nor does the warm-up go past what it is given: it needs 15,488 bytes of 262,080, writes none outside them and gives the same bytes whatever lies around | No warm-up in WebKit (a path for one engine, and the engine may stop any kernel). Trying it again in the same worker. A quiet failure: the engine's fault would be hidden |
| 2026-12-23 | An output held by rows whose reader's rows are its writer's, member by member, is kept: the window a member wrote is the one it reads, with nothing sent and nothing copied (`held.js` `sameRows`). `cell-rows` and `nmf` cut the cells by one rule | Exchanged, every window was copied onto itself and held twice while it was. The rows of 1,000,000 cells over 2,000 genes are 7.2 GB, so in a room of 8.7 GB no plan on two workers fitted and the factorization ran on one ({doc}`28_gene_programs`) | Windows sent and given back a piece at a time (an array cannot be given back in parts); rows of 16-bit genes, which hold a quarter less and would not have fitted either |
| 2026-12-23 | A phase that reads every block of a stream alike is asked what its units read once, not once a block (`share.js` `streamSharesOf`): its call's arguments say whether it asked which block it is | A matrix kept by genes is read by units of its cells beside units of its genes, so at 1,000,000 cells each plan on handed-over buffers asked 15,625 units of cells about each of 1,099 blocks, and two steps read so: a frame of 780 ms a plan on the page, tens of them while a run was priced. Asked once, 40 ms, and the shares are the same ranges (compared over every plan and run of the numerics tests) | A phase that declares it (a second statement of what `reads` already says, which could be wrong); larger units of cells (fewer to share among many workers); planning in a worker (a price would wait for one) |
| 2026-12-23 | Handed over, a result lies whole on the first member alone: an output written by rows that no later step reads is collected there, the lists it is made of are gathered and put in place by a phase that says `first: true`, and a member's arena is as long as the steps it runs in | A graph over a tissue of 1.14 million cells counted 6.6 GB on 14 workers against 0.6 GB shared: each of the 13 others held the lists, the graph and the search's tree whole and read its own part of them (Measurements) | Fewer workers without shared memory (slower, and each holds as much); the result in pieces on the page (assembled there it is held twice, and the page waits); every buffer of a chain laid out by when it is last read (some chains grew: the shorter of the two orders is taken) |
| 2026-12-25 | A member that waits goes back to its messages after every sleep of `WAIT_MS` that ran out, lent or not, in every engine (`control.js` `awaitBlock`, `arrive`) | A worker asleep in `Atomics.wait` holds a garbage collection of its own under way, and WebKit's helper threads with it, so another worker's collection may wait for ever: about one reference mapping in a hundred stopped so in WebKit (Measurements). Whatever makes a worker collect can bring it about, so the rule is the wait's. A member that waits longer than 20 ms has nothing else to do, and the prices of three long methods are level in the three engines | A longer sleep; the rule for WebKit alone (two ways to wait, one of them never run by the other engines' tests); `Atomics.waitAsync` for every wait (a promise and a task a barrier, on the calls that wait microseconds) |
| 2026-12-25 | On shared memory the first member makes every WebAssembly memory of a gang, two at the most, before any member can wait for another: the kernels' scratch outside the arena is one memory with a slot a member, and the warm-up runs in the arena (`layout.js` `Layout.kernels`, `Layout.warm`) | No member makes one while others sleep until it arrives. WebKit collects a worker's whole heap for each memory past a page's eighth (3 to 5 ms each on a heap of 200,000 objects, against 0.02), and eight members made one each; Chromium grants a page about 125, so a gang's workers were bounded by them on shared memory too (`kernel-run.js` `memoryWorkers`) | One memory a worker kept for its life (a gang's workers end with their chain, so each chain makes them anew); the scratch in the arena itself (a JavaScript program's arena is JavaScript's buffer, of any size) |

### Measurements that justify it

2026-11-15, M1 Pro. The neighbor search of the 561,947-cell dataset (24
dimensions, `n_neighbors` 15: k 14, `kappa` 20, 16 trees) through the
product's path: `kernel-run.js`, the pool, handoffs filled and taken by a
worker, nothing sliced or assembled on the page. Load 6 to 11. On
handed-over buffers these runs still sent a gang's messages over ports
between the members (the transport of that morning); the runs after the
change are in {ref}`compute-record-frames`.

| | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| Shared, 8 workers, s (two runs) | 3.63, 3.34 | 3.82, 3.37 | 3.27, 3.17 |
| Handed over, 6 workers, s | 4.84, 4.69 | 7.75, 7.28 | 4.53, 4.40 |
| Longest frame, shared, ms | 16.7 | 10.2 to 17.2 | 18.6 to 19.1 |
| Longest frame, handed over (over ports), 6 workers, ms | 16.8 | 134 to 175 | 19 to 63 |
| A task sent to every worker mid-run comes back in, shared / handed, ms | 28 to 34 / 8 to 53 | 9 to 33 / 5 to 40 | 10 to 18 / 9 to 21 |
| Stop, shared / handed, ms | 11 / 117 | 23 / 227 | 2 / 61 |
| Close on handed-over buffers (workers ended and started again), ms | 90 | 240 | 60 |
| 50 dimensions, shared, s | 12.08 | 12.68 | 11.48 |
| 140,000 cells, 1 worker, shared / handed, s | 4.60 / 4.61 | 4.63 / 4.66 | 4.25 / 4.26 |

- **One result.** One digest a configuration in the three engines, both
  transports and every worker count run (the three of
  {ref}`compute-record-neighbors`'s table and one for 140,000 cells).
  The `compute-determinism-*` specs run every example of every program in an
  engine on one worker and eight, on both transports; `node
  scripts/compare-determinism.mjs` holds the engines' records to one result
  ("30 runs: one result in chromium, firefox, webkit"). It is a test for each program and for each
  method's kernel in each configuration (shared memory or handed-over
  buffers, the pool's workers from their sources or from their bundle), each
  holding one worker and eight to one result and writing its part of the
  engine's record (`<engine>.runs.<program>@<configuration>.json`,
  `<engine>.methods.<method>@<configuration>.json`), and one test of the
  analyses' statistics (18,211 values in 12 areas, `<engine>.analyses.json`).
  The tests are made once, in `tests/browser/helpers/compute-determinism.mjs`
  (`determinismTests(test, section, configuration)`, `analysesTest(test)`),
  from `loadPrograms`, the methods' examples and the configurations, so a
  program, a method or a configuration joins with no edit to a spec, and a
  test's time is one program's examples in one configuration. One that fails
  prints what the pool still waits for (`worker-pool.js` `unanswered`: the
  worker, for how long, the member and where its control block stands). The specs are a
  file for each part of a section in each configuration,
  `tests/browser/compute-determinism-<programs|methods>-<configuration>-<k>-of-<n>.spec.mjs`,
  each the same one line (it reads its part from its name), and
  `compute-determinism-analyses.spec.mjs`. The bounded CI runner holds a spec
  file's tests in one browser process, at most 40 (the smallest bound of any
  runner CI uses, `scripts/run-browser-shard-bounded.mjs`), and refuses a file
  of more. So each section's list is split, in its order, into as many parts as
  that bound requires, `ceil(ids / 40)`, as long as each other, the first ones
  one more (`tests/browser/helpers/compute-determinism-parts.mjs`
  `declaredParts`, which also holds the configurations). The count of files
  follows the list by that rule: when a program or a method makes its list need
  another part, every spec file of the section fails to declare its tests, and
  `browser-workflow-sharding-contract` fails, both naming the files the parts
  must be. The records are unchanged (a part of the record a program or method
  in a configuration), so `compare-determinism` reads them as before. Wave 3's
  programs reached 43 against one file's 40 (a fixed file per configuration
  grew by one test with every program); the programs are now two parts, the
  methods one. Considered and dropped: generating the spec files from the
  lists (generated files, and a check that they are current, for what the
  files' names and one contract already decide); splitting a file inside the
  bounded runner. A test runs in its own
  browser context, so no page's isolation headers change under it, and
  removes its part before it runs, so a test that fails leaves no earlier
  run's record to be compared. `compare-determinism` reads an engine's parts
  as one record: a run held by several parts gives one result in each, and
  every record holds the same parts and the same results. The pool's pass is
  held to having several workers to take; a program whose every run is one
  worker's work (PAGA's) cannot show several, and the Node tests
  (`compute-kernel-examples`, `numerics-programs`) hold runs on several
  workers. One test of every program's examples (and, before that, three
  tests of one section each) grew with the registry: each run of an example
  starts its own gang (about 0.2 s in Firefox under load), and wave 2's
  programs took it past the 90-second bound in Firefox (load 13 to 21). After
  the split (2026-11-24, `--workers=1`, each engine in its own heavy slot):
  Chromium 4.1 min, the longest test 4.1 s (load 10 to 19); Firefox 5.6 min,
  the longest 6.5 s (load 15 to 30); WebKit 5.7 min, the longest 5.9 s (load
  11 to 24). At the end of the wave's build the comparison said "142 runs, 34
  methods, 12 analyses: one result in chromium, firefox, webkit".
- **Memory counted.** 339 MB shared; 1.91 GB on 6 handed-over workers (one
  318 MB arena each).
- **A 64-bit arena.** 4.5 million cells at 50 dimensions (a tiled latent) in
  Chromium ran in a 64-bit memory of 4.98 GB in 284.7 s, longest frame 16.7
  ms. The price before the run, from the stated rates, was 277 s.
- **Prices.** A price made from a run's own rates repeats that run within
  3% on the same workers.
- **The frame rule as it was first built, over five chains in one page**
  (Firefox, handed over, over ports; the count then followed the longest
  wait, {ref}`compute-record-frames` has today's rule): 6 workers (142 ms) → 3 (43 ms,
  40 ms) → 4 (108 ms) → 2 (41 ms). The cost is time: 7.3 s at 6 workers,
  9.0 s at 3, 11.5 s at 2.

What an engine grants (Playwright's builds of 2026-11-15): one `ArrayBuffer`
or `SharedArrayBuffer` of 8 GiB in Chromium and 16 GiB in Firefox and
WebKit; a 32-bit `WebAssembly.Memory` of 2^32 bytes in all three; a 64-bit
one was granted to 16 GiB in all three. The code assumes none of these.

**Stream delivery** (2026-11-16, one filler and W members outside the engine,
one Suo traversal of 43,691,461 entries, 333 MiB of minor indices and values;
members doing 60 multiply-adds an entry, a stand-in for PCA's product; 16 MiB
slots, 2 slots; ms for the traversal):

| Engine (load) | W | Shared | Handed over | The relay's share |
| --- | --- | --- | --- | --- |
| Chromium (6.2–7.2) | 4 | 681 | 744 | 8 % |
| Chromium | 6 | 483 | 526 | 8 % |
| Chromium | 8 | 482 | 511 | 6 % |
| Firefox (9.3–10.7) | 6 | 704 | 671 | none |
| Firefox | 8 | 642 | 696 | 8 % |
| WebKit (8.7–8.8) | 6 | 354 | 389 | 9 % |
| WebKit | 8 | 372 | 383 | 3 % |

No page frame passed 50 ms in any engine or configuration (the longest 33 ms
in Chromium, 17 in Firefox, 22 in WebKit). Slot size, delivery only, shared, W
= 6: Chromium 38 / 45 / 103 ms at 4 / 16 / 64 MiB, Firefox 67 / 54 / 115, WebKit
37 / 54 / 136; the first block's stall grows with the slot (6–12 ms at 4 MiB,
20–40 at 16, 80–120 at 64). A port from the filler to the first member (the
input feed of wave 0) was the slowest feed in Firefox: 188–237 ms against
88–115 for the page relay.

**Handed-over members by cells** (2026-11-17, a PCA prototype at eight Krylov
steps, picked files; total seconds, the first member's wait for the others'
per-row state in parentheses):

| Source | Engine | W = 2 | W = 4 | W = 6 | W = 8 |
| --- | --- | --- | --- | --- | --- |
| Suo, CSR copy | Chromium | 40.4 (0.7) | 24.2 (0.9) | 21.3 (2.0) | 21.7 (3.8) |
| | Firefox | 49.1 (0.5) | 31.6 (1.2) | 34.1 (1.0) | 37.0 (1.9) |
| | WebKit | 37.8 (2.3) | 32.6 (4.9) | 32.3 (7.5) | 33.8 (10.1) |
| PBMC `.h5` | Chromium | 9.5 (0.1) | 9.0 (0.1) | 9.5 (0.3) | 9.8 (0.7) |
| | Firefox | 14.1 (0.2) | 15.1 (0.2) | 20.2 (0.3) | 20.7 (0.5) |
| | WebKit | 8.3 (0.1) | 8.2 (0.1) | 9.1 (0.3) | 9.3 (0.4) |

**The core split** (the same prototype, shared memory, picked files; total
seconds and the page's longest frame in ms, for W gang members and D decode
workers):

| Source | Engine | (8, 8) | (6, 2) | (5, 3) | (4, 4) | (2, 6) |
| --- | --- | --- | --- | --- | --- | --- |
| Suo CSC | Chromium | 18.5 (17) | 18.7 (17) | 20.6 (17) | 23.2 (17) | 40.7 (17) |
| | Firefox | 25.0 (24) | 29.6 (36) | 26.7 (22) | 30.2 (20) | 51.6 (31) |
| | WebKit | 31.5 (54) | 27.9 (44) | 26.9 (38) | 26.8 (73) | 38.3 (52) |
| PBMC | Chromium | 6.4 (17) | 7.1 (17) | 6.7 (17) | 6.6 (17) | 7.8 (17) |
| | Firefox | 10.3 (23) | 18.5 (23) | 15.0 (17) | 12.0 (17) | 11.8 (17) |
| | WebKit | 5.2 (25) | 5.7 (29) | 5.3 (25) | 5.2 (24) | 6.3 (37) |

The worst case over the six cells against each cell's best: (8, 8) +17 %
(WebKit, Suo), (4, 4) +25 %, (5, 3) +46 %, (6, 2) +80 % (Firefox, PBMC).
WebKit's picked folders pass 50 ms under every pair: its read path's defect
({ref}`compute-record-frames`), not the split's. On `matrix-totals` (a
read-bound program) the change was 13 % faster on the PBMC on shared memory, 6
% handed over, and level to 3 % faster on Suo ({ref}`compute-record-pass`).

**A stream held resident** (2026-11-17, PCA at ten Krylov steps, 50
components, 4,000 selected genes, through the product's path; Chromium,
alone among heavy jobs; picked sources, the second of two runs; the room at
the start 8,192 MB. "Re-read, same room": two slots with the full room; "room
lowered": the working set raised until the plan, on the same workers, no
longer holds the stream):

| Source | Transport | W | Held, s | Re-read, same room, s | Saved | Re-read, room lowered, s | Held MB (chain peak MB) | Load (held / same / lowered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PBMC `.h5` | shared | 8 | 5.5 | 8.5 | 35 % | 11.5 | 207 (248) | 3.6 / 8.9 / 4.6 |
| PBMC `.h5` | shared | 2 | 9.6 | 10.2 | 6 % | 13.2 | 207 (248) | 5.4 / 14.3 / 5.7 |
| PBMC `.h5` | handed | 8 | 5.8 | 9.4 | 38 % | 12.0 | 1,659 (1,984) | 5.6 / 11.4 / 7.1 |
| PBMC `.h5` | handed | 2 | 10.1 | 10.0 | −1 % | 13.5 | 415 (496) | 8.9 / 18.3 / 9.3 |
| Suo folder | shared | 8 | 24.4 | 34.8 | 30 % | 56.1 | 224 (642) | 7.2 / 14.0 / 10.0 |
| Suo folder | shared | 2 | 66.7 | 68.3 | 2 % | 67.7 | 224 (642) | 13.8 / 25.6 / 10.1 |
| Suo folder | handed | 8 | 38.4 | 47.4 | 19 % | 68.4 | 1,792 (5,139) | 6.8 / 7.5 / 8.6 |
| Suo folder | handed | 2 | 71.2 | 73.3 | 3 % | 75.6 | 448 (1,285) | 15.1 / 17.4 / 8.1 |

One digest a source over all 24 runs, held or re-read, both transports, 8 and
2 workers. What is left after a run: the `compute` part 0 after every run, the
kept arena 0 after every held run. Frames: 17 ms everywhere the stream was
held. A room lowered is slower than the same plan at the full room though both
re-read: with less room the reader's caches give way to the working set.

**What lets go of a buffer** (2026-11-18, Chromium, an isolated page, a 512
MB random-filled `SharedArrayBuffer`): made by the page and posted to a
worker, both then letting it go, it stayed resident for the 20 s watched (783
MB renderer); made by a worker and posted to another over a port the page made,
the page never holding it, ending the two workers gave it back at once
(renderer 793 → 283 MB). An idle page collects nothing, and nothing a script
does makes another thread collect. The page's own measurement
(`performance.measureUserAgentSpecificMemory`, the full Chromium only) took 15
to 16 s and answered after a collection (783 → 276 MB): it finds no let-go
arena because it collects one first. A kept arena reused saves no time (a
worker, medians of five): a new arena written once took 5, 49, 63 and 102 ms
at 64, 256, 512 and 1,024 MB, clearing a kept one 23, 89, 176 and 357 ms (load
48 to 69; the comparison, not the figures, is the finding).

What ending the gang at every close costs (every example of every kernel
program run back to back, one chain each, 65 chains, medians; load 16 to 29
before, 20 to 53 after):

| Engine, workers from | Shared before | Shared after | Handed before | Handed after |
| --- | --- | --- | --- | --- |
| Chromium, bundle | 4 ms | 53 ms | 50 ms | 51 ms |
| Firefox, bundle | 6 ms | 90 ms | 91 ms | 106 ms |
| WebKit, bundle | 2 ms | 43 ms | 47 ms | 48 ms |
| Chromium, sources | 3 ms | 453 ms | 318 ms | 401 ms |
| Firefox, sources | 7 ms | 1,241 ms | 1,563 ms | 2,072 ms |
| WebKit, sources | 3 ms | 108 ms | 106 ms | 103 ms |

A deployed page starts its workers from the bundle. From the sources Firefox
paid about a second a chain, which the workers' loading only what they run
then took to 0.12 s (2026-11-18, every example on one worker and on eight;
time outside the runs, a chain):

| | One worker | Eight workers |
| --- | --- | --- |
| Firefox, sources, handed (before) | 114 ms | 757 ms |
| Firefox, sources, shared (before) | 94 ms | 891 ms |
| Firefox, bundle, handed (before) | 23 ms | 39 ms |
| Chromium, sources, handed (before) | 51 ms | 185 ms |
| Firefox, sources, handed, analysis code with its first task | 57 ms | 280 ms |
| Firefox, sources, handed, the run's program alone as well | 44 ms | 121 ms |

**The page's share of the relay** (2026-11-18). What drives the page's
collections (a bare page, 8 workers in a ring, every message passed on by the
page as the gang's are, Chromium's trace of the page's main thread):

| Passed in about 45 to 63 s | Messages | Full collections (by the allocation limit) | Longest |
| --- | --- | --- | --- |
| 16 bytes a message | 40,000 | 4 (0) | 4 ms |
| 22 GiB in 34 MiB buffers | 664 | 73 (72) | 2 ms |
| 22 GiB in 1 MiB buffers | 22,400 | 3 (0) | 2 ms |

Handed PCA on Suo through the product (Chromium, 8 members, 50 components of
the deviance's 4,000 genes; the page's messages counted by kind as it passes
them, its main thread traced):

| | Before | After |
| --- | --- | --- |
| Bytes the page passed | 290.9 GiB (ring 281.3, partials with buffers given back 6.8) | 24.4 GiB (ring 21.5: the rows' share, 1.9 GiB a share) |
| Messages the page passed | 40,608 | 60,344 |
| Longest buffer it passed | 34 MB (a share of the rows) | 1 MiB |
| Full collections on the page, by the allocation limit | 255 (252), 589 ms in all | 9 (0), 42 ms in all, longest 11 ms |
| PCA, s (load) | 46.0 (16.7) | 42.6 (10.7) |

QC metrics passes 2.7 GB (the stream's pieces, 1 MiB each already) with 2
collections before and after; gene selection's ring went from 1.3 GB to 87 MB.
The fold (below) later took the rows' share out of PCA. The relay's frames in
three engines with 16 MB and 1 MiB pieces are in {ref}`compute-record-frames`.

**Each member's share** (2026-11-18). Bytes of stream pieces the page passed to
each of three members on handed-over buffers, every block of a traversal held
(`toy-pass`; small toy blocks, where one member's run of genes covers most of
the toy's few genes; on Suo's PCA by genes each member holds about a quarter of
a block):

| | Blocks' bytes | Before: to members 0, 1, 2 | After: to members 0, 1, 2 |
| --- | --- | --- | --- |
| By rows | 11,796 | 11,796 each | 5,732, 11,796, 4,860 |
| By genes | 10,856 | 10,856 each | 5,504, 9,424, 4,592 |

Handed Suo PCA's count fell from 6.58 to 4.61 GB (priced 6.68 → 4.79) and the
browser's resident peak with it, though the peak still followed the machine:
with other sessions' memory in use the system kept fewer of the arenas' pages
resident and the peak held 5 GiB in all ten runs; on a quieter machine PCA's
growth came close to what it holds and the peak passed 5 GiB in ten of eleven.
That is why the bar is the count ({ref}`compute-record-budgets`).

**What the browser holds between Prepare's steps** (2026-11-19, Chromium, Suo
handed over). The browser's resident memory when PCA starts was 1.1 to 1.2 GiB
above what it held after the opening. Measured by process with macOS
`footprint` and Chrome's account of each allocator, right after gene
selection's second run:

| | Renderer resident | Footprint (held) | Reclaimable |
| --- | --- | --- | --- |
| After the opening | 717 MB | 542 MB | 92 MB |
| When PCA starts | 1,823 MB | 990 MB | 726 MB |
| 15 s later, the idle workers ended | 1,533 MB | 554 MB | 870 MB |
| Shared memory, when PCA starts | 1,680 MB | 900 MB | 684 MB |

- About 0.6 GB is pages the allocator gave back (`MADV_FREE_REUSABLE`), which
  macOS keeps resident until it needs memory: the footprint leaves them out,
  the resident size counts them. They come from small buffers many of which
  were alive at once and then let go (decoded chunks the reader keeps and lets
  go as a run takes their room, pieces, the small buffers of ended workers). A
  test page shows it: 600 buffers of 900 KiB held in a worker, then the worker
  ended, leave 535 MB reclaimable and 622 MB resident; a new worker's 800 MiB
  buffer does not reuse them (resident 1,428 MB), while 600 new small buffers
  do.
- About 0.2 GB is the test's own: Playwright enables the DevTools network
  domain on every worker, and the reader worker's agent keeps up to 200 MB of
  response bodies. No visitor's browser holds it.
- The rest is what the next step uses (the gang's fresh workers, the decode
  workers within their idle lifetime) and the reader's caches the model counts.
  After the idle workers end, the footprint is back to idle (554 against 542
  MB): the page holds nothing it does not count.
- A real leak: during seurat_v3's gene selection each member's array buffers
  grew from 8 to 60 MB and passed the model's count (0.47 to 0.63 GiB held
  against 0.40); a collection on one member freed 25.8 of its 73.6 MB. The
  loess fit made its QR arrays for every point ({ref}`compute-record-numerics`);
  with its work in scratch the gang held 0.37 GiB against 0.40 counted.
- A worker's heap is given back 10 to 30 s after `terminate()`, and a new
  worker reuses those pages: Prepare's chains end their gang and start a new
  one, and nothing is held twice.

**Declared scratch and sends** (2026-11-19, Chromium, the scale spec alone, the
one-minute load 3.9 at the start and 6.7 when the handed test started):

| Suo, handed | Before | After |
| --- | --- | --- |
| PCA counted (gang + reads), GiB | 4.94 | 4.38 |
| PCA, the gang's count / its workers' held peak, GiB | 4.75 / 3.91 | 4.19 / 3.88 |
| QC metrics counted, GiB | 1.26–1.29 | 1.19 |
| Neighbors counted, GiB | 4.71–4.72 | 4.06 |
| PCA time | 34.3 s | 34.5 s |

PCA's count fell by the predicted 0.56 GiB; neighbors' pieces under way are
counted as its two largest steps, not as twice its every writable buffer.
Shared Suo: PCA counted 0.91 GiB (bar 3), every step's time unchanged. Every
example of every program under every cut gives the digest it gave before (221
runs), and the eigen work gives the old bits on 48 matrices (sizes 0 to 160;
random, integer, zero rows, equal values), fresh, reused and in place.

**No array made in a phase** (2026-11-19, Chromium, Suo, the integration tree
and the change in turn, three runs each, alone, load 4 to 9): every step's
median within 3 % and within the spread of the runs (QC metrics 2.65 → 2.71 s
shared, gene selection 4.74 → 4.68, UMAP 39.3 → 39.8, Leiden 7.89 → 7.69; handed
alike), every result's digests the same on both transports. The arrays were
small and few per call; what changed is that they are counted, made once and
given back. The scratch added is under 0.2 MB at Suo's size.

**The fold** (2026-11-19, Chromium, Suo's handed Prepare, alone; system
counters sampled every 250 ms):

| | Before (2 runs) | The fold (10 runs) |
| --- | --- | --- |
| PCA (median) | 34.0 s | 30.3 s |
| Bytes the page passed between workers during PCA | 24.1 GB | 3.4 GB |
| Messages the page passed during PCA | 60 thousand | 141 thousand |
| Pages zero-filled during PCA | 9.1 GB | 4.2 to 4.8 GB |
| Most pages compressed in 250 ms | 95,000 to 138,000 | 1,800 to 59,000 |
| Most a page task waited, any step | 2.8, 20.5 ms | 2.6 to 10.0 ms |
| Longest frame, any step | 17 ms | 17 ms (once 33 ms) |

A fold's pipeline fills and drains once a call, and its tiles are small
messages (a gene unit's `l` columns); that cost is less than the share it
replaces. Shared memory (3 runs): PCA 26.7 s, every frame 17 ms.

**Values made once, in place** (2026-11-19, Chromium, the scale spec's Prepare
alone, 3 runs a transport interleaved, each batch started at a one-minute load
under 4):

| | Before | After | Change (medians) |
| --- | --- | --- | --- |
| Shared PCA, s | 31.1, 30.7, 31.7 | 26.5, 26.5, 27.4 | −15 % |
| Handed PCA, s | 38.2, 38.7, 41.5 | 33.5, 33.5, 33.2 | −13 % |
| Shared PCA counted (bar 3 GiB) | 0.90–0.91 GiB | 0.90–0.91 GiB | none |
| Handed PCA counted (bar 5 GiB) | 4.91 GiB | 4.91 GiB | none |
| Handed: the gang's workers held / counted | 3.89 / 4.72 GiB | 4.00–4.09 / 4.72 GiB | held ≤ counted |

Every pass program's examples under every cut, in one thread, reversed and
guarded, and on node gangs of 3 on both transports, give one digest before and
after; PCA's `values` ran in 54 of the cuts' runs. Before this, two other ways
of making each value fewer times were measured and dropped (Tried and
reverted): once a block on every traversal (one worker, the PBMC's PCA 49.0 →
41.9 s; eight workers, three interleaved pairs, 10.8, 10.9, 11.2 s → 11.5,
12.3, 12.3 s), and in a buffer of their own held for the run (Suo's shared PCA
17 to 23 % faster, +0.16 GB counted, the step's browser peak past 3 GiB in 2
of 5 runs).

**The gang's garbage** (2026-11-21; WebKit of Playwright's build with no driver
attached, the page driving itself, Suo; macOS `heap`, `sample`, `vm_stat` and
the footprint each second). The scale spec saw WebKit's content process grow from 0.88 to
2.81 GiB through a 36 s shared PCA, all of it "WebKit malloc" (254 MB to 2,193
MB dirty), with steps of 160 to 190 MB where the frames were long, and given
back within half a second of the gang's workers ending:

1. **It is the members' JavaScript heaps.** With WebKit's allocator off
   (`Malloc=1`, passed to the content process as `__XPC_Malloc`), `heap` finds the
   growth in 16 KB blocks, JavaScriptCore's heap blocks: 3,709 when PCA starts,
   34,190 after 15 s, 60,257 after 28 s (0.88 GB more), gone when the workers end.
2. **JavaScriptCore does not collect them.** In WebKit's own shell (`jsc`), a
   thread posted a 1 GiB `SharedArrayBuffer` ran 5 million small allocations with
   no collection and reported a heap of 1,024 MiB; with an 8-byte one, two
   collections. In WebKit, four workers making the same garbage grew the
   footprint by 30 MiB/s, linearly, holding a 1 GiB buffer, and stayed at 55 MiB
   holding none.
3. **What it made.** A PCA on Suo runs 665,000 to 684,000 units a member (6
   members); about 300 bytes of garbage a unit gives the 1.2 GB. On handed-over
   buffers each unit's writes were gathered in fresh arrays and joined: about 1.6
   KB a unit (Node's count).
4. **What it cost.** The growth paged the machine (about 60 MB free), and PCA's
   frames of 104 to 231 ms fell on its steps.

After the change, the same shared Prepare, three runs alone: PCA 31.1 to 34.5 s,
its longest frame 23 to 25 ms (every step's at most 37 ms), the footprint back
within 0.04 GiB of where it was before PCA one second after it; "WebKit malloc"
grows about 11 MB/s through PCA instead of 47. Chromium (PCA 34.5 s shared, 33.2
s handed, every frame 17 ms, alone) and Firefox (shared) pass their rows, and a
Node gang of two members takes the same time before and after.
`numerics-held-memory-contract` runs `toy-units` (320,000 units a run, its
declarations made once) on gangs of 1 and 3 over both transports and holds what
the members' heaps allocate (V8's `total_allocated_bytes`, the members' clock
stopped) under 32 bytes a unit, what an empty array or an object of one field
takes: before the change 276 to 439 bytes a unit on shared memory and 1,648 to
1,674 handed over. The least of up to 50 runs decides, the first under the bound
being enough. What a member makes for each unit it makes in every run; V8 boxes
the numbers of code it has not optimized yet, 65 to 400 bytes a unit by the gang
and the transport, and optimizes beside the thread, after as many runs as the
machine takes. Once it has, 1 to 9 bytes a unit are left. `toy-units` is one of
the compared toys, so a member that sends its lists on early is compared byte
for byte with one thread, on 1 to 8 workers over both transports.

**The handed gang's memory in WebKit** (2026-11-21; the same driverless
harness, Suo, handed, gene selection then PCA):

1. **The memory after PCA is held by WebKit's allocator, free inside it.** 0.77
   GiB before PCA, 2.15 GiB from 1 s to 60 s after it ("WebKit malloc" 1,657 MB
   dirty for two minutes). A second PCA 30 s later reuses those pages (the
   footprint does not grow) and, one second after it ends, the footprint is back
   to 0.82 GiB.
2. **What brings it on is the first time a process writes that much memory, not
   the app's pattern.** One page thread writing a 2.8 GB `ArrayBuffer` and giving
   it back (`transfer(0)`) keeps 2.06 GB; eight workers with 350 MB arenas
   (`ArrayBuffer`, `SharedArrayBuffer` or `WebAssembly.Memory`) keep 2.25 to 2.8 GB
   after they are ended; the second and third rounds give everything back within
   a second; arenas of which one page in eight is written keep nothing; the
   handed path's pieces alone (made by one thread, given back by another,
   through the page, 2,400 to 3,000 of 320 KiB to 1 MiB) keep nothing; under the
   system allocator (`Malloc=1`) nothing is kept, ever. JavaScriptCore moves a
   transferred buffer's bytes (it copies only one that cannot be detached), and
   the allocator reuses what another thread freed.
3. **PCA's long frames are WebKit's answer to its process limit.** The WebContent
   process has a kernel ActiveSoft limit of 2,048 MB. In 3 of 3 runs the longest
   frame (164 to 193 ms) spans the kernel's `exceeded mem limit: ActiveSoft 2048
   MB` line, and each run's other long frame (66 to 82 ms) falls within 0.1 s of
   a memory-pressure notification; `sample` puts the page's main thread in
   WebKit's memory-pressure handler (`releaseMemory`, `logMemoryStatistics`) and
   full collections there, not in the app's work. Under the system allocator the
   same run also had frames of 76 to 242 ms (its footprint rose 1.1 GB through
   PCA): the frames follow how far the footprint goes, not the allocator alone.
4. **Through PCA the footprint grows by the members' JavaScript heaps**: under the
   system allocator 3,397 heap blocks of 16 KB when PCA starts, 13,990 at 12 s,
   30,068 at 24 s, 3,402 once the workers end, and 75,388 `WebCore::MessageEvent`s
   alive at 24 s: the members keep every message they received.

| | PCA | longest frame | footprint before PCA → 30 s after |
| --- | --- | --- | --- |
| before the tile was its message (3 runs) | 40.9, 42.2, 44.6 s | 164, 193, 188 ms | 0.77 → 2.15, 0.81 → 2.08, 0.85 → 1.94 (4 s) GiB |
| after (3 runs) | 32.9, 32.2, 32.2 s | 113, 130, 118 ms | 0.79 → 1.31, 0.78 → 1.89, 0.83 → 1.82 GiB |

Load 14 to 19 both times. The longest frame still spans the kernel's limit line
in each run (WebKit's handler); a second PCA in the same page, past the limit
already, takes 32.5 to 33.8 s with frames of 58 to 89 ms and leaves the
footprint at 0.73 to 0.86 GiB. Chromium, alone, passes Prepare on both
transports (PCA 26.8 s shared and 30.1 s handed, every frame at most 33 ms),
with the determinism records unchanged.

**What a handed member keeps** (2026-11-21; the same harness under the system
allocator, so `heap` names what grows):

| | 16 KB blocks, PCA's start → 24 s in | `MessageEvent`s alive at 24 s | PCA | longest frame |
| --- | --- | --- | --- | --- |
| before (3 runs) | +376, +388, +391 MB | 67,202 to 69,590 | 33.6 to 33.8 s | 130 to 241 ms |
| `genes`' unit without its two arrays (1 run) | +136 MB | 72,459 | 33.7 s | 106 ms |
| after the groups and the two-message exchange (3 runs) | +90, +99, +104 MB | 27,241 to 30,310 | 30.3 to 33.4 s | 91 to 99 ms |

Each received message leaves its event and its data in a member that collects
nothing: about 1.9 KB of heap blocks and 0.6 KB of small allocations each. In
Node a middle member allocated 2.5 to 2.8 KB a tile of a run of folds with a
message a tile, and 16 to 409 bytes with the groups. At Suo's size a call's 64
tiles go down in 28 groups a hop on 8 members, 12 on 4. Chromium, alone: handed
Prepare passes with PCA 27.4 s (30.1 before on this machine), every frame 17 ms;
the determinism records are unchanged, byte for byte, in Chromium, Firefox and
WebKit.

**A unit makes nothing, measured** (2026-11-21). JavaScriptCore's shell
(`--logGC=1`), every example of every program in every orientation its cut
reads, inline: each unit of one phase (or each of its declarations) run more
times over the arena and partials as it found them, the slope of the
collector's count over the extra runs. Each extra run starts from the unit's
own state (a unit run again over what its first run wrote is not idempotent:
neighbor-weights' `inFill` ran away), and the slope is taken between 2 and 2 + X
extra runs, X × runs ≥ 4,000 (a slope from 0 extra runs counts what the VM
keeps once on a code path's first extra run, 100 to 300 KB: neighbor-exact's
`search` read 2.1 MB at 3, 9, 27 and 81 extra runs alike).

| Phases above 8 bytes a unit run (of 92) | bodies, JIT | bodies, interpreter | declarations, JIT | declarations, interpreter |
| --- | --- | --- | --- | --- |
| before | 84 | 79 | 87 | 86 |
| after | 31 | 4 | 3 | 1 |

The interpreter (`--useJIT=false`) removes nothing a unit makes and boxes no
double, so its count is what the code makes in any tier; the JIT's count adds
what it makes as it compiles (after: 20 to 35 bytes a run of PCA's per-call
phases, 0 in the interpreter; neighbor-exact's `search`, 85 with the JIT, 0.4
without). The five phases still above 8 in the interpreter (hvg-pass `fit` 87,
QC `flags` 51 and `logit` 51, UMAP `epoch` 48, PCA `eigen`'s declarations 12.5)
each step once, by 200 to 350 KB, between the second and a later number of
extra runs, and are flat beyond (`logit` at 2, 102, 402, 1,602 and 3,202 extra
runs: 3,479, 3,479, 3,680, 3,677, 3,676 KB): what the VM keeps once on a path's
first runs, not a unit run's. Every phase of every program makes nothing a unit
run. The largest before (bytes a unit run, interpreter): latent-columns `copy`
144,880 (a view a row), hvg-pass `fit` 27,411 (loess's scratch object, options
and views, a QR's answer a point), neighbor-exact `search` 16,390 (two views a
row), neighbor-search `orderTop` 10,903 and `trees` 9,330 (node objects of the
top levels, a generator), QC `place` 5,963 (the outputs' arrays and names),
hvg-select `combine` 4,706 (key objects and a comparator), neighbor-search
`recall` 2,736, leiden `iterate` 1,309, PCA `eigen` 1,104 and `start` 1,007, UMAP
`solve` 967; most others 96 (one destructured pair); declarations 50 to 640
bytes a unit (their arrays).

WebKit, bare (the harness of "The gang's garbage"), Suo, gene selection then
PCA on handed-over buffers, the system allocator, `heap` at 0, 12 and 24 s of
PCA (JavaScriptCore's heap blocks are its 16 KB nodes):

| Run | 16 KB blocks 0 s → 24 s | `MessageEvent`s at 24 s | PCA | longest frame | footprint before → after PCA | held beyond the model |
| --- | --- | --- | --- | --- | --- | --- |
| before, 1 | 3,688 → 9,745 (+95 MB) | 28,015 | 31.3 s | 85 ms | 0.70 → 0.76 GiB | 145 MB |
| before, 2 | 3,196 → 9,674 (+101 MB) | 28,300 | 31.5 s | 83 ms | 0.70 → 0.77 GiB | 141 MB |
| before, 3 | 3,205 → 9,677 (+101 MB) | 30,325 | 30.9 s | 101 ms | 0.68 → 0.88 GiB | 283 MB |
| after, 1 | 4,067 → 5,824 (+27 MB) | 21,643 | 33.9 s | 99 ms | 0.79 → 0.76 GiB | 41 MB |
| after, 2 | 3,566 → 5,282 (+27 MB) | 19,863 | 32.3 s | 106 ms | 0.75 → 0.97 GiB | 320 MB |
| after, 3 | 3,310 → 6,785 (+54 MB) | 29,986 | 30.1 s | 91 ms | 0.68 → 0.85 GiB | 250 MB |

The heap blocks the members keep through 24 s of a handed PCA fall from 95–101
MB to 27–54 MB. What is left grows with the `MessageEvent`s alive (about 1.9 KB
of blocks each, 20,000 to 30,000 at 24 s): the messages, not the units. The
footprint right after PCA varies from run to run before and after (0.76 to
0.97 GiB, system allocator): the small-malloc zone of the content process keeps
freed pages in some runs (after, 2: its dirty small pages grew 100 MB at 20 s
of PCA and stayed, while the malloc nodes grew 15 MB). PCA's time in WebKit is
no budget here (loads 6 to 13).

Chromium, handed Prepare from Suo, alone (`HEAVY_ALONE=1`, `HEAVY_LOAD=8`,
loads 7 to 9 at the start), before and after by turns (ms; before six runs,
after five):

| Step | before | median | after | median |
| --- | --- | --- | --- | --- |
| qc | 3,376 2,842 2,756 2,822 2,767 2,803 | 2,813 | 2,872 2,889 2,914 2,977 2,835 | 2,889 |
| flags | 154 149 151 154 141 149 | 150 | 144 156 162 147 149 | 149 |
| hvg | 5,335 5,322 5,211 5,017 5,123 5,352 | 5,267 | 5,047 5,145 5,349 5,376 5,202 | 5,202 |
| hvgV3 | 2,599 2,654 2,600 2,483 2,640 2,655 | 2,620 | 2,469 2,447 2,535 2,616 2,545 | 2,535 |
| pca | 27,896 27,703 27,318 27,406 27,331 29,630 | 27,555 | 27,827 27,740 28,079 27,843 28,847 | 27,843 |
| neighbors | 14,058 13,808 13,669 14,060 14,057 15,055 | 14,058 | 14,456 13,991 16,157 14,308 15,053 | 14,456 |

A sixth run after, beside a JavaScriptCore shell, is left out (its PCA 30,352,
neighbours 14,796). Every result is the same in every run. The medians of QC
(+2.7 %), PCA (+1.0 %) and the neighbours (+2.8 %) are above the earlier ones,
the gene selections' below (−1.2 %, −3.2 %), each within the spread of its own
runs. The same code timed in Node holds them equal: the neighbour search and
the graph's weights inline on 150,000 cells (18.9–19.1 s and 1.36–1.38 s before and
after, three runs each by turns) and on a gang of eight handed over on 400,000
cells (19.9–20.7 s, every phase within 3 % on member 0); QC inline by cells on
300,000 × 3,000 (5.9–6.2 s). QC's `place` alone (562,000 rows, 40 genes) was 8
ms slower with its numbers staged; written straight to the outputs it is 565
against 563 ms. Every example of every app program and toy, both orientations,
2 and 64 slots, inline, guarded and not (159 runs), gives the same bytes and
summary before and after, and the determinism spec's record is the same in
Chromium, Firefox and WebKit.

**The engine's contract tests, waiting on events** (Node 26.11.1, load 19 to
23, three runs each, the file alone): `numerics-engine-contract` 1.64–2.11 s
before, 1.23–1.26 s after; `kernel-run-contract` 4.82–6.87 s before, 4.11–4.40
s after.

**The price by runs** (Chromium, alone, shared memory; from dispatch to the
result landed). The engine's parts, from every program's examples run three
times each through the page's pool: on shared memory a run of one call took
0.21 ms beside its stated count part (the median of 3,340 phase runs, load
8.7 → 18) and a call 0.039 ms; handed over 0.69 and 0.29 ms (load 7.2); on the
page's own runs of Pancreas and Suo, a run of one call 0.49 ms and a call
0.04–0.09 ms. Stated: shared 0.45 ms a run and 0.045 ms a call, handed over
1.05 and 0.29 ms. One browser ran eight computations on Pancreas, then opened
Suo and ran eight, and another the other way round (load 7.3–12.5); the price
over the time, before (the price by rates) and after:

| Run | Pancreas, before → after | Suo, before → after |
| --- | --- | --- |
| Density 2D | 0.42–0.48 → 0.45–0.51 | 0.41–1.33 → 0.42–0.56 |
| Density 2D by group | 1.17–1.27 → 1.18–1.20 | 1.50–1.68 → 0.77–1.14 |
| Density 3D | 1.63–2.05 → 0.83–0.93 | 1.51–1.87 → 1.06–1.08 |
| Density 3D by group | 3.54–4.24 → 1.44–1.87 | 3.76–4.43 → 2.07–2.19 |
| DPT, its map made first | 0.79–0.80 → 0.90–1.05 | 1.27–1.83 → 1.28–1.43 |
| DPT on the kept map | 1.22–1.32 → 1.27–1.28 | 1.14–1.16 → 1.12–1.14 |
| UMAP | 0.73 and 20.38 (after Suo) → 0.78–0.93 | 0.82–1.18 → 0.78–1.06 |
| UMAP again | → 1.00–1.02 | → 0.95–1.03 |

Outside twice its time after: the first computation on each page (0.42–0.56;
the same before, and older: Known limits) and the density by cell type at Suo
(2.07–2.19, Known limits). Replayed over the density's runs at Suo in three
orders (Node, gangs of 8, load 15–32), the price by rates was 7.0–26 times off
at worst, a part a call and a count fitted a phase 6.5–9.5, the runs ordered by
stated time with the ratio interpolated geometrically 3.1–5.5 (the phases
alone, before the run's own parts beside them).

**A fresh page's price** (Chromium, alone; the device holds `kernelRuns` at
null, so every price is the stated one; load 3.8–11.7). Before the parts a
member and a partial value and the rates taken from the page, ForceAtlas2 at
Pancreas on 2 handed-over workers was priced 6.7 times its time (10.75 s for
1.61 s; the tree's front alone 6.1 s of it, a one-unit phase priced as the
gang's time times the gang) and t-SNE at Suo on 2 handed-over workers 4.17
times; after, every case of the wave's methods at Pancreas and Suo, on 2, 4 and
8 workers and both transports, was within 0.61 to 1.71 of its time but the
density over every cell in 2D at Suo handed over (0.46: the first computation
on the page, above). At Suo after: t-SNE with its neighbors made first 0.96
(shared) and 1.03 (2 handed), ForceAtlas2 2D 1.03 and 3D 0.97 to 0.98, the
density 3D by cell type 0.95 (shared) and 0.99 (handed).

**The share rule with memory** (wave 3). The share check's price (Node, `holdMachine({cores: 8})`, 50 columns, the grid of `compute-methods-contract`; seconds,
the bytes held at the peak, the workers), t-SNE with its own neighbors (k = 91) at 400,000 cells in the allowance of an
8 GiB device (4 GiB):

| Share | Handed over, before | Handed over, after | Shared, before and after |
|---|---|---|---|
| 10% | 21.3 s, 2.35 GB, 6 | 106.4 s, 0.37 GB, 1 | 14.4 s, 0.37 GB, 6 |
| 25% | 47.3 s, 4.11 GB, 4 | 179.4 s, 0.92 GB, 1 | 26.8 s, 0.92 GB, 6 |
| 50% | 312.1 s, 1.80 GB, 1 | 312.1 s, 1.80 GB, 1 | 48.5 s, 1.80 GB, 6 |
| 100% | 565.9 s, 3.57 GB, 1 | 565.9 s, 3.57 GB, 1 | 90.9 s, 3.57 GB, 6 |

Palantir there, handed over: 25% 19.0 s 3.56 GB and 50% 47.3 s 2.82 GB on 6 workers (its waypoints' distances held at
25%, spilled at 50%) before; 27.5 s 1.61 GB and 53.9 s 2.37 GB on 5 (every cell's plan: 5 workers, the distances
spilled) after. Before the rule the check found 107 shares priced above a larger one over its grid (165 on the methods of wave 3's
later merges) (two transports;
rooms of 4 GiB, 2 GiB and 512 MiB; 7,000, 60,000 and 400,000 cells; counts or not, 2 or 3 dimensions); after, none.

On the check's planted shape at Suo's size (561,947 cells, 24 columns; its t-SNE
needs 4.95 GB on every cell, where Suo's own is priced at 2.49 GiB in the page): in the allowance of a 16 GiB device
(Chromium on the reference machine) no plan on shared memory changes, and handed over t-SNE's shares take every cell's
one worker (10%, 25%, 50%: 120.5, 221.2, 392.4 s; 0.50, 1.25, 2.49 GB). In a 4 GiB allowance (a browser that reports
no device memory) every cell of that t-SNE fits on no number of workers, so its shares are planned as they are alone:
on shared memory 16.8, 33.4, 61.4 s on 6 workers (0.50, 1.25, 2.49 GB), as fast as before the rule (under the strict
rule alone they took 95.4, 193.6, 359.2 s on 1); handed over 23.7 s 3.27 GB on 6, 111.6 s 3.27 GB on 2 and 392.4 s
2.49 GB on 1 (the 25% share holds 0.78 GB more than the 50%: the exception). Handed over in that room, PCA's and the
neighbors' shares no longer hold the matrix every cell's plan cannot (10% to 50% 1.3 to 1.4 times the time), and the
trajectory's shares take every cell's 4 or 5 workers (1.2 to 1.8 times): every cell of those fits on some count.

Over the check's grid (1,152 points: two transports, three rooms, three sizes, four shapes, every method), every cell
fits on no number of workers at 68 points; there a smaller share holds more than the next larger one at 24 pairs, all
handed over (diffusion map, DPT, PAGA, Palantir's diffusion map, t-SNE), by up to 1.08 GB (t-SNE, 400,000 cells in a
2 GiB room: 10% on 5 workers 2.00 GB against 25% on 1 worker 0.92 GB); on shared memory at none.

What planning the whole adds to a price on the page's thread: a few milliseconds (UMAP, t-SNE, Leiden, Palantir at
56,195 cells of Suo's 561,947: 0.5 to 6.0 ms with the whole against 0.3 to 3.6 ms alone).

**What a handed gang holds: a pair, then a graph held by rows** (2026-12-09). Suo's quality rows in Chromium on 8
handed-over workers, one run each: before either (load 9.0 to 8.8), with the pair (7.4 to 8.4, beside other light work)
and with the graph held by rows (alone, 6.6 to 10.4). Every result digest is the same in the three:

| Row | Before: counted / the gang | With the pair | With the graph by rows too | Priced now |
| --- | --- | --- | --- | --- |
| Label propagation, 11 steps and 30 | 6.51 / 6.33 GiB | 4.49 / 4.31 GiB | **3.86 / 3.68 GiB** | 3.87 GiB |
| Condition enrichment | 5.05 GiB (over the 5 GiB bar) | 5.05 GiB | **4.93 GiB** | 4.97 GiB |
| Batch mixing (over the bar by design, Known limits) | 7.86 GiB | 7.86 GiB | **7.48 GiB** | 7.53 GiB |

Label propagation took 14.6 s for 11 steps and 23.6 for 30 before, 8.1 and 17.0 with the pair, 7.6 and 16.1 with both
(priced 12.6 and 16.3); the loads differ, so these times are no measure of the change. The plan in Node (`planChain`,
handed over, a room of 8.59 GB, Suo's cells):

| Chain | Every buffer but a pair's partner whole | The graph by rows |
| --- | --- | --- |
| t-SNE reading a graph of n × 90 entries | 3 workers at most (7.40 GB at 3, 9.28 at 4); a member's arena 1.88 GB | 4 workers (6.53 GB at 3, 8.00 at 4); 1.47 GB |
| t-SNE reading a graph of n × 40 entries, 3 workers | 3.47 GB; 0.87 GB | 3.04 GB; 0.69 GB |
| t-SNE with its neighbors made first | 1 worker; 4.91 GB | 1 worker; 4.10 GB |
| Label propagation, 69 classes, n × 40 entries, 8 workers | 5,259 MB; 561 MB | 4,108 MB; 381 MB, and 22.5 MB of its rows a member (member 0 the whole 180 MB while it sends) |

On Suo's stored graph, label propagation's plan on 8 workers was 6,849 MB before the pair and 4,683 MB with it; a
member's arena 759 MB and 489 MB (the snapshot read 310 MB, its own rows of the other 39 MB, the graph 109 MB, the
per-cell vectors). The pieces an input is sent down the gang in: `graph-order` on t-SNE's planted shape (405 MB of columns),
3 members, had 72.0 MiB under way at once where the plan counted 0.0; under the credit 4.0 MiB, and 4.0 counted.

**A phase a run never calls reads nothing** (2026-12-09; the plan in Node at Suo's shape, `matrix-totals`, a run that sums
no gene): a member's share and what the gang holds, before and after:

| Shape, workers | Share before | Share after | Held before | Held after | Held when every gene is summed |
| --- | --- | --- | --- | --- | --- |
| by genes, 4 | 127.5 MiB | 63.8 MiB | 185.8 MiB | 122.1 MiB | 186.4 MiB |
| by genes, 8 | 127.5 MiB | 63.8 MiB | 237.7 MiB | 173.9 MiB | 238.7 MiB |
| by cells, 4 | 128.7 MiB | 65.6 MiB | 189.8 MiB | 126.7 MiB | 190.3 MiB |
| by cells, 8 | 131.1 MiB | 67.2 MiB | 246.5 MiB | 182.5 MiB | 247.4 MiB |

**The handed-over rates of `graph-eigen`** (2026-12-09, Pancreas, Chromium, gangs of 2 and of 8; nanoseconds a count):
`product` 0.94 and 1.76, `rotate` 0.50 and 1.16, `gram` 0.98 and 1.55, `combine` 0.58 and 11.0, `count` 76 to 268. Stated
before from Node at 8 members: 2.82, 2.1, 1.61, 75.1 and 90.8. A diffusion map on 2 handed-over workers at Pancreas was
priced 3.06 times its time, 1.97 once the pool's start was priced (971 ms for 493, load 7.0), and 1.38 with these rates
(606 for 440, load 7.5); its second run 1.53 (421 for 276).

**A member's own layout, planned** (2026-12-12; the engine's plan, `planChain` handed over, at Suo's shape on the
page's worker counts; a member's own layout simulated by placing what each member needs at each step it runs, first fit
as `chainLayout` places, with outputs through their own step and a linked input at its reader alone; the outputs'
pieces to member 0 counted as a credit window of four 1 MiB pieces a sender). Each cell is the whole the plan holds:

| Row (workers) | Plan | + members' own layouts | + `graph-order` and `ordered-graph` on member 0 alone | Outputs' pieces under a window |
| --- | --- | --- | --- | --- |
| diffusion map (8) | 4.89 GB | 4.72 | 4.72 | 4.92 |
| Palantir with its maps (8) | 5.69 GB | 5.67 | 5.67 | 5.71 |
| t-SNE reading its neighbors (3) | 6.53 GB | 6.42 | 6.83 | 6.22 |
| t-SNE's neighbors made first (4) | 7.92 GB | 7.77 | (no such step) | 7.66 |
| label propagation (8) | 3.94 GB | 3.67 | 3.67 | 3.97 |

A member holds a writer's outputs while the writer runs, and every row's peak is a writer's step: the state and the
outputs of the neighbor weights, the eigen solver's blocks. On one member `ordered-graph` writes t-SNE's P whole into
member 0's arena beside the graph it reads, where on three it is held by rows. The window helps where a call's outputs
are the most it sends (t-SNE's weights), and costs its own pieces elsewhere.

**A call's messages** (2026-12-20; each program alone on planted inputs of Suo's size, 561,947 cells, through the page's
pool; gangs of 34, ForceAtlas2's 20 in Firefox and WebKit; two runs a side, the sides in turn on one node). Seconds of a
run handed over, before and after a call became two messages a member (with the waypoints' rounds and `D`'s shares,
{doc}`16_trajectory_methods`, and the density's scale, {doc}`18_embeddings`); every output is the same bytes:

| Program | Messages | EPYC 9745: Chromium | Firefox | WebKit | Xeon 6248R: Chromium | Firefox | WebKit |
| --- | --- | --- | --- | --- | --- | --- | --- |
| waypoints, 1,200 | 1,352,496 → 10,319 | 17.97 → 0.38 | 23.93 → 0.58 | 15.80 → 0.52 | 24.56 → 0.67 | 37.94 → 0.92 | 30.75 → 1.16 |
| density in 2D, 30 groups | 204,707 → 10,502 | 2.59 → 0.40 | 3.81 → 0.57 | 2.16 → 0.77 | 3.55 → 0.62 | 5.60 → 0.80 | 5.25 → 1.94 |
| density in 3D, 12 groups | 104,587 → 62,281 | 2.38 → 2.22 | 3.06 → 2.91 | 3.12 → 3.05 | 3.30 → 2.91 | 4.66 → 3.85 | 6.09 → 5.68 |
| ForceAtlas2, 12 rounds | 146,557 → 37,486 | 2.47 → 1.59 | 2.14 → 1.75 | 1.58 → 1.48 | 4.04 → 2.71 | 3.17 → 2.63 | 3.42 → 3.37 |
| UMAP, 11 epochs | 16,108 → 5,020 | 1.64 → 1.63 | 1.85 → 2.00 | 1.62 → 1.47 | 2.21 → 2.05 | 2.38 → 2.23 | 3.37 → 3.04 |
| Palantir's refinement | 35,596 → 3,461 | 3.50 → 0.26 | 4.21 → 0.33 | 1.77 → 0.64 | 9.54 → 0.42 | 9.94 → 0.43 | 5.05 → 1.40 |

On shared memory the same runs took 0.85 to 1.12 of their time before. The 2D density's `clear` went from
14.3 to 1.5 ms a call in Chromium on the EPYC. What stays is bytes: the 3D density's fields, ForceAtlas2's `treeSort` and
`repel`, an epoch's positions.

Whole methods on Suo in Chromium, handed over, one run a side on one node, seconds:

| Method | EPYC 9745, 34 workers | Xeon 6248R, 88 workers |
| --- | --- | --- |
| Palantir | 91.8 → 54.3 | 344.3 → 86.7 |
| Gene trends | 3.9 → 4.2 | 189.5 → 23.2 |
| Density of each cell type, 2D | 5.8 → 1.0 | 65.5 → 4.0 |
| Density of each cell type, 3D | 9.6 → 6.0 | 84.2 → 16.9 |
| ForceAtlas2, 2D | 119.8 → 72.2 | 169.7 → 108.4 |
| ForceAtlas2, 3D | 148.1 → 119.4 | 186.7 → 148.8 |
| UMAP with its neighbors | 59.0 → 61.8 | 61.2 → 63.7 |
| Leiden | 8.7 → 9.1 | 12.6 → 12.3 |

**The first member at 88 members** (2026-12-20; the same programs in Chromium, two runs, each member's time timed in its
worker). The first member waits for its peers for 0.38 to 0.77 of a run (UMAP's epochs 0.13 to 0.26, where its messages
take 0.05), so it does not set the pace. What it sends down is most in the 2D density, 0.22 of 0.76 s on the EPYC and
0.41 of 1.32 s on the Xeon; a chain in its place is slower (below). The largest thread of a method on Suo holds what it
held before: 89 MiB in Palantir (88 before, its peers 49), 266 MiB in ForceAtlas2, 315 MiB in Leiden. What the gang holds
for its calls is what its plan counts, to the byte (`numerics-engine-contract`).

**The first member's two thresholds** (2026-12-20; the same programs, handed over, in pools of 8, 34 and 88 workers;
Chromium, Firefox and WebKit, an EPYC 9745 and a Xeon 6248R; the sides in turn on one node, four runs a side; in
WebKit on 88 Xeon workers the 2 MiB, 32 MiB and unbounded sides have fewer). Each ratio is a side's median run over that of the values kept, in the same
job, over 108 cases; where a threshold changes no message of a case the ratio was 0.94 to 1.13, the measurement's own
spread. Every output of every side has the same bytes:

| What goes round the gang from its writer | Ratio | Where it is most |
| --- | --- | --- |
| every piece | 0.90–12.2 | the 2D density on 88 members: 27,674 → 683,393 messages, 0.73 → 8.1 s in Chromium on the EPYC |
| a quarter of a piece or more | 0.90–2.03 | the 3D density on 65 members: 85,450 → 221,514 messages, 5.0 → 10.1 s in Firefox on the Xeon |
| half a piece or more (`ROUND_PIECE_BYTES`) | 1 | |
| whole pieces alone | 0.86–1.14, median 1.00 | level, with up to 30 % fewer messages (the 3D density on 34 members: 62,281 → 43,834) |

WebKit on 8 workers of the EPYC first measured whole pieces alone at 1.37 (UMAP) and 1.46 (waypoints), with every other
side above 1 in those two cases too; ten runs a side, in turn, measured 0.97 and 0.95.

| Copied by the first member at most (`COPIED_DOWN_BYTES`) | Ratio | Where it is most |
| --- | --- | --- |
| nothing (a chain) | 0.86–2.40, median 1.00 | the 2D density on 88 members: 1.2 → 3.0 s in Chromium on the Xeon |
| 2 MiB | median 0.99 | 0.83 to 1.09 in pools of 34 and 88 |
| 8 MiB | 1 | |
| 32 MiB | median 1.00 | 1.15 on 88 members, the 2D density in Chromium on the Xeon |
| no bound | median 1.00 | 1.14 there; a plan counts every copy, so the 3D density runs on 49 members, not 65 |

#### Owned state held by parts, and two blocks on their way

Suo (561,947 cells, 5,103 genes, 43.7 million entries), 8 CPUs, on an EPYC 9745 and a Xeon 6248R, one tree without
the change and with it. Every result element has the same digest in every run of both sides.

Doublets by `sample_ID` on handed-over buffers, medians of three runs a side (two before for Firefox on the EPYC: one
browser did not start), both sides on one node at the same time:

| Engine, node | Before | After | Reads of the matrix | Counted at the peak |
| --- | --- | --- | --- | --- |
| Firefox, EPYC | 981 s | 608 s | 27 → 4 | 3,513 → 3,373 MiB |
| Firefox, Xeon | 1,711 s | 1,035 s | 27 → 4 | 3,513 → 3,373 MiB |
| WebKit, EPYC | 707 s | 444 s | 27 → 4 | 3,513 → 3,373 MiB |
| WebKit, Xeon | 1,499 s | 962 s | 27 → 4 | 3,513 → 3,373 MiB |
| Chromium, EPYC | 513 s | 511 s | 4 | 4,091 → 3,402 MiB |
| Chromium, Xeon | 672 s | 697 s | 4 | 4,091 → 3,373 MiB |
| Chromium, Xeon, one after the other in one job | 761 s | 702 s | 4 | 4,091 → 3,373 MiB |

On shared memory every engine's time is level on both nodes (−1.2 to +1.4 %). WebKit on the EPYC ran at two speeds,
about 400 and 500 s, on either side: four pairs, each on the same cores, measured 499 s before and after.

In the whole workflow (`compute-workflow-refine.spec.mjs`), Firefox on a Xeon with handed-over buffers took 1,382, 1,444
and 1,527 s for the doublet step before, and 1,117 s after (one run, on a busier node, a call's two messages a member in
the tree too) of the 1,800 s the step is given. The price before a run is still a ceiling of time; of the matrix's reads it says
"4 to 27 times", the fewest a run makes to the most, and this run made 4.

The other methods on handed-over buffers, the ratio of the two sides running at once on halves of one job's cores, each
method started on both together, the halves then changed over (medians of six pairs; three for Firefox on the Xeon):

| Method | Firefox | WebKit | Chromium | Counted at the peak |
| --- | --- | --- | --- | --- |
| PCA | −81 to −84 % | −80 to −82 % | level | 3,173 → 2,642 MiB; Chromium 3,717 → 2,642 |
| gene scores | −35 to −55 % | −27 to −54 % | module and UCell level; the others, under half a second, −12 to +5 % | UCell 1,487 → 755 MiB |
| QC metrics, t-SNE | level | −2 to 0 % | level | QC 1,059 → 781 MiB; t-SNE the same |
| gene selection | level | −6 % on the EPYC, +1 % on the Xeon | −2 to 0 % | the same |
| totals without the highly expressed genes | +1 % | −5 % on the EPYC, +3 % on the Xeon | −1 to −2 % | 1,051 → 1,020 MiB |
| Palantir | −1 to −2 % | refused before and after | level | the same |

PCA and the scores gain because the matrix, read again on every pass before, now stays in memory. WebKit gives
Palantir no room for the 2.5 GB it keeps aside at this size.

Run at once without starting each method together, the same comparison misled: the changed side ended PCA minutes
sooner, so its Palantir ran beside the other side's reads and measured 10 % slower.

#### A result on the first member alone, and arenas as long as their steps

1,136,754 cells of 93 sections (the aging mouse brain, MERFISH), Chromium, 14 workers of an EPYC 9745, 2026-12-23, one
tree without the change and with it, in turn, twice each; the least time, and the bytes the chain counts:

| Method | Shared: time | Counted | Handed over: time | Counted |
| --- | --- | --- | --- | --- |
| Tissue neighbors, the 6 nearest | 0.92 → 0.84 s | 595 → 353 MB | 1.42 → 1.23 s | 6,618 → 1,670 MB |
| the 30 nearest | 1.91 → 1.50 s | 1,468 → 1,008 MB | 2.72 → 2.25 s | 6,712 → 2,958 MB |
| within 100 units, 49.6 million edges | 1.81 → 1.80 s | 999 → 803 MB | 2.62 → 2.40 s | 6,990 → 3,160 MB |
| Co-occurrence at its own distance | 1.45 → 1.44 s | 592 → 378 MB | 2.02 → 1.90 s | 6,098 → 1,785 MB |
| up to 200 units | 0.99 → 0.96 s | 574 → 369 MB | 1.46 → 1.40 s | 5,961 → 1,732 MB |
| Niches | 4.24 → 4.24 s | 493 → 282 MB | 5.35 → 5.22 s | 5,571 → 2,298 MB |

At 6.7 GB and more the room had cut the gang; it cuts none of these now. On a gang of 14 threads in Node every output of
these programs, and of the neighbor weights and ForceAtlas2, has the same bytes with and without the change; handed
over, the weights hold 7.9 → 4.4 GB and ForceAtlas2 6.1 → 4.9 GB at the times they took. The neighbors in 50 dimensions
are planned at 15.8 → 9.4 GB there: what is left is what each of the search's workers reads anywhere.

#### Prices compared in one state of the pool

What was seen: the check failed once in a full `npm test` under load ("handed, the stream: share 1 against 2, ms:
885.35 against 884.44"). Its handed-over half priced its shares straight after the shared half's chain closed, while
the new workers started: the start left fell by about 2.5 ms between two shares' prices at a load of 14 (40.0, 37.4,
34.7, 32.3 ms over the four), against 6 ms between the two shares' own times; under more load the fall passed the gap.
A probe that slowed each price (a stack read in `poolStartMs`) made it fail on every run.

#### The kernels' warm-up

A neighbor search (30 dimensions, k = 15, 8 trees, clustered cells) in a fresh page, the gang's size held, on an EPYC
9745, shared memory: the first run, which compiles the module and starts at once, and the next in the same page, ms,
the kernels warmed or not, interleaved by round (Chromium 3 rounds, Firefox 3, WebKit 9; medians):

| Engine, members | 200,000 cells: first / next, not warmed | warmed | 6,000 cells: first / next, not warmed | warmed |
| --- | --- | --- | --- | --- |
| Chromium, 34 | 3,252 / 715 | 1,247 / 695 | 755 / 65 | 612 / 69 |
| Firefox, 26 | 1,524 / 846 | 1,382 / 825 | 773 / 110 | 634 / 104 |
| WebKit, 13 | 1,296 / 1,034 | 1,269 / 1,022 | 346 / 60 | 311 / 61 |

Not warmed, WebKit's first run of 200,000 cells took over 3.2 s in 2 of 9 rounds; warmed, in none. In Node, on
threads sharing one module (`exact_rows`, 600 queries over 20,000 rows each): a first call 1.7 s on 8 threads against
83 ms optimised, the same work in calls of 16 queries 131 to 150 ms, and after a warm-up of 2.3 ms on another
thread 83 ms. Chromium with `--no-wasm-dynamic-tiering` took 1.9 s for the first search on 34 workers, and
`--no-liftoff` 2.0 s.

#### No worker sleeps on

Reference mapping's example in WebKit (Playwright's build 2388 on Linux), eight members on shared memory, workers from
their bundle, 4 processors, a fresh browser a run:

| The gang | Runs | Stopped for ever |
| --- | --- | --- |
| waits without going back, a memory a member | 3,470 | 38 |
| both rules | 3,118 | 0 |
| the memories made by the first member, waits as before | 1,062 | 0 |
| waits that go back, a memory a member | 1,011 | 0 |

In each of the runs that stopped, seven members were at the barrier and the last stood in `new WebAssembly.Memory`.

A gang whose members had garbage of their own, with eight new decoders before every block of its stream, did not stop
for ever with the second rule alone either (16,500 runs of the same example). On a bare page it does: workers that made
50,000 objects each and then slept until all had made their memories were stuck in 16 of 45 rounds with sixteen workers and in 1 of
1,000 with eight, and in none of 1,000 with sixteen that went back to their messages.

A run from its start to its result, ms, before / after: the median over 24 rounds of each round's median of three runs,
the two builds in turn on one node, 10 processors, eight members. Neighbors: 60,000 cells, 30 neighbors; UMAP: 40,000
cells, 200 epochs; PCA: 40,000 cells, 1,000 genes. In brackets the median of before over after, round by round:

| Engine | Neighbors | UMAP | PCA |
| --- | --- | --- | --- |
| Chromium | 1,156 / 1,196 (1.00) | 4,807 / 4,506 (1.07) | 1,458 / 1,464 (1.00) |
| Firefox | 1,124 / 1,120 (1.01) | 3,330 / 3,334 (1.00) | 1,366 / 1,364 (1.01) |
| WebKit | 1,118 / 1,115 (1.00) | 3,189 / 3,148 (1.00) | 1,319 / 1,327 (0.99) |

### Tried and reverted

| What | Why it went |
| --- | --- |
| Lowering the worker count by one a chain from the pool's size | Two chains changed nothing under the search's cap of 6, and Firefox needed four chains to settle |
| A sender that closed its port right after its end | It hung Firefox (Decisions) |
| A release message for the workers' arenas instead of ending the workers | It leaves the memory to each worker's collector |
| One rate a phase as worker-time | Wrong by the ratio of the worker counts wherever a phase does not scale linearly (Decisions) |
| Ports between the members of a gang on handed-over buffers, the page in no round of a run | Firefox's frames ({ref}`compute-record-frames`); smaller pieces did not help (1 MB: 83 ms frames; 64 KB: 282 ms) |
| The search held to a 32-bit memory until it alone passed it | The chain has one arena: it is 64-bit when the whole chain passes a 32-bit memory, so between about 6 and 7.7 million cells at 24 dimensions the search runs the 64-bit build |
| A cap of two handed-over members for a program that reads by cells | Planned on a stand-in's numbers; with the real kernels two members was the slowest choice everywhere (Decisions) |
| A split of the cores between the gang and the decoders (two thirds to the gang), with a decode lease | The worst case of every split measured (Measurements); removed with its lease. Built again on 2026-11-19 as `W + D ≤ cores − 2`, the price choosing the split: it cost 3 to 14 % and did not move the handed waits, which are memory (Decisions) |
| Residency as "slots ≥ blocks" with the slot mapping unchanged | With more slots than blocks the ring would read again; the mapping is `heldBlockOf(b) % slots` |
| A resident run that still posted its release | Harmless and meaningless: no slot is filled again |
| A test of the float-partial refusal through a fractional head | The toy's counters counted entries by the loop, so no fraction reached a partial; a program that sums a value into its stream partial is the honest witness |
| Holding a stream on handed-over buffers only where every copy fits 1/16 of the room (the `analysis` share), as a cache is bounded | A constant with no platform reason: handed PCA read the matrix 23 times (136 to 146 s against 46 to 51 s held) without a lower browser peak (4.51 against 4.59 GB), since PCA's own need on eight arenas was most of it. The room is the one bound |
| Holding a stream handed over only when one worker's copy fits | The copies were already counted a worker |
| Cutting a piece of named rows that came over a port into one piece a row | A per-cell input of 4 million rows went down the gang as 4 million messages (QC flags took 26 s, PCA 85 s); short rows go on as whole rows |
| PCA's values made once a block on every traversal, into a state buffer of one slot's entries | Faster on one worker (the PBMC's PCA 49.0 → 41.9 s), about 10 % slower on eight: the extra call and its barrier cost more than det-math's log1p, cheap in Chromium, saves |
| PCA's values made once a run into a buffer of their own | A held run keeps the stream's raw `val` all run though it reads it only on the first traversal, so a separate buffer kept the values twice (+0.16 GB counted; the PCA step's browser peak past 3 GiB in 2 of 5 runs). Made in place instead (`overwrites`) |
| Pacing the first writes of PCA's Ỹ on handed-over buffers | The same 2 GB asked of a machine with little free memory, only spread out; the cause was that every member held all of Ỹ (the fold) |
| A gang that grows back after a resident stream's read | A member that sat out the reading calls would hold no share of the blocks and no rows of owned state |
| Measuring a stream's held bytes as every member on the same blocks | The members drift; it under-measured |
| Keeping `share` for a program that needs every member to read every part of owned state | No program needs it; on handed-over buffers it costs every member a first write of the others' parts (the fold, Decisions) |
| Waiting for the gang's workers' Web Locks before the chain's memory is let go | They are granted 1 to 3 ms after `terminate()`, before the memory goes |
| Measuring JavaScriptCore's allocations in its shell for a contract | Its heap-size functions do not count small allocations; the Node contract counts V8's, with the clock stopped (Node's `performance.now()` allocates each answer) and the least of several runs deciding (V8 boxes the numbers of code it has not optimized yet) |
| A WebAssembly memory as the arena, to leave WebKit's allocator | WebKit holds it too (2.25 GB of 2.8 after the first round) |
| A test holding a member's allocation a tile against Node's cost of a message | The margin between before and after (2.6 KB and 1.3 KB above that cost) is too narrow for a bar that is not fitted; the message-count contract holds the change |
| A fold call's tiles in groups without flow-on | Every group size slower (Node, 8 members, by-genes PCA 50,000 × 1,000), the whole call as one message three times slower |
| The survey's slope from no extra run | It counts the VM's one-time keep on a code path's first extra run (100 to 300 KB) as a unit's |
| Sorting a range by filling the rest of the array with +Infinity and sorting the whole | One implementation for every range is simpler, and the whole array still goes to the engine's sort |
| A longer time limit for the one determinism test of every program | It hides that the test's time grows with every program and configuration |
| A determinism test a program running the four configurations | Bounded by the registry, still by the configurations: its longest test took 15 s in Firefox and 17 s in WebKit |
| A determinism spec of one file whose tests are a helper's | Over the bounded runner's 40 tests a browser process (133 tests); nine files of one section and configuration each |

#### Prices compared in one state of the pool

Tried and dropped: taking the clock once for a batch of prices in the product. No product path prices a batch whose
times are compared, and the start left at the moment of a price is what a person waits.

### Known limits and open items

- **A phase's time moves between shapes by what no stated part says** (how a
  run's work falls among the gang's workers: the busiest of 8 did 1.6 to 4.7
  times the mean on the density's convolution); a shape beyond every run is
  priced at the nearest run's ratio of time to stated time.
- **On handed-over buffers a call that writes many ranges** (the space tree's
  scatter, t-SNE's scatter: 512 ranges, which the first member gathers and
  sends to every member) costs more than the parts say: measured on 8 members
  before a call became two messages a member (2.4 ms a call at Pancreas),
  ForceAtlas2 on 8 handed workers at Pancreas was priced 0.7 to 0.9 of its
  time. The ranges a call writes are known only from its arguments.
- **The engine's stated part a member on handed-over buffers**
  (`STATED_PHASE_NS.handed.member`, 65 µs) was fitted on 2, 4 and 8 members
  when a call was `members × (members − 1)` messages; a call is now about two
  a member, so on a page that has not run a phase its first price of a handed
  call on a large gang is too high (the per-call time a member measured on 34
  members is near 30 µs). A machine's own runs replace it.
- **The stated parts are fitted at Pancreas on this machine, the rates at
  Suo**; a first run's own times take their place. `SPACE_TREE`'s own walk and
  `GRID_CONVOLUTION`'s 3D passes run in no method: their rates are the tree's
  bench and the 2D twins'.
- **The first computation on a page** waits for the pool's workers to start, one a
  frame, and the price counts that start ({doc}`11_run_queue_and_price`). The stated
  rates that missed on a fresh page (`graph-eigen` handed over, `graph-order`'s
  `components`) are stated again from the page. Earlier ({doc}`ledger`): a first
  computation was priced at 0.42 to 0.56 of its time, a diffusion map on 2
  handed-over workers at 3.06 times.
- **A page kept from its frames is seen only after three seconds of a run**,
  and answered by the next one: a chain never changes its workers while it
  runs. Each visit starts with every worker, so on a machine that is always
  short of cores the first long run of a visit is late.
- **A phase with `'scattered'` writes runs on one member on handed-over
  buffers** but is rated as parallel. It is about 1% of the search.
- **A browser without 64-bit memories**: a chain whose whole arena passes
  4 GiB is priced with the limit there, even when its search alone would
  fit. `openChain` refuses such a chain.
- **On handed-over buffers a page whose thread is held** (a long task of
  its own) holds a round of a gang for as long: the page passes the members'
  messages on.
- **Firefox prices badly across worker counts on handed-over buffers before
  it has run on the count**: an estimate there is an estimate (14.6 s priced
  against 9.0 s run, in the first build).
- **Not run:** a chain above 4 GiB in Firefox or WebKit; handed-over buffers
  above 561,947 cells; another processor or operating system.
- **A fill that resolves having written less than it promised** leaves its
  reader waiting: the run cannot tell a short fill of an input from the page.
  Every filler in the app resolves once its `end` is answered.
- **Not tested:** a worker that dies in the middle of a gang's round in a
  browser. The pool's failure path ends every run of the gang, and a
  contract test holds a worker that fails mid-run through the product's run
  ({ref}`compute-record-run`).
- **A pass by cells over a gene selection holds its walked entries.** The
  reader's majors count every entry of a grain's rows (it cannot know a row's
  selected entries before it reads them), so a held stream takes the walked
  bytes, not the selected ones: the PBMC's PCA holds 207 MB on shared memory
  (1,659 MB on eight handed-over workers) to keep 24 MB of selected entries,
  while the price before the run, cut from the reader's facts, says "holding 32
  MB". A run never exceeds its room (the decision at the chain's opening uses
  the real majors) and the bytes are the same. The fix is the reader's: majors
  or facts that count the entries the cut will hold.
- **A stream's shares are counted at a bound**: it counts twice the entries a
  member holds by both its own majors and its own minors (about a member's
  share of its own share), and the members' drift as parts of `2 × slots`
  blocks.
- **The pieces under way are a bound over every pair of steps that may be
  adjacent**: a plan that never puts a program's largest share and its largest
  call together is still counted as if it did. A call's partials are not
  counted (one per unit, small).
- **Handed over, a member still holds whole every buffer but a pair's partner, its
  own parts of owned state, a graph held by rows and what the first member alone holds**: the
  inputs it reads anywhere, and an output of rows of one width (a value a cell, a column a type)
  that its units write in place. The neighbor search's pair of
  lists is not declared a pair: its WebAssembly kernels take whole buffers, and a
  pair there needs shifted pointers. Holding every output of a member through its own step
  only, the steps that read a graph anywhere on member 0 alone, was planned and is not built:
  at Suo it would take 0.02 to 0.27 GB off a row (Measurements, "A member's own layout,
  planned"), and the graph's ordering on member 0 alone holds t-SNE's laid-out graph whole
  there (0.41 GB more).
- **Batch mixing handed over at k = 91 is over the 5 GiB bar by design** (7.48 GiB
  counted on 8 workers, 7.53 priced): its neighbor search on 6 members holds the lists
  a round reads, the latent and the reverse lists whole (about 425 MB a member), and the
  weights' step `knnIndices` and `strength` whole on 8 (404 MB a member), with outputs
  of 1.2 GB and their pieces under way. None of those is a pair or a part a unit holds
  alone, and the planner takes every worker the room holds. Whether a page on
  handed-over buffers should take fewer workers is open. Of the same class, at Suo on 8 handed-over
  workers: the diffusion map, whose every member holds the eigen solver's blocks whole (three
  times the cells times the block's columns in float64), and t-SNE with its neighbors made first,
  whose count is the neighbors' own chain on the most workers the room holds (4: 7.92 GB by the
  plan). The graph the eigen solve held twice it now holds once ({doc}`16_trajectory_methods`).
- **The memory model counts each member's whole arena** (its own, where a pair or
  owned state makes the members' arenas differ). A member on
  handed-over buffers touches of an output of rows of one width only what its own
  units write, so the browser's resident memory is below the count by up to the rest. A gather of all
  of Ỹ to member 0 remains once, for the scores (259 MiB at Suo), and a fold
  call passes its tiles through the page: a message a tile a hop for a call
  alone, `4 × (members − 1)` groups a hop where calls flow on.
- **The page passes each block's shares** (about twice a block a pass program,
  and each member's majors' pointers), not the block once to the first member
  and on down the gang: fewer bytes in all at eight members, more messages for
  a stream of small blocks.
- **A WebAssembly program reads no stream**: on handed-over buffers a member
  holds its share of a block outside the memory its kernels point into. No
  program needs it; one that does would hold its shares in its memory. Its
  scratch lies in every member's arena on handed-over buffers, because every
  member lays out the one layout.
- **A JavaScript program's arena larger than the engine grants as one buffer**
  is made as a WebAssembly memory of whole pages, which holds up to one page
  (64 KiB) more than counted, on an arena past that limit (at least 2 GiB in
  every engine).
- **What no watch sees.** The sweep's watch sees what a script can see made
  (typed arrays, buffers, views, the iterators of destructuring, spreading and
  `for … of`, and arrays' own makers), not object literals or closures; the rule,
  the review and the JavaScriptCore survey (Measurements) hold those. What a
  plan makes once a call (its yields, the answers it keeps as numbers) and what
  an executor makes once a call (its views of a call's parts) are not a unit's
  and are left: a call is thousands of units.
- **The control block of a run on shared memory** (a few kilobytes of words
  and partials) is made by the page, which lends members through it; it is the
  page's until its own collection, like any small object. What the page and
  the reader worker make and drop while they read (decoded chunks, a result's
  arrays on their way to the page) waits for their collectors and is no
  computation's.
- **A resident run's values only.** Pearson residuals are made where they are
  read on every traversal (float64; in place would need `val` declared float64,
  doubling every stream's slots), and a run that reads its stream on every
  traversal makes each value where it reads it.
- A stream read by two programs of one chain is not held across them: a step's
  slots live for the step.
- **No step makes every part of owned state visible to every member.** A
  program that needs it folds (a sum) or gathers (one member).
- **A member keeps the platform's part of each message it receives** (its event
  and its data, about 1 KB in Node) while it holds its arena, since it collects
  nothing then: fewer messages keep less, nothing keeps none.
- **Other threads that hold large buffers** (the page holds the dataset; the
  reader and the decode workers) collect their garbage on the same rule in
  WebKit; only the gang was changed.
- **The per-unit contract measures V8**, not JavaScriptCore: it holds what the
  engine's code makes, which is the same objects in every engine, and its bar
  sits above what V8 itself boxes.
- **WebKit keeps the first large run's memory**, free inside its allocator, until
  a later run reuses it, and a page past its content process's 2,048 MB limit
  pauses for WebKit's memory-pressure handler: WebKit's, not the app's
  ({ref}`compute-record-frames`, What is the engines' and the driver's).
- Where every cell fits the room on some number of workers but not on the most, every share takes fewer, however small:
  on handed-over buffers because a worker holds nearly the whole arena (a worker holding only its units' share of every
  per-cell buffer would let a share keep its workers: an open item of the transport), on shared memory for a worker's own
  parts of a few MB. The rule allows nothing faster over every count of cells.
- Where every cell fits on no number of workers, a smaller share may hold more memory than a larger one: on handed-over
  buffers by up to an arena a worker (1.08 GB at most over the check's grid). The owner's exception; its cure is the
  same transport work.
- A MuData run cut to a modality is planned with the file's every cell, not the modality's measured cells: a bound
  larger than any of its shares, so the rule holds, a little more tightly than it needs to.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a program is, and its checks | `numerics/program.js`, `numerics/rng.js` | `numerics-engine-contract` (toy programs: a malformed program refused by name, the write guard, the reversed order, a stop, a unit that throws, both transports, progress, the random numbers) |
| The executors, the layout, the chain, the handoff | `numerics/engine/inline.js`, `member.js`, `gang.js`, `control.js`, `layout.js`, `chain.js`, `handoff.js` | `numerics-engine-contract` (a chain's layout and each output's `heldUntil`, an array over a port within the receiver's credit, a sender stopped mid-array, messages passed while a run lasts and to nobody once it is over or while its workers end), `kernel-run-contract` (an output read after a step between, after the step that consumes it, and after its workers ended), `numerics-programs` |
| The kernels' warm-up | `numerics/engine/member.js` (`warmKernels`); `scripts/wasm-numerics/neighbors.c` (`warm_neighbors`), `shortest-paths.c` (`warm_paths`), built by `scripts/build-wasm-numerics.mjs` | `numerics-neighbors` (after the member's warm-up, V8 has optimised every kernel whose time is in its loops, in both builds; a warm-up that traps ends no run) |
| The pool and its gangs | `app/worker-pool/worker-pool.js`, `pool-worker.js`, `task-types.js`; `app/analysis/operations/worker-tasks.js` | `kernel-run-contract` (runs, chains, prices, stops and tasks during a gang, on real threads, on both transports), `worker-pool-dispatch-pacing`, `worker-idle-retirement-contract` |
| Prices, chains, runs by worker count | `app/worker-pool/kernel-run.js` (`priceOfRuns`, `shapedMs`, `STATED_PHASE_NS`, `noteKernelRuns`); `utils/measured-times.js` (`nearestMeasuredMs`); `utils/machine.js` (`kernelRuns`) | `kernel-run-contract`; browser `compute-scale.spec` |
| The frame rule | `app/worker-pool/frame-watch.js`; `utils/machine.js` (`gangWorkers`) | `kernel-run-contract` |
| Memory: the `'compute'` part, the hold on the browser's measurement, 64-bit memories | `data/memory-budget.js` (`holdMeasuredSamples`), `utils/large-arrays.js` (`makeMemory`, `wideMemoryAvailable`) | `memory-budget-contract`, `large-arrays-contract` |
| One result in every engine | `scripts/compare-determinism.mjs`, `tests/browser/helpers/compute-determinism.mjs` | browser `compute-determinism-*.spec` |
| Streams, owned state, residency | `numerics/program.js` (`checkedStreams`, `isResident`, `heldBlockOf`, `overwrites`, `Fold`, `gatheredOf`), `numerics/engine/control.js`, `layout.js` (`chainLayout`, `WrittenRanges`), `member.js` (`TailHeld`), `chain.js` (`postedBytes`), `handoff.js` (`openStreamWriter`, `fillStream`, `READ_AHEAD`, `STREAM_WINDOW`), `share.js` (`unitRunsOf`, `cutShare`, `shareHeldBytes`, `pointAtShare`: a block of whole rows by share), `numerics/program.js` (`streamFormOf`, `rowLengthsOf`); `app/worker-pool/kernel-run.js` (`residentPlan`) | `numerics-engine-contract` (a stream's order, its integer counters, its slots and writer, a stop while waiting for a block, a fill that fails, a plan that ends early, owned state read too early on handed-over buffers, owned state held as a member's own parts and written by an owning call alone, calls that run on the first member and the output it alone holds, a writer that posts two blocks at most though every slot is free, a resident stream, a block overwritten in place, a fold summed in unit order on every executor, a plan that keeps an answer past its next call), `numerics-programs` (every cut, row unit, slot count, gang and transport, resident and read again), `kernel-run-contract` |
| What a phase uses and what a gang holds | `numerics/program.js` (`scratch`, `sends`, `writes: 'scattered'`), `numerics/engine/scratch.js` (`scratchHeldBytes`), `chain.js` (`meshBytesOf`, `streamBytes`, `feedBytesOf`, `callBytesOf`), `inline.js` (`CallBuffers`) | `numerics-held-memory-contract` (what each member holds, measured, against its plan; nothing a member made kept past its run), `numerics-programs-sweep` (no phase makes an array), `numerics-programs` (no executor makes one a call; `tests/helpers/arrays-made.mjs`) |
| No worker sleeps on | `numerics/engine/control.js` (`WAIT_MS`, `awaitBlock`, `arrive`); `member.js` (`homeOf`), `scratch.js` (`kernelScratchIn`), `layout.js` (`Layout.kernels`, `Layout.warm`) | `numerics-gang-scheduling-contract` (a member that waits is back at its messages before it sleeps again); `compute-kernel-examples` (on shared memory one worker makes a run's WebAssembly memories, two at the most, for every example of every method) |
| The handed gang's lending and collect | `numerics/engine/member.js` (`LEND_EVERY_MS`, `Mesh.collect`) | `numerics-gang-scheduling-contract` (member threads on a virtual clock: a unit past the lending interval yields; a collect whose parts have all come; a fold call whose tiles outlast the lending interval lends its worker after each tile, `toy-fold-lends`) |
| The gang's garbage; a fold's messages; a call's messages | `numerics/engine/member.js` (`runUnit`, `foldHanded`, `foldWaitsFor`, `FOLD_GROUPS_A_MEMBER`, `groupTilesOf`, `Mesh` `post`, `sendState`, `sendOutput`, `gather`, `answer`, `waits`, `groupOf`), `handoff.js` (`ROUND_PIECE_BYTES`, `COPIED_DOWN_BYTES`), `control.js` (`arrive`, `awaitBlock`), `layout.js` (`unitWritesInto`, `RangeList`, `WrittenRanges`, `FoldTiles`), `numerics/program.js` (`unitReadOf`, `foldTileOf`), `numerics/pass/grain.js` (`rowUnitFirst`, `rowUnitEnd`), `numerics/pass/stream.js` (`geneUnitFirst`, `geneUnitEnd`) | `numerics-held-memory-contract` (a member makes nothing for each unit it runs: `toy-units`), `numerics-engine-contract` (a fold call passes its tiles down the gang and its finished tiles round it, and no other message: `node-gang.mjs` `takePassedKinds`), browser `tests/browser/compute-scale.spec.mjs` (`settledFootprint`) |
| A unit makes nothing: ranges as numbers, declarations told to sinks, long units in steps, solvers and sorts in their caller's arrays | `numerics/program.js` (`UnitRead`, `FoldTile`, `AGAIN`, `unitStep`, `unitReadOf`, `foldTileOf`), `numerics/engine/layout.js` (`WrittenRanges`), `member.js` (`stepUnit`), `inline.js` (`runInline`), `numerics/pass/grain.js`, `numerics/pass/stream.js`, `numerics/linalg/householder-qr.js`, `sym-eigen.js`, `numerics/loess.js` (`loessFit`), `numerics/order-stats.js` (`sortInPlace`, `orderByKey`) | `numerics-programs-sweep` (every unit, declaration and helper of every program and toy under every cut, watched by `tests/helpers/arrays-made.mjs` `madeWhile`), `numerics-engine-contract` (a stepped unit; a generator unit and an answered iterator refused), `numerics-order-stats` |
| A pair; a graph held by rows; the pieces between members | `numerics/program.js` (`pairOf`, `heldOf`, `pairWrittenBy`), `numerics/engine/held.js` (`heldOfChain`, `heldBytesOf`), `layout.js` (`chainLayout`, `WrittenRanges.requirePart`), `member.js` (`TailHeld`, `Mesh.passed`, `Credit`), `chain.js` (`feedBytesOf`, `meshBytesOf`), `handoff.js` (`PASSED_WINDOW`); `numerics/programs/label-spreading.js`, `graph-input.js` (`graphByRows`) | `numerics-engine-contract` (a pair read after its other was written gives other bytes; a member holds the partner as its own parts only; a graph held by rows, fed, from the arena or from the members that wrote it; no more pieces under way than the plan counts; `toy-pair`, `toy-graph-sum`), `numerics-held-memory-contract` |
| The room less the reader's fills; planning in slices; the pool's start | `app/compute/price.js` (`fillsBeside`, `pricePlans`), `app/analysis/shared/concurrency-utils.js` (the slices), `app/worker-pool/kernel-run.js` (`planFor`, `STATED_WORKER_START_MS`), `worker-pool.js` (`startWaitMs`, `startOf`, `workerStartMs`, `workersStartMs`); `app/compute/price.js` (`fillsOf`) | `kernel-run-contract`, `compute-run-contract` |
| What a worker loads | `app/worker-pool/pool-worker.js`, `numerics/programs/index.js` (`loadProgram`, `loadPrograms`) | `kernel-run-contract`, browser `compute-determinism-*.spec` |
| A latent copied for a step that cannot read it as it lies | `numerics/programs/latent-columns.js`; `app/compute/kernels/neighbors.js`, `umap.js` | `compute-run-contract`, `numerics-programs` |

**How the engine's tests wait.** A test of the engine waits for the event it
names. Which state a gang is in can only be known from what it posts: member 0
names each block of a stream it reads before it waits for it (the release
reaches the fill's target as `free`), so a fill that writes block 0 and then
nothing knows, once block 1 is named, that no member can go on until a stop
ends them (`tests/helpers/engine-events.mjs` `stallingFill`). A stream held
resident posts no release, so its stop case is named by what its fill wrote.
The page knows a gang is done when every member's run has answered; what a
sender or a stream's writer does without a new message it does in promise jobs
of its own thread, so once those have run (`promiseJobsRun`: `setImmediate`,
which comes after them at any machine speed) what it has not posted it will
not post. That a member's message, and a stream's piece, are passed to nobody
once a run is over is held by members played in the test's own thread
(`runGang` with ends the test drives), since with real threads the test's gang
helper drops a late message itself. A price of one step is its step's time with
the workers' start added once, so a test compares `ms` with `startMs + time`;
`ms - startMs` rounds when the start is not 0. `promiseJobsRun` proves an
absence only for code that waits on nothing but this thread's promises.
