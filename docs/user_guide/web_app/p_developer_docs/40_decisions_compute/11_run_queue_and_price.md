# Decision record: Compute, the run, the queue, the price and the landing

## At a glance

- **What it is.** A method's action applied in the action layer's stages, the same code for every method:
  `requires` (the run planned whole, its first steps answered), `plan` (cells, inputs, keys, recipe), `prepare`
  (the queue, the claim in the computed store, the engine chain) and the handler (one mount, the landing, the
  outcome). It also covers the price said before a run, of time and of memory.
- **Where it lives.** `app/compute/run.js`, `resolve.js`, `queue.js`, `price.js`, `landing.js`, `results.js`;
  `app/compute/actions.js` (`installCompute`).
- **What binds it.** A method that needs something absent computes it first, each as its own step, and reuses what
  is present and up to date. A run starts from the latent space the data mapping names. A run is priced before it
  starts and never refused for its size (all 2026-11-11). The claim is taken when the run has its turn
  (2026-11-15). A price "up to" is a ceiling, and a repeat is priced at the work done (2026-12-09); a run fits where
  the peak its price says does (2026-12-10).
- **Numbers now.** The latest series of `compute-scale.spec` (2026-11-16): neighbors 4.8 to 10.7 s, UMAP 27.0 to
  78.8 s, Leiden 7.4 to 12.7 s by engine and transport. On the restated rates every price of that series was 0.68 to
  1.30 of the time taken. Earlier series are in {doc}`ledger`.
- **Related.** The budgets: {doc}`02_budgets_and_acceptance`. A computing step in the history:
  {doc}`10_actions_and_computed_domain`.

(compute-record-run)=
## The run, the queue, the price and the landing

### What it does now

A method's action (`compute.<method>`) is applied in the action layer's
stages, the same code for every method (`app/compute/run.js`):

1. **requires**: `resolve.js` plans the whole run against the state shown
   (the method with what it needs first: a graph the dataset lacks, one a
   computation made that is out of date) and answers the actions to apply
   first. Each is a step of its own; the run is one request and one place in
   the queue.
2. **plan** (short, in order with every other action): the cells as a scope
   the reader names, the array each input reads (the mapped one, the best
   latent space by its name, the latent a graph was made from), the keys,
   every value the numbers depend on, the recipe and its id, and the state
   domains that were read for them (the step records those alone).
3. **prepare** (long, holds no state): the run waits for its turn in the
   page's queue (`queue.js`: one run at a time, first come first served),
   claims the result in the dataset's computed store (a kept one is found:
   nothing is computed), runs the method's programs on the run's engine
   chain, the reader handing each input to the workers and taking each
   output from them, and finishes the record.
4. **the handler**: one mount (`computed-data.js` `land`), what the result
   shows by each element's structure (`landing.js`), and the outcome the
   step keeps (`result`, `name`, `arrays`, the method's numbers, `notes`,
   `followed`, `cite`, and `shown` when it was asked with *Show when done*).

A result whose values are asked for and are not in this browser is made by
the same code from its recipe (`run.js` `make`), as a queue run of its own or
inside the run that reads it.

**A run decides only on what the catalog knows.** The data mapping's catalog is
completed after the first view: reading each expression matrix's first values
tells whether it holds counts and whether they refute the file's `uns['log1p']`
(`BaseAnnDataAdapter.completeMappingCandidates`). Until then whether a matrix
holds counts is not known (`mapping-groups.js` `expressionHoldsCounts` and
`mappingMatrixHoldsCounts` answer `null`, never `false`): the form rules out
nothing that needs counts, the menu says "· counts" only when it is known, the
expression transform says it is not known yet, and an analysis reads a matrix
as counts only when it is known to hold them. The state holds a completion from
its start to its end (`mapping-manager.js` `beginMappingCompletion`, called by
`publication.js` `completePublishedMapping` for an opening and for the open
cells read again or reordered), and its handle settles it exactly once, either
way: `adopt(candidates)` adopts the completed catalog and waits for the mapping
change its values call for (a default log1p the values refute is read as
stored), `fail(error)` leaves the counts not known and keeps why
(`mappingCompletionFailure`). A newer completion, or another dataset published,
takes its place: the older handle settles its waiters and changes nothing.
`whenMappingCompleted(signal)` resolves once none is under way, at once when
none is, and is refused as closed when another dataset is published meanwhile.
A plan that reads an expression matrix waits for it (`resolve.js`
`matrixNamed`), so the same action asked as the dataset opens and a moment
later reads the same matrix: Automatic takes the counts the completed catalog
names (`candidates.js` `matrixRead`, the one answer the form and the run share),
and the mapping's log1p is the one the completion leaves. The form's row follows
the catalog (`mapping:choices-changed`), so its "Automatic: …" is the run's. A
completion that failed leaves the counts not known: Automatic ranks only known
counts (`field-roles.js` `countsMatrix`), so it reads the mapped matrix, and the
step's first note says what it read, which matrices' counts are not known and
why. A completion whose read began before a mount and answered after it is
assembled from the newest mount's probes with the matrices' facts it read
(`_mountedProbes`, `withMatrixFacts`), so a computed `X_pca` mounted meanwhile
stays listed.

**The landing** (`landing.js`, by `STRUCTURES[…].lands`, never by method): an
embedding is enabled in the data mapping (a view's picker lists it; nothing
shown changes) and is the default of its dimension when the mapping has
none; a graph is the data mapping's neighbor graph when it names none. With
*Show when done* the view in focus shows the embedding, is colored by the
labels, or the graph is mapped, for someone still where they were when they
asked. A run remembers, at its action's first stage, the view in focus and
the history's last step with the number of changes it holds (`landing.js`
`attention`). At the landing the result is shown only when that view is
still in focus and no step recorded since changed a domain a landing can
change (the domains a method's action touches: what a view shows, its
coloring, filters, highlights and camera, the data mapping, the computed
data), the landings of computations apart (`undisturbed`). A run asked while
the dataset still opens, before its history records (its first tracker
starts once the starting view and the first coloring are applied,
`dataset-history.js` `begin`, which at a large file ends after the cells are
shown and a person can ask), is judged from the root of the tracker the
opening started since (`startedByOpening`): that root is what was shown, so
only the steps after it say what was done. The opening's own changes before
it (its starting view, its first coloring) are recorded nowhere and are no
one's doing. Another tracker started since (by the person, a replay or a
session), or another dataset's history, is someone doing something else. A
gesture that is
a step only once it settles (a camera drag) is ended and recorded at the end
of `prepare`, as the history does before a move. A selection gesture under
way (a lasso being drawn, a proximity or KNN drag, an annotation drag,
between its press and its release) is someone doing something else: the
viewer is asked (`viewer.isSelectionGestureActive()`, a read), the gesture
is not ended, and the result is held back. Held back, the result lands
as with the option off; its step says `shown: false`; the run's notification
offers Show (the row's own `showActions`) and stays until used, closed or
another dataset is opened. A step applied again in its place, or replayed in
the history that holds it, shows what its record says. Asked to be shown, each
element a landing shows is shown or the run's notes say why not (`lands`
answers `{notes, shown}`): a result whose values are not in this browser is
listed and mapped like any other but not shown (showing reads its values,
which would compute), and its notes say so; an embedding or components the
views cannot show, a column not among the fields, a column with no value to
draw, and another view that came into focus while it landed are each said.
`shown` is false where a Show later can still show it (values not here,
another view in focus), and the run's notification then offers Show.
`showActions` gives the
existing action that shows each element later (`view.embedding.set`,
`color.by`, `mapping.set`), so showing a result later is a step like any
other.

- **Show when done shows one element for each thing the view in focus holds**
  (`landing.js` `shownElements`): the first element of the result it shows as
  its embedding (an embedding, or components) and the first it is colored by
  (a column), in the order the method lists its outputs, which puts its main
  one first: Palantir's pseudotime before its entropy, QC metrics'
  `total_counts` before the other columns, QC flags' `outlier` before
  `mt_outlier`. The other elements land as ones not asked to be shown, and
  their row offers them. A shown landing's price counts the same elements
  (`price.js` `besideMs`, `run.js` `noteLanded`).
- **A column with no value to draw is not colored by** (Palantir's entropy
  where no terminal state stands out, which is NaN in every cell by design):
  the state refuses it before it changes anything
  (`UndrawableContinuousPayloadError`), the view keeps its colors, the result
  lands, and the run's outcome notes say why ("Field "…" has no value in any
  of 3,696 cells, so it has no color scale. The view keeps its colors.").
  Any other failure of the coloring is still the landing's.

**The queue** computes nothing and knows no method: it says whose turn it
is, carries Cancel to the run it names, and tells what is running and
waiting as plain data (`state()`, `subscribe`), which the Compute rows, the
Computed list and `compute.list` read. The running run is a cancellable job
with its one notification; a progress card cannot be given a button, so a
run that ends with something to offer (`ticket.offer`) has its card
dismissed and a success card with the button in its place
(`jobs/cancellable-job.js` `succeed(message, {action})`). How far a run has come is its elapsed time over
its price, a step at a time: a step that outlasts its price stays just short
of done.

**The price** before Run (`price.js` `priceRun`, also `compute.price`, the
row's status line, an agent's heavy-work estimate and the job's plan line)
is made of the same plan the run follows, as a sum of measured parts: the
engine prices the chain of the run's programs on its workers
(`kernel-run.js` `priceChain`: each phase and exchange its programs state, the
pool's start where its workers do not run; {ref}`compute-record-engine`), and
what the run does beside its programs is added (`besideMs`), each part a count
of a named thing times a rate; what a method's action spends of its own is
added too (`actionMs`). The rate is what this page measured of that
thing, or before the page measured one, the rate this machine measured (a
stated rate); no part is a factor fitted to a total:

- **Fills.** A step asks the reader for all its inputs at once. The fills of
  one kind are priced together: a time for the reads and a time an element
  (`fillMs`, from the fills of that kind the page measured nearest its size,
  `noteFill`, `sizedMs`: A run's own parts, below;
  `run.js` times them the same way, from the first asked to the last
  answered). The reader serves a step's fills one after another, so fills
  of one kind under way beside another kind's wait for its reads: their
  time says how long the reader took for both, and is noted for neither
  (a labeling read beside Suo's graph measured 198 ms, two read alone 36
  ms; priced from the first, labeling agreement's price was 5 to 6 times
  its time). A kind is measured where it is the reader's only read, the
  step's streams included: a fill under way while the step's matrix pass, an
  output stream kept aside or a read of one goes through the reader is noted
  for neither (Doublets' pass order, read beside its matrix stream at Suo,
  measured 145 to 249 ms against the 21 it takes alone); a kind never read
  alone is priced as stated. A fill's kind (`fillKindOf`) is its input's kind, its part for the
  matrix (the pass order, the totals), and whether it reads the file or a kept
  result: an element of a kept result is read from the computed store as it was
  written, without decoding, about four times faster than the file's
  (`STATED_FILLS`: `computed`, `graph:computed` beside `read` and `graph`;
  `result` for QC metrics' columns read by QC flags).
- **Storing** is a time an element and a time a byte (`STATED_STORE`,
  `noteStored(elements, bytes, ms)`), from the first element put to the record
  written: each element is put on its own, a round trip to the reader and a
  write of its own, so a store of many small elements (QC metrics' twenty
  columns of the PBMC, 2 MB: 33 ms) and one of few large ones (Suo's graph, 193
  MB) are both priced; fitted to the stores this page measured through no fixed
  part (a result measured 0 beside its elements), and from stores of one shape
  the stated parts scaled to the latest.
- **Landing** is a time a landing and a time an element it mounts
  (`STATED_LANDING`, `noteLanded`, from the landings nearest its size), and
  for a result asked to be shown a time an
  element it shows (an embedding the view in focus takes, a column it is colored
  by; each is loaded and drawn): what this page's shown landings took beyond
  their mount, an element shown. Which elements a shown landing shows is one
  rule, `landing.js` `shownElements`, which the landing and the price both read.
  Landings are measured and priced by what they do (`landingKindOf`: the
  structures of their elements, and whether a labeling's colors are carried
  from the field it read, which reads its values into the page to color
  them): at Suo, label propagation's labeling and record landed in 121 ms,
  labeling agreement's flags and record in a few, and priced from
  propagation's, agreement's price was four times its time.
  Applying a recorded step again in its place costs a landing, priced at its
  elements.
- **What an action spends of its own.** Every run of a method is an action with
  stages the price has no other term for: its plans resolved (twice: what it
  needs first, then its plan against the state), its result claimed in the
  computed store, the reader's plan of its pass and the positions of the genes it
  reads, its programs' answer read, the history's reading of its inputs. `run.js`
  measures it for every dispatch that computed (`ActionTime`): from its first
  stage to its result landed (what a person waits for from Run; the step is
  recorded after, as the budgets' times end at the landing), less its wait for
  its turn, the actions it needs first (each measures its own), a result made
  inside it, the wait for the pool's workers to start, a chain it opens after
  an earlier one closed (a method's second part, a split run's next chain:
  timed apart and priced at this page's latest openings, `noteReopen`,
  `reopenMs`), its kernel's sizing where the kernel is sized by what it reads
  (measured and priced apart, growing with the cells: `noteSized`, `sizingMs`;
  noted without its wait for a field the page did not hold yet to load,
  `sizingLoadMs`, which the page keeps, so the run a price sized for never
  waits so: at Suo, labeling agreement's first price waited 46 ms for `LVL2`
  and was priced to wait again; where the run makes something first, the method
  asked for is sized before it and again at its turn, and the price counts both;
  {ref}`compute-record-embeddings`), its steps on the chain
  (their fills among them), storing and landing; and what of it came before the
  chain opened. Its size does not depend on the data, but it does on the
  method, whose stages are its own (at Suo: labeling agreement 4 to 6 ms,
  neighbors 3 to 5, layout quality about 20, label purity 34 to 38, Doublets
  42 to 45, label propagation 48 to 60), so the price adds the median of the
  latest actions of its kind this page measured (`noteAction`, `actionKindOf`:
  its method, and a ladder by its rungs, each claimed; the median, because an
  action that waited for another on its state, or for a gesture to settle,
  says little of the next), or before any of its kind, as this machine
  measured (`STATED_ACTION`: 25 ms, 12 ms of it before the chain opens), once
  for each plan that computes.
- **The pass** over the expression matrix: the reader's delivery of each
  traversal against its kernels' work, the longer of the two
  ({ref}`compute-record-pass`).

It answers `{ms, peakBytes, downloadBytes, workers, transport, estimated,
cells, steps: [{method, title, ms, why, reuse}], limit, smaller, words}`,
and for a method that reads the expression matrix the pass's facts:
`passes` (the traversals), `matrixReads` (those that read it from its source:
1 when the stream is held), `fetchBytes` (what the passes fetch over the link,
0 for a local or kept file), `keptBytes`, `keepsBytes`, `residentBytes` (what
the run holds of the matrix to read it once, every worker's copy counted),
`reads` (the matrix, its modality, its orientation, the values), `resolved`
(the asked plan's recipe params: the flavour `auto` resolved, `target_sum`
present exactly when the values normalise) and `genes` (the selection read)
({ref}`compute-record-pass`). Its words say "reads the matrix twice, holding 207
MB" or "reads the matrix 14 times" for a run that traverses it more than once,
and "up to twice" where a traversal is made only where an earlier one found it
needed (seurat_v3, priced at the most). It answers `passedOver` too: where an
input left to Automatic finds no latent space by its name and so plans its
maker (gene selection and PCA before neighbors), the stored arrays the name rule
neither ranks nor rules out (`field-roles.js` `unrankedLatents`), with the steps
the run makes only for that option's Automatic (`instead`), which
`compute.price` answers as `passed_over` and the price's words end with ("or set
Latent space to the stored X_custom: no gene selection or PCA first"). A
method whose result is here already (shown made, or kept in this browser
though not mounted) costs nothing and says `reuse`.

**A run that may not finish here** is priced all the same, with why (`limit`) and
the number of cells it would fit at (`smaller`). A run fits where the peak its
price says (`peakBytes`, below: the chain's arenas and the reader's fills beside
them) is within the room, and the cells it would fit at are the most whose peak
is: one rule, `price.js` `limitOf`, asked by the price and by the search for
fewer cells (`smallerOf`). Its words name that peak: "This needs … of memory at
its peak, and this page may use … more." The engine's own limit, a memory it
cannot make (`memory64`), is kept. The offer is priced for any N cells: a share's
read of a stored element is taken at the most any share of that many reads
({ref}`compute-record-mounted`), so it holds whichever N cells a person shows, and
a particular share of N cells may cost less. Fewer cells are offered only where they take
less time than the whole run (`smallerOf` is given the run's own time). The search for them,
like every price, is planned in slices of the page's thread of about 12 ms each
(`finishStepsInSlices`), so a price never holds the page however many plans it tries. A run the engine can do by reading
its matrix on every traversal is planned so, beside the reader's fills, before it
is said not to fit ({ref}`compute-record-engine`).

**A price "up to" is a ceiling of work.** A run whose work is not known before it runs (an
iterative method that stops on convergence: label propagation, Palantir's
refinements; a method in two parts whose second part is sized by what the first
finds: Doublets' genes, Palantir's waypoints) is priced, the first time the page runs
its recipe, "up to" its most work (`upTo`), held to no factor over its time. No run
does more work, reads more or holds more than that price says. Its time is that work
at the rates the price reads (measured on this machine, else the stated rates of the
machine the tests run on), so it is never under the time only while the run goes as
fast as those rates, with the room the most work leaves over the work done. Palantir's
counts 24 refinements where its runs at Pancreas and Suo stop after 1. Doublets' leaves
almost none where the room holds its largest plan, as on shared memory: the ceiling is
then the run's own plan with every sample at every gene, and both passes of the second
part read every gene whatever the selection, so only the PCA's width is over the work
done. At Suo, in Chromium on shared memory, it said up to 226 s for a run of 200.5 s
(1.13 times); under outside load the same run took 318 s. A machine or a moment about
13 % slower than the rates runs past it. For a second part sized by its first, the ceiling is in time
and reads the fewest workers it can open on with no stream held, and in memory every
worker with every stream held, or the room where that is less; the run keeps the workers
the room allows, so the price covers it. Its repeat is priced from the second part as the
first run opened it (`partMadeOf`), and no share of genes is stated from one dataset. A run of a recipe the page has run before is priced at the work that run did
(`kernel-run.js` `doneOf`: that run's summary, handed to the program's `work`) and
held to a factor of 2. "The same recipe" is the result's identity, its recipe id
(`recipe.js` `recipeId`: the method, its parameters, the cells, the seed, the
inputs and the keys), with the step's place among the method's steps. A run on
other cells, with another seed or other inputs, or under another name is another
result, priced "up to" again; a search and a ladder make no one result and are
always priced so. A run of a recipe already made is found, not computed, so a
true repeat is computed only once its result left the page and the browser. The
work done is kept in memory, as the page's own: a new page says "up to" again.

The status line says a ceiling "up to 9 s" where an estimate says "about 9 s", in the
same room: "up to about" runs past the narrowest sidebar (`Needs Palantir map · up to
about 1 min`, 199 of 192 px). The (i) says "up to about 9.1 s" of the run and of the
step whose time is the ceiling. One function makes a time's kind and its words
(`price.js` `timeSaid`), which the line, its keys and the (i) read.

**A run's computing plans are taken out of its plans in one place** (`price.js`
`computingPlans`), their feeds renumbered among them; the run's ticket, its makers
and the price's chains read it. A graph an earlier chain of a run makes and a
later one reads is priced as the later chain reads it, from the store, by the
reader's own rule of what such a fill holds at its most (`readAcrossChains`,
`storedGraphReadBytes`, `fill-held.js` `graphFillMostBytes`), from its maker's
declared entries and types.

**Memory at the peak** (`peakBytes`): the engine's peak (the chain's arenas,
{ref}`compute-record-engine`) plus, of every step of the plans that compute, the
most that step's fills hold together (`price.js` `fillsHeldOf`,
`fillsPeakBytes`). A step's fills run at the same time: the engine asks for
every input of a step at once (`kernel-run.js` `Chain.run`), and the reader
worker serves them interleaved, so they are summed, not maxed. Each fill is
priced by the rule it counts by (`fill-held.js` `fillHeldBytes`,
{ref}`compute-record-mounted`), its parts at the most a fill of its size can hold
(`fillPartsMost`), from what the plan knows: the scope's cells (the plan's scope
carries the dataset's cells too, `datasetCells`), the array handed over (the engine's price says each step's
input bytes, `inputBytes`), whether the input is read on its result's own rows
(`resolve.js` `readsOwnRows`, carried on the plan's input as `ownRows`) and
whether it is a result's (a computed result stores no 64-bit integers; a
labeling's codes are not read as numbers). A stream is priced as its pass holds
it, by the function the pass counts by (`readerBytes` → `fill-held.js`
`passHeldBytes`): its reads from the reader's facts of how a block is read
(`matrixPassFacts`' `blockRead`) and the cut, its posted blocks at the most the
gang holds of the stream at once (the engine's `streamBytes` of the step, on
`ChainPrice.steps[i]`), a modality's pass rows by `passRowsMostBytes`. The
scope's rows are priced once a step for each set of fills that shares them
(`scopeRowsOf`, `scopeRowsMostBytes`), the pass's and its order's at the
store's rows. A graph is priced as the reader says a fill of it holds at its
peak (`graphShape`'s `checkBytes`), the pass's order by its rows and pieces. Reading
some cells holds no more than reading every cell: their rows' lookups at most
every cell's, and the same two waves of reads (`values.js` `readKeptRows`,
{ref}`compute-record-mounted`), so "a share never costs more than a larger share"
holds for the reader's part too.

**A chain cut where a selection is made.** A pass cannot be cut before its
genes are known, so a run's chain stops before a plan whose pass reads a gene
selection an earlier plan of the run makes (`price.js` `chainSplit`, by which
the run opens its chains and the price counts them); that plan
opens its chain, with every plan after it, once the selection is stored.

**What ends a run** is one sentence. A worker that ended, a read superseded
because the cells were read again (whether the reader released the read or a
pass superseded it), a store that refused, values the method cannot compute
from (a kernel's `ended`: "not counts", with how many): each is a refusal
of the action that says what happened and to run it again, with no step, the
write taken back and the chain closed; the steps a run already landed stay.
The run's own Stop and its dataset closing are cancellations. A result made
again from its recipe is refused before anything is read when the file open
now does not hold an array the recipe read of the file (its matrix, graph,
latent space, labeling, gene column or a file's result columns, as the
data-mapping catalog and the obs fields list them): "… cannot be computed
again: it read obsp['connectivities'] of the file, which this file does not
hold.", code `no-input`, `missing` naming what is missing.

The other actions: `compute.list` (the mounted results as rows, each by its
name `slot/key` with its state: `ready`, `not-made`, `out-of-date`,
`values-changed`, `input-changed`), `compute.result`, `compute.remove`
(refused naming the results computed from it unless they go too),
`compute.price`, `compute.cancel`.

#### The price of a method in two parts

The run plans a method's second part on a chain of its own, handed what its
first part made (`openSecondPart`), on as many workers as the room allows it
alone ({ref}`compute-record-trajectory-numerics`). The price planned both as
one chain. Handed over, the second part holds what it is handed in every
worker's arena, so it can need more than the whole chain did: on 40,000 cells,
a room in which the whole chain fitted with nothing kept aside made the
second part keep about 185 MB aside and not fit. The price now plans each
second part as the run does (`price.js` `secondPartOf`, at the most its
first part can make: `partSteps` with the declared lengths, or what a first run of the
same recipe made) and says the most
of each: the peak, what may be kept aside, and the first limit met. The run plans the
second part on the room; on a share of the cells, bounded by the same part of the
dataset's every cell made of the share's selection (`secondPartOf`: its kernel lays
that selection out on every cell, each length the first part hands it scaled to every
cell), which a repeat's price plans by too. Bounded by every cell at the most the second
part can be, a share ran on the 2 workers that took where every cell opened on 6; on the
room alone, a quarter of 50,000 cells held 3.37 GiB on 3 workers where every cell held
2.51 GiB on 2. Its limit
is said as a bound where a chain runs in two parts: "This may need up to … of
memory at its peak" (`kernel-run.js` `priceChain(steps, {bounded})`), as
what it keeps aside is ("may keep up to").

#### A run's own parts, priced from runs of their size

On Pancreas, DPT whose diffusion map is kept was priced at 2 to 5 times its
time, but only after a Palantir run on the same page. Two causes:

- What a method's action spends of its own (`actionMs`, the median of the
  latest actions) held Palantir's at about 130 ms where every other action
  spends 9–19 ms. Its second part's opening was counted as its own: reading
  what the second part is handed into the page (under 1 ms), closing the first
  part's chain (about 1 ms), and opening the second, which waits for the
  gang's workers, ended at that close, to start again (126–130 ms on this
  machine, 8 workers). That wait is the engine's, and no price counted it.
- The fills' fit (a line by least squares through every size the page
  measured) priced a small fill above what fills of its own size took when
  larger ones scattered: a result's elements at 55,455 priced 31 ms, measured
  11.6–14 ms at that size.

A chain opened after the run's earlier chain closed (a method's second part,
and every later chain of a run the chain splits) is now timed apart from the
action's own (`run.js`), noted (`price.js` `noteReopen`) and priced for each
chain the run opens again (`reopenedBy`, `reopenMs`: the median of this page's
latest openings; before any, a start of every worker as the pool's starts are
priced, `worker-pool.js` `workersStartMs`, {ref}`compute-record-engine`). A run's
own parts (fills, landings) are priced from the measurements
nearest their size (`sizedMs`): a size measured by the median of its
measurements, a size between two by the line between them, below the least or
above the most by the nearest scaled as stated, and a larger size never less
than a smaller one (`kernel-run.js` `nearestMeasuredMs`, the rule a phase's price
uses too). Storing keeps its fit through no fixed part
({ref}`compute-record-run`).

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | A method that needs something that is not there computes it first with defaults, each as its own history step, and reuses whatever is present and up to date | One Run does what a person means; each step is a result Undo takes back alone | A refusal that says "compute neighbors first"; a chain folded into one step |
| 2026-11-11 | A run starts from the latent space the data mapping names, else the best one by name | It needs no read of the expression matrix and starts in seconds | Gene selection and PCA before every first run |
| 2026-11-11 | A run is priced before it starts and never refused for its size | "No caps in either direction": beyond the scale bar work is priced honestly and may offer a smaller scope; a share never costs more than a larger share | A constant that refuses a dataset by its cells |
| 2026-11-15 | The claim is taken when the run has its turn, not in the plan | A claim holds the result's writing lock in the store. Taken in the plan it would be held while the run waits behind another, and a second run of the same recipe would wait for it inside its own ordered plan, holding up every action on the same domains. The plan knows a result is here from the state alone (mounted, made, every element): such an action computes nothing, joins no queue and records no step | A page-side table of writes under way |
| 2026-11-15 | The run is assembled from `requires` | The dispatcher gives every dispatch of a run one chain record; the outer action registers its plan of the run when it answers what it requires, and the queue's ticket is found by that record. A ticket ends with the outer action's end, with a required action's failure, with the outer signal's abort, and once nothing prepares | A second notion of "a run" beside the action layer's |
| 2026-11-15 | One engine chain a run, by forecast | The chain is laid out once for every method the run was planned to compute, so UMAP reads the graph where neighbors left it. A later method's own plan is made after the earlier one has landed, on the state as it then is; it takes its place in the chain only when that plan is the one forecast (same method, resolved values, cells and inputs). Otherwise it runs on a chain of its own and reads from the store: the person may change anything between two steps of a run | A chain per method (the graph read back from the store between two steps of one run) |
| 2026-11-15 | A run's chain is closed before its ticket ends, and after the step under way has ended | The pool holds one gang at a time, and a dispatch stopped from outside ends at once while its step still runs to its next checkpoint | Two gangs for a moment |
| 2026-11-15 | What ends a run is a refusal with one sentence, and a cancellation only when the run itself was stopped | A person who did not stop the run is told what did and what to do | "Cancelled" for a worker that died |
| 2026-11-15 | A step applied again in its place never computes | A delete must not turn into minutes of work. Its result is found kept, or mounted as the step recorded it, to be made on first need. One whose recipe differs now (the delete changed what it reads) has no elements to mount before it is computed (its categories, its width, its digests) and is refused there, so the step is kept, flagged | A delete that runs kernels; a result mounted with invented elements |
| 2026-11-15 | A delete's estimate takes a computed step at what landing it costs, measured on this page (`createHistory({reapplyMs})`) | Its recorded time is the minutes of its programs, which a re-apply never runs | A delete dialog that says minutes for work it will not do |
| 2026-11-15 | A graph is made again only when it was left to automatic and is out of date, as it was asked | The action's own plan then reads what is there, so a re-run that changes nothing cannot loop | Remaking a graph a person chose |
| 2026-12-03 | The latent space a graph was made from is its recipe's; of a graph the file stores, the one its neighbors record names (`use_rep`, `n_pcs`; scanpy's `X_pca` where the record names none, as scanpy leaves `use_rep` out when it read `X_pca`); of a graph stored with no record, the latent the data mapping names where it is of the graph's modality, else that modality's best by its name (`field-roles.js`); else the one Automatic reads. A record is read once (`resolve.js` `storedGraphParams`, `recordedLatentKey`), for a layout's start (`latentOfStoredGraph`, `unrecordedLatentOf`) and for the check that a file's own graph of a method was made as asked (`ownGraphDiffers`) | A layout starts from the principal components of the space its graph was made in. A file that stores a graph and no record (every sample dataset: Suo's `obsp/connectivities`, no `uns/neighbors`) maps the latent its graph was made from, and its `X_pca` may be a picture of two columns: Suo maps `scanvi` (24 columns) and stores an `X_pca` of 2. Taking `X_pca` first, every PCA or spectral start of a UMAP or ForceAtlas2 on Suo's own graph read 2 columns, and a PCA start in 3D was refused. The plan follows the mapping's latent then (`followed: latent`), so a step made so is out of date when the mapped latent changes. A recipe records the latent its plan read, so no kept result or recorded step is read differently | `X_pca` by its name before the mapped latent |
| 2026-11-15 | A result's inputs that are mounted no more are computed again in the same chain when it is made again, and linked there | They are never read back into the page | Reading an intermediate from the store to hand it to the next step |
| 2026-11-15 | A price names no scope to the reader | The computed store keeps a told scope until a result of it is written or the work that told it ends, and a price is asked on every change of a form: the digest of a price's cells is worked out on the page (the same one), and a graph's size among them is the whole graph's by their share of the cells | A scope left behind by every keystroke |
| 2026-11-15 | The price refuses only what Run would refuse | Everything else is said: what is needed first, what is reused, a limit with the number of cells it would fit at | A price that hides a run behind an error |
| 2026-11-15 | A price asks the store whether a result is kept, with no claim (`computedRecord`) | After Undo the neighbors are kept though the state shows none: priced as work, the line said minutes for a run that takes none | A price that claims; one that prices kept work |
| 2026-11-15 | A result is named by the element that lands (`structures.js` `namingElement`), as `slot/key` | A person thinks of neighbors as the neighbor graph (`obsp/connectivities`), not as its distances. One rule for the list, `compute.list`, `compute.result` and `compute.remove` | The first output's key as the name |
| 2026-11-15 | A landing that changes the graph with no edges shown draws no frame | Releasing the mapped graph cleared the edge layer and the k-NN tool's graph, and each of those calls counted as a change of the picture: one frame of every cell for nothing ({ref}`compute-record-frames`) | A redraw for a change nobody sees |
| 2026-11-15 | Show when done shows a result only to someone still where they asked | A finished result must never take over the view of someone doing something else, and the form's switch is on, so every run from the panel took the view in focus whenever it landed | Showing whenever the option is on |
| 2026-11-15 | A step is "doing something else" only when it changed what a landing can change | Opening a row of the panel is a recorded step (`analysis.open`), and with every recorded step counted a person who only opened the Computed row to watch had the result held back. The theme or a setting changed meanwhile is someone waiting. The history is the one witness: nothing is asked of the panels | Every recorded step counted; a list of "busy" states kept by each panel |
| 2026-11-15 | A camera gesture under way is ended and recorded (`dispatcher.settle()`) before the landing is judged, and a step that grew since the run was asked counts (the head's `merged`) | The viewer's motion flag (`isCameraInMotion()`) is also true for about 120 ms after any camera change the page makes itself, so it read the first run's own Show as a gesture. A drag merges into the head step without a new one, so the count of changes the head holds is remembered too | Reading `isCameraInMotion()`; judging by the head step's id alone |
| 2026-11-15 | A step's outcome keeps `shown`, and a step applied again in its place or replayed in the history that holds it shows what its record says | A delete that re-applies a step, or a replay, is not the person waiting for a result: what the step showed when it was recorded is the fact | Judging a re-apply by where the person is now |
| 2026-11-16 | A selection gesture under way holds a shown result back and is not ended | Ending it would lose or commit a selection the person has not finished. A camera gesture can be ended and recorded (`settle()`); a selection gesture cannot, and it is no step until it is let go, so the history cannot witness it: the viewer is asked. Before, a result shown under a lasso ended it | A settler that ends the gesture |
| 2026-11-20 | A price counts a start of the pool's workers under way for what is left of it when the run opens its chain, and what a method's action spends of its own | QC flags' first price on the PBMC was either 65 to 80 ms or 33 to 37 ms for runs of 51 to 81 ms, by the moment it was asked: within about 40 ms of QC landing it counted the gang's restart whole (the pool's whole start, 38 to 45 ms) though 0 to 2 ms of it was left, and the run reached its chain 10 to 25 ms later, after the restart had ended. With no restart under way the price was 15 to 40 ms short: no term counted the action's stages (its plans, its claim, its step's record; 18 to 38 ms on that run), and the engine's estimate was not the missing part (the gang's start of a step, 1 to 4 ms, is under the step's fills) | A wider bar for small steps; refitting a stated rate to the probe; a fixed per-step constant in the engine (the time is the action's, spent outside the chain, and the same for every method) |
| 2026-11-20 | Storing is priced a time an element and a time a byte, and a shown landing a time an element shown | A step priced from one earlier step's store and landing (QC flags from QC metrics) carried that step's mix: the store's per-result part (6 ms) and per-byte rate took QC's twenty elements' round trips as bytes, pricing QC flags' store of three elements at 16.5 ms for 4 ms; and QC's landing shown in the workflow walk (14 columns each loaded and colored by: 201 ms) priced QC flags' at 49 ms for 28, while a landing not shown (QC's, 20 to 31 ms) priced it at 5 to 8 ms for 9 to 23. Measured across the Prepare steps: 1.5 ms an element and 1.5 ms a MB stored, no fixed part; a landing 8 ms and 0.8 ms an element, and 12.6 ms an element shown | A per-result store time (the data has none); one landing rate for shown and unshown results (a factor of 8 apart an element) |
| 2026-11-20 | Which elements a shown landing shows is one rule, `landing.js` `shownElements`, which the landing and the price both read | `price.js` restated the landing's branches that push to what is shown | A rule in each |
| 2026-12-01 | Show when done colors by a result's first column, not by each in turn; a column it cannot draw is said in the notes, and the result lands | Each column in turn left the view on the last one (Palantir's entropy, QC metrics' last share) and loaded every column for nothing; Palantir with its terminal states found automatically on Pancreas computed and stored its result, then failed its run on the entropy's empty color scale, against the rule that a run finding fewer than two terminal states lands and says so | A method naming its main output (the order of its outputs says it already); a guard that skips empty columns before the coloring is asked (the state's own refusal is the one rule of what can be drawn) |
| 2026-12-01 | A run asked before the dataset's history records is judged from the root of the tracker the opening starts | At Suo the first tracker starts once the first coloring is read and its root captured, seconds after the cells are shown. A run asked in that window remembered "no tracker", found the opening's tracker at its landing, and took that for another tracker in use: PAGA with Show when done at Suo was held back in most runs (4 of 5 on one tree, every run on another, 4 of 5 in a probe), its step `shown: false`, while nothing had been done. On the 300-cell fixture the history records before a test can ask, so the specs passed | Waiting for the history before remembering what was looked at (a wait on the opening for every run); counting any tracker that appears as the opening's (a tracker a person, a replay or a session starts restores other values) |
| 2026-12-01 | A landing asked to show says why each element it does not show is not shown | The landing skipped, without a word, a result whose values were not here (its step still said `shown: true`), an embedding or components the views cannot show, a column not among the fields, and the coloring when another view came into focus meanwhile | A `shown` per element in the outcome (the notes say which; the outcome's schema is in the agents' tool list) |
| 2026-11-20 | The pool's start before any is measured is 4.5 ms a worker | Measured from the bundle (a worker one file), eight workers started in 27 to 48 ms, median 35.6 ms, in 20 first starts at a load of 1.4 to 5.7; the stated 25 ms a worker (200 ms for eight) was a start from the sources, tens of module files a worker | The stated start alone (it moved QC metrics' first price further under its run while the read term was short) |
| 2026-11-20 | A plan that reads an expression matrix waits for the catalog's completion under way, which the state settles on every path; whether a matrix holds counts is `null` until the catalog has read it | Before, the catalog said `counts: false` until it completed, and a run left to Automatic resolved on counts not known: on a file with a counts layer and a normalised `X`, such a run read `X` where one a moment later read the layer. The completion also says whether the values refute the log1p record, which a gene selection on stored values reads back (`log_base`), so the wait is for every matrix a plan reads; the state owns it because the run, the form and the price ask the same state | Waiting only when a candidate's counts were not known (a resize lists its catalog unread again, so the condition held almost always, and it missed the log1p refutation); a run that retries a failed completion (the adapter keeps no failed completion, and the next completion asks it) |
| 2026-11-21 | The price's peak adds, beside the chain's arenas, the step whose fills hold the most together, each fill by the rule it counts by | The price was the arena plus the larger of one pass's reader bytes and a graph's check bytes, and no other fill was in it, while the fills of a step run at once beside the arena: one WebKit shared Prepare run of eighteen said "flags: priced 105,720,944 bytes at its peak, the memory model counted 229,904,820" (a fill of the sample field beside the arena). A step's fills overlap each other as well as the arena (QC flags reads up to seven columns at once), so they are summed: the largest single fill would leave the price under the count whenever two are caught together | The largest fill that overlaps the arena; a reader round trip at price time |
| 2026-11-21 | A plan's input says whether it is read on its result's own rows (`ownRows`) | A result column read on its own rows looks up no row and its pieces carry none; without it the price would assume each of QC flags' six metric fills builds the scope's rows of a priority-ordered file (6.7 MB each on Suo), over twice the arena the step is measured against | Every fill priced as if it looked up its rows |
| 2026-12-05 | A fill of one kind is noted only where no other kind's fill of its step was under way at any moment of it; a run's reads of the file's elements are counted at the bytes the store keeps of them | The reader serves a step's fills one after another: at Suo, label purity's labeling, read beside its graph, measured 198 ms for 561,947 codes, where agreement's two labelings, read alone, took 36 ms; agreement was then priced at 415 ms for a run of 73 ms (shared) and 368 for 83 (handed). Its download said 4.5 MB (each code as the four bytes the kernel is handed) for 0.7 MB stored (int8, zlib) | Timing each kind apart and fitting the overlap away (the reader's order is not the page's to see); a stated width a kind of input (the store says each array's own) |
| 2026-12-05 | A landing is measured and priced by its kind (`landingKindOf`: its elements' structures, a labeling whose colors are carried apart) | Label propagation's labeling, its colors carried from `cell_type` (its values read into the page to color them), landed in 121 to 177 ms at Suo; labeling agreement's flags and record, of as many elements, in a few. One sample set by element count priced agreement's landing at propagation's: its price went from 1.3 times its time (in one page, before propagation) to 4 times after | One sample set with a time an element (what an element does at landing differs by kind); a kind a method (two methods landing alike would never share their measurements) |
| 2026-12-06 | A fill is noted only where nothing else of its step goes through the reader at any moment of it, its streams included; an action's own time is kept by kind of run (`actionKindOf`: its method, a ladder by its rungs); a sizing is noted without its wait for a field the page did not hold yet to load | After FX2, labeling agreement's first price at Suo was still 2.1 to 2.3 times its time (151 ms for 65). Taken apart in the scale spec's own run: its labelings were priced from Doublets' read of `sample_ID` (read alone, in a step without a stream: 22 ms, its rate), its action's own time from the median of the heavier runs before it (36 to 64 ms; agreement's own is 4 to 6), and its sizing from the price's own sizing, which waited 37 to 46 ms for `LVL2` to load (the page then keeps it; the run sizes in about 3). With the median by kind and the stream rule alone it still measured 2.28 once (134 ms for 59): the sizing was the rest | A structural kind of action (with a pass or not: runs without one take 4 to 60 ms by method); keeping the reader's own busy state in the page (the reader serves the run's reads one after another, and the step knows each it asked for) |
| 2026-12-07 | A price plans each engine chain the run opens on its own, as the run plans it (`price.js` `runChainsOf`, `chainsPriced`): its chains stop where `chainSplit` stops them, and before a method sized by what it reads that is not the first of its chain (the run plans it without its sizes and sizes it at its turn, `run.js` `requires`); an input an earlier chain made is handed over at the most its maker declares; the run's time is the chains' added, its memory the most of each chain with its fills, its workers the most of any chain | Handed over, every worker holds the whole arena, so a chain of small buffers after one of large ones runs on more workers than the two would together. Batch mixing on Suo (neighbors at 91 made first) was priced as one chain on 1 worker, 1.74 GiB, while the run opened the search on 1 worker and the LISI on 8, 3.32 GiB for its gang and 3.83 GiB counted (Firefox and WebKit, which plan from the memory they assume); its later chain's start was not priced either | One chain priced for a run that opens several |
| 2026-12-09 | The pool's start is priced from the page's own starts: the latest start's time a worker, kept across visits for the machine; 17.5 ms a worker before any start was measured there (in place of 4.5, 2026-11-20) | The pool starts its workers one a frame: eight took 137 to 142 ms on a page's first start (8 first starts, load 6.7 to 9.8; one at 8.8 took 376 ms) and a gang's 118 to 127, against 36 priced. A page's first computation was priced at 0.52 to 0.60 of its time (Pancreas: density in 2D 199 ms priced 118, neighbors 237 and 123, UMAP 507 and 399); with the start priced, 0.96 to 1.20 (191 and 231, 222 and 214, 495 and 489; load 7.5 to 8.0), a later page's first start priced 127 to 132 ms from the one kept for the machine | A new stated constant alone (right for one display's frame rate); the pool's own start whole, whatever its workers |
| 2026-12-09 | One rule takes a run's computing plans out of its plans, their feeds renumbered (`computingPlans`) | The ticket's forecast dropped the plans found or reused and kept their feeds' numbers, so a feed named the plan itself or another; two other places renumbered by hand | Each caller renumbering on its own |
| 2026-12-09 | A method sized by what it reads is sized, and the refusals its sizes decide are made, before its makers run | Condition enrichment refused a sample of two conditions only after the neighbors it needs were made and kept | Sizing once, at its turn |
| 2026-12-09 | A graph an earlier chain of a run makes is priced as the later chain reads it, from the store, by the reader's own rule | Batch mixing's second chain read the neighbors from the store, 51.8 MB of the reader's that the price did not count: 10.7 MB priced against 63.8 counted (the contract's own data) | A second copy of the reader's arithmetic in the price |
| 2026-12-09 | A first run of a recipe whose work the data decide is priced "up to" its most, a ceiling never under its time and held to no factor over it; a run of a recipe the page ran is priced at the work that run did, within 2 times | Palantir stops after 1 refinement of 24 at Pancreas and at Suo. First runs (Chromium, shared, alone): Pancreas up to 2,194 ms for 1,303 (1.68 times), Suo up to 73.4 s for 35.1 (2.09, load 6.2). A second run priced at the most again: Pancreas 1,537 ms for 653 (2.35); at the work the first did: Pancreas 923 for 787 (1.17), Suo 17.4 s for 16.4 (1.06, load 8.8) | Every run "up to"; a recipe known by the program and its parameters alone (a run on other cells, with another seed or other waypoints priced at another result's refinements); the stated rate fitted to one dataset to bring the first price under 2 times |
| 2026-12-09 | Reading some cells holds no more than reading every cell, so the price makes no exception for the reader (`fillPartsMost`, `scopeRowsMostBytes`: 12 bytes a cell for any scope) | A share's rows were gathered, which every cell's are not: the contract's 399 of 400 cells were priced at a peak of 139,848 bytes and all 400 at 135,212 ({ref}`compute-record-mounted`) | The exception kept in the price |
| 2026-12-10 | Fewer cells are offered only where they take less time than the whole run, and a price is planned in slices of the page's thread | The search for fewer cells planned 116 chains on the page's thread, twice a price, and offered 561,946 of 561,947 cells at a longer time: doublets at Suo, handed over, held the page 3.6 s in Firefox, 1.5 s in WebKit and 1.1 s in Chromium. In slices no frame of it is left in any engine | Moving the planner to a worker (the plans are small once the first that fits is found); a cap on the plans tried |
| 2026-12-10 | A first run whose second part is sized by what its first finds (Doublets, Palantir) is priced as a ceiling in time, reads and memory; its repeat at what the first run made (`partMadeOf`) | Planned at its most, doublets' second part took 1.4 GB a worker at Suo, 2 workers in Firefox and WebKit, where at the genes chosen it took 0.57 GB and the run opened it on 6: the price said 1,383 s for 545 and 2.85 GiB for 3.43 counted, under the memory | A stated share of genes (one dataset's); holding the run to the workers its price planned (three times fewer) |
| 2026-12-11 | A share's second part, as the run opens it and as a repeat is priced, is bounded by the same part of the dataset's every cell made of the share's selection: its kernel lays the selection out on every cell (`second.make` of a share's read scales each sample's cells), and each length the first part hands it is scaled from the share's declared length to the whole's | Planned on the room alone, a share broke the owner's rule that a smaller share never holds more than a larger one: doublets at 50,000 cells in 25 samples, 6,000 genes kept a sample, 8 cores handed over: a quarter of the cells 3.37 GiB on 3 workers where every cell held 2.51 GiB on 2, and at equal workers a share kept streams every cell's plan did not. Bounded, over 72 rooms and shares, run and repeat price, none holds more | Bounding by every cell at the most the second part can be (a share then ran on the 2 workers that took where every cell opened on 6); naming a second exception to the rule |
| 2026-12-11 | A ceiling on the status line is "up to 9 s", in the room of "about 9 s"; the (i) says "up to about" of the run and of the step whose time is the ceiling; one function (`timeSaid`) makes a time's kind, its words and its line | "up to about" ran past the narrowest sidebar on 20 lines (`Needs gene selection · up to about 1 min`, 211 of 192 px), and the lay-out spec measured no line (the row it copied was closed); the (i) called the ceiling step "about"; the words were built twice and the kind worked out twice | A shorter title list; a wrap |
| 2026-12-10 | A run fits where the peak its price says is within the room, and the offer of fewer cells is the most whose peak is (`limitOf`) | The limit was judged on the engine's chain alone while the price's peak added the reader's fills, so an offer could name a scope whose stated peak was over the room: UMAP on 2,000 planted cells in a 575 KB room offered 953 cells at a peak of 888,680 bytes; Leiden on 300 cells at 0.99 of its room offered 291 at 449,130 bytes against 388 KB | The fit on the chain alone, the fills said to be outside the room |
| 2026-12-12 | A first price "up to" is a ceiling of work, reads and memory; its time is the most work at the rates the price reads, never under the run's time only while the run goes as fast as them, by the room the most work leaves over the work done | Doublets' first price on shared memory is planned at the run's own plan (every sample at every gene), and both passes of its second part read every gene whatever the selection, so only the PCA's width is over the work done: at Suo, Chromium shared, up to 226 s for 200.5 s (1.13 times), 318 s under outside load in a scale run; the stated rates land 0.82 to 1.20 of the time on quiet runs. Palantir's counts 24 refinements against 1 | Stating the time as never under the run's (true only of the work); pricing Doublets' first run as an estimate held to 2 times while keeping its memory and reads as ceilings (a change to the price rule, not taken) |

#### The price of a method in two parts, and a run's own parts

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | The price plans a method's second part on its own chain, as the run opens it, and says the most of each limit as a bound ("may need up to") | Handed over, the second part holds what it is handed in every worker's arena and can need more than the whole chain (40,000 cells: about 185 MB kept aside where the whole chain kept none) | Pricing both parts as one chain alone |
| 2026-12-03 | A chain opened after an earlier one closed is timed apart from the action's own and priced at this page's openings (`reopenMs`) | The gang's restart (126–130 ms, 8 workers) was counted as Palantir's own action time and raised every later method's price | |
| 2026-12-03 | A run's own parts are priced from the measurements nearest their size (`sizedMs`) | A line by least squares through every size priced a small fill at what larger, scattered ones left at its start (31 ms for 11.6–14 ms) | One line through every measurement |

### Measurements that justify it

`compute-scale.spec`, 2026-11-15 and 16, M1 Pro: the 561,947-cell dataset
opened in the app from a host on this machine, every cell open; the mapped graph
cleared, then `compute.umap {}` (neighbors first: one run, one chain) and
`compute.leiden {}` (the graph that run made, read from the store), then
both again under another option. Each run alone among heavy jobs, under the
memory guard. A step's time includes reading its inputs and storing its
result. The spec ran in four series as the code changed that day: the
first, the second (the notification card and the graph frame cured,
measured rates kept by worker count), the third (a
gang's bytes going through the page on handed-over buffers) and the fourth
(the frame rule judging only a wait, kept copies read with 8 MB in flight).
Two more Chromium runs followed the restating of the programs' rates. The
latest series, of 2026-11-16, ran on the code as built, the page opened as
a deployed site (its bundle, each worker from one file) in a window with a
file system, as a person's browser has it; its frames are in
{ref}`compute-record-frames`.

**Seconds a step, the latest series** (budget in brackets;
{ref}`compute-record-budgets`; "an estimate" is a price marked `estimated`
because the frame rule moved the count after the first run; the load is the
one-minute load average the record holds before and after the run):

| | neighbors | UMAP 2D | Leiden | UMAP again (workers) | load before → after |
| --- | --- | --- | --- | --- | --- |
| Chromium, shared | 5.8 [6] | 28.3 [55] | 9.4 [20] | 32.9 (8) | 10 → 23 |
| Firefox, shared | 6.2 [8] | 46.1 [65] | 7.4 [13] | 47.4 (8) | 13 → 25 |
| WebKit, shared, first | 4.8 [6] | 29.7 [40] | 10.1 [12] | 42.2 (5, an estimate) | 21 → 15 |
| WebKit, shared, second | 4.9 [6] | 27.0 [40] | 9.3 [12] | 46.4 (4, an estimate) | 18 → 10 |
| Chromium, handed | 7.1 [8] | 50.1 [85] | 9.4 [20] | 51.6 (8) | 15 → 20 |
| Firefox, handed | 10.4 [14] | 78.8 [110] | 8.6 [13] | 69.9 (8) | 22 → 19 |
| WebKit, handed, first | 10.7 [14] | 58.4 [60] | **12.7 [12]** | 98.2 (3, an estimate) | 17 → 56 |
| WebKit, handed, second | 6.5 [14] | 44.1 [60] | 10.2 [12] | 44.1 (7, an estimate) | 9 → 34 |

The first WebKit runs had another job's headless Chromium at 100% of a core
beside them; they are not measurements of a budget. Chromium's neighbors on handed-over buffers held its budget here,
at a load of 15.

Earlier series, on the code of their day, are in {doc}`ledger`: Chromium's neighbors on handed-over
buffers took 8.2 s in the third series, 11.9 and 10.3 s in the fourth (2026-11-15, the page served from
the sources) and 8.9 s after the rates were restated, against a budget of 8 s; Firefox's UMAP on
handed-over buffers took 77.6 s in the third series and 68.1 s in the fourth.

**Budget misses, every one seen that day**, each beside the load it ran at:

| Step | Took, budget | Load |
| --- | --- | --- |
| Chromium, handed, neighbors | 14.4 s, 8 | 23 → 29 |
| the same | 8.3 s, 8 | 13 → 28 |
| the same | 8.5 s, 8 | 32 → 38 |
| the same | 8.2 s, 8 | 53 → 45 |
| Chromium, shared, neighbors | 6.1 s, 6 | 8 → 16 |
| Firefox, shared, neighbors | 8.1 s, 8 | 45 → 31 |
| Firefox, shared, Leiden | 14.4 s, 13 | 26 → 37 |
| WebKit, shared, Leiden | 12.4 s, 12 | 25 → 48 |
| Chromium, handed, neighbors (the fourth series) | 11.9 s, 8 | 33 → 27 |
| the same | 10.3 s, 8 | 35 → 44 |
| the same, the code before the frame rule's change | 9.7 s, 8 | 24 → 12 |
| the same, the code with it | 8.4 s, 8 | 18 → 34 |
| the same, after the rates were restated | 8.9 s, 8 | 25 → 16 |
| WebKit, handed, Leiden (latest series, beside another job's browser) | 12.7 s, 12 | 17 → 56 |

Chromium's neighbors step on handed-over buffers is the one budget that
keeps missing, and it follows the machine's load, not a change of the code:
run in turn on the code before and with the frame rule's change, it took 7.3
and 9.7 s before (loads of 10 and 24) and 7.2 and 8.4 s with it (loads of 6
and 18).

The chain's budget (the two runs: neighbors, UMAP, Leiden) held in every
run of the latest series (shared 43.5 / 59.7 / 44.6 s against 75 / 85 / 55,
handed 66.6 / 97.8 / 81.8 s against 115 / 135 / 85, Chromium / Firefox /
WebKit, the first WebKit runs). It held in the first series, the latest run
of each configuration: shared 50.1 / 61.5 / 45.0 s
against 75 / 85 / 55, handed 64.7 / 105.9 / 76.8 s against 115 / 135 / 85
(Chromium / Firefox / WebKit, at loads of 7 to 68), and in the earlier runs
of that series (the slowest: Chromium on handed-over buffers, 91.2 s against
115). Chromium on handed-over buffers ran neighbors in 6.8 s once, at a
load of 7 → 10.

**Peak memory of the browser's processes** (binary gigabytes; bar 3 shared, 5
handed):

| | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| Shared, latest series | 1.53 | 2.25 | 2.47 (2.74 in the second run) |
| Handed, latest series | 4.03 | 4.00 | 3.18 (4.71 in the second run) |

The first to the fourth series, on the code of their day ({doc}`ledger`), peaked at 1.68 to 2.69 on shared
memory and 3.08 to 4.78 on handed-over buffers.

What the memory model counted for a run against what was priced (the same
in every engine): the UMAP run 0.32 / 0.32 on shared memory and 2.37 / 2.37
on handed-over buffers; Leiden 0.31 counted against 0.41 priced. The browser
grew by 0.8 to 1.5 during the UMAP run on shared memory, against 0.32
counted for the run: the rest was not measured apart (what the page and the
reader hold of the results: the mapped graph's edges, the store's writes).

**The price of time**, seconds, said before each run against what the run
took (second series; "est." is a price marked `estimated`):

| | UMAP run | Leiden | UMAP again | Leiden again |
| --- | --- | --- | --- | --- |
| Chromium, shared | **75.9 est. / 36.2** | 11.0 est. / 9.0 | 23.9 / 33.3 | 7.7 / 11.2 |
| Firefox, shared | 75.9 est. / 59.0 | 11.0 est. / 7.8 | 39.6 / 47.8 | 6.8 / 8.1 |
| WebKit, shared | **75.9 est. / 32.9** | 11.0 est. / 9.9 | 20.6 / 29.4 | 8.6 / 15.9 |
| Chromium, handed | 77.3 est. / 69.5 | 11.0 est. / 8.3 | 47.6 / 56.4 | 7.1 / 8.2 |
| Firefox, handed | 77.3 est. / 90.4 | 11.0 est. / 9.4 | 159.1 est. on 3 / 132.8 | 8.3 / 9.2 |
| WebKit, handed | 77.3 est. / 51.8 | 11.0 est. / 10.9 | 69.1 est. on 4 / 73.9 | 9.7 / 10.8 |

Every price made from measured rates is within a factor of 2 of the run, in
this series and in the two after it (in the third, the second UMAP in
Firefox on handed-over buffers was priced 61.5 s on 8 workers and took
96.5 s at a load of 69). The misses, in bold, were first prices from the
rates the programs stated then, one number for both transports: 2.1 times
the run in Chromium and 2.3 times in WebKit on shared memory here, and the
same in the two series after (75.9 s said against 36.3 s in WebKit in the
third; against 36.4 s in Chromium and 32.0 s in WebKit in the latest).

**The stated rates, restated.** A program now states its rates for each
transport, as the middle of the three engines. The middle run of each
engine over 32 distinct scale records of that day (14 on shared memory, 18
on handed-over buffers, at loads of 5 to 53), seconds a step on 8 workers,
with what the stated rates priced the step at before and price it at now:

| | Chromium | Firefox | WebKit | middle | said before | said now |
| --- | --- | --- | --- | --- | --- | --- |
| neighbors, shared | 5.4 | 6.1 | 4.8 | 5.4 | 5.30 | 5.30 |
| UMAP, shared | 32.2 | 46.6 | 28.0 | 32.2 | 70.65 | 32.43 |
| Leiden, shared | 9.1 | 7.8 | 10.2 | 9.1 | 10.95 | 9.17 |
| neighbors, handed | 8.4 | 11.7 | 7.2 | 8.4 | 6.64 | 8.44 |
| UMAP, handed | 60.1 | 77.6 | 47.3 | 60.1 | 70.65 | 58.89 |
| Leiden, handed | 8.4 | 9.4 | 10.6 | 9.4 | 10.95 | 9.17 |

Against every one of the 32 records the restated first price is 0.59 to
1.44 of the time taken, none outside a factor of 2: neighbors 0.59 to 1.29,
UMAP 0.63 to 1.44, Leiden 0.74 to 1.25, the UMAP run (neighbors and UMAP)
0.64 to 1.38. The numbers: a layout epoch 120 ns a count before, 55 on
shared memory and 100 on handed-over buffers now; Leiden's `iterate` 430 to
360 and `finish` 11 to 9.3, the same on both (a resolution runs on one
worker); the search and the weights unchanged on shared memory and each
phase 1.27 times that on handed-over buffers. Two runs on the restated
rates (Chromium):

| Chromium | load | the UMAP run, said / took | Leiden, said / took |
| --- | --- | --- | --- |
| shared | 16 → 27 | 37.7 est. / 39.0 s | 9.2 est. / 9.8 s |
| handed | 25 → 16 | 67.3 est. / 67.7 s | 9.2 est. / 9.8 s |

The latest series ran on the restated rates in all three engines. The first
price of the UMAP run (37.7 s said on shared memory, 67.3 s on handed-over
buffers, by the stated rates) was 0.71 to 1.30 of the time taken, Leiden's
(9.2 s) 0.71 to 1.22, and every price of the series, from measured rates
too, 0.68 to 1.30.

**One result.** In the first series the digests of the seven elements the
two runs write (distances, connectivities and the `uns` record of
neighbors; `X_umap` and its record; `leiden` and its record) are equal in
all nine records made (six, and three more on a later build). In the second
and the last series the nine elements a record ends with (the neighbors'
three; `leiden` and its record; the second layout, which replaced the first
under `X_umap`, and its record; `leiden_r1.1` and its record) are equal in
all twelve records, on gangs of 8, 7, 6, 5, 4 and 3 workers. The five
elements every series holds (the neighbors' three, `leiden` and its record)
are the same bytes in all of them: 34 clusters, modularity 0.92134, no cell
left out. In Node the stored graph and labels equal one thread's on both
transports.

**A long day** (`compute-long-day.spec`, a 300-cell picked file, three
engines): 8 replaced clusterings, 3 replaced graphs, a UMAP, a scope of
categories, undo and redo, a branch, a removal with dependants, a run
stopped at landing. At the end the queue is empty and no `compute` part is
counted; the cells of a scope are counted while a mounted result was
computed on them and no longer; the catalog holds every result a step
names, plus the one that never landed; after the tab is gone
it holds exactly what the history's references name, with fewer
intermediates than before.

**The failure paths**, each a contract test with no step, nothing kept and
the chain's memory given back: a worker that fails mid-run (a refusal), a
read superseded, storage refused, the dataset's recorder replaced mid-run (a
cancellation of kind `closed`), stopped while queued, while computing and
while landing. A tab hidden mid-run is a spec: the run goes on and lands
(its visibility is simulated; no real background tab was used).

**The price against the time, a first run in a fresh browser** (2026-11-18 and
19, Chromium, alone). Before the parts above, workflow 1's acceptance walk
priced QC metrics 3.4 to 4.9 times under, QC flags 2.2 to 2.4 times over, gene
selection 3.5 times under and the PBMC's PCA 3.5 times under; on Suo QC flags
was priced at 8 to 26 ms and took 0.9 s, handed PCA at 20.5 s and took 55 s.
On the final code, with the stated rates restated as one worker of a full gang
({ref}`compute-record-engine`), Suo's Prepare (price / time, s; 3 runs shared,
5 handed, each started at a one-minute load of 3.3 to 3.8):

| Step | Shared | Handed |
| --- | --- | --- |
| QC metrics | 1.87–2.14 / 2.70–2.71 | 2.01–2.10 / 2.71–2.77 |
| QC flags | 0.19 / 0.14–0.15 | 0.22–0.23 / 0.15–0.17 |
| Deviance | 4.72–4.73 / 4.65–4.72 | 4.84–4.94 / 4.91–4.98 |
| seurat_v3 | 2.56–2.59 / 2.39 | 2.70–2.75 / 2.45–2.50 |
| PCA | 26.60–26.62 / 26.36–26.73 | 29.95–30.03 / 29.68–30.55 |
| Neighbors on `X_pca` | 8.69–8.71 / 9.68–9.85 | 11.36–11.38 / 13.69–13.84 |

Every step is priced at 0.69 to 1.48 of its time (0.72 to 1.73 before the
restating). The graph runs (3 a transport: UMAP with neighbors, Leiden, both
again): 0.81 to 1.09. The second Leiden is priced from the first's times, not
estimated, in all 12 graph runs. The PBMC (the six steps dispatched as actions,
3 runs a transport): PCA 6.96–7.00 / 8.10–8.31 s shared and 7.50–7.54 /
8.68–8.86 handed; UMAP 1.33 / 1.13–1.14 and 1.81–1.86 / 1.35–1.45; Leiden 0.20
/ 0.13–0.14 and 0.20–0.23 / 0.14. Workflow 1's walk, price → time (ms):

| Step | Synthetic | PBMC |
| --- | --- | --- |
| QC metrics | 382 → 250 | 920 → 1,015 |
| QC flags | 28 → 50 | 44 → 48 |
| Gene selection | 191 → 280 | 1,719 → 1,949 |
| PCA | 2,458 → 3,057 | 6,780 → 8,534 |
| UMAP | 422 → 517 | 1,507 → 1,280 |
| Leiden | 64 → 65 | 145 → 130 |

**QC's first price, which varied 2.7 to 9.5 s on one code path**, recorded term
by term on Suo in fresh browsers. Quiet (load 3 to 5, six runs, handed): the
read term 1.67 to 2.20 s, QC priced 2.52 to 3.05 s for 2.70 to 2.76 s, from a
round trip under load of 1.85 to 2.45 ms. Beside eight CPU burners (load 10 to
13, six runs): the round trip under load 2.49 to 5.01 ms, the price 1.80 to
4.30 s for 3.20 to 4.58 s, and once the link at 99 requests at once (an
HTTP/1.1 host taken for one that multiplexes). The decoders' rate (0.38 to 0.69
GB/s every decoder together) never bound: their term was 0.5 to 0.9 s against
1.7 to 3.4 s of transfer. So the measurement took in the opening's moment and
the protocol misread, not the decode rate; with the host of this machine priced
at rest and an `http:` host known as HTTP/1.1 ({ref}`compute-record-pass`), QC's
first price on Suo is 1.95 to 2.27 s for 2.69 to 2.79 s in every run.

**Fills after the computed store's faster read** (ms for elements; load 15 to
20):

| Kind | Small | Middle | Large | Stated |
| --- | --- | --- | --- | --- |
| `result` (QC metrics' columns) | 18,000: 7 | 70,614: 10 | 3,371,682: 69 to 83 | 6.5 ms + 20 ns |
| `computed` (a kept latent) | 145,250: 4 | 528,250: 7 to 10 | 28,097,350: 151 to 191 | 4 ms + 6 ns |
| `read` (the file's latent) | | | 13,486,728: 201 to 427 | 6 ms + 22 ns |
| `graph:computed` | 151,379 to 156,139: 12 to 15 | 444,205 to 492,419: 21 to 33 | 25.7 to 26.3 M: 837 to 1,085 | 10 ms + 36 ns |
| `graph` (the file's) | | | 26,240,487: 1,298 to 1,645 | 6 ms + 60 ns |

Handed PCA's exchange of its products to every member measured 1.17 ns a byte
on 8 workers and its gather 0.81 (then `HANDED_EXCHANGE_NS` 1.3 for a member
receiving the whole buffer, from that exchange): eleven such exchanges of Suo's
270 MB, about 3.5 s of the run, unpriced until then. The fold has since taken
them out of PCA and the step that made them is gone, so the stated rate is a
gather's: handed PCA's gather of Ỹ (259 MiB, the largest gather of any program)
measured 0.13 to 0.52 ns a byte on 8 workers over 13 scale runs of Suo's
Prepare, median 0.139; 0.139 × 8/7 = 0.16 for a member receiving the whole
buffer. QC's and the totals' gathers (a few MB each) measure 0.1 to 0.4 ns a
byte, where the clock's step is most of the time; on a price it moves little
(handed PCA's gather priced 0.04 s instead of 0.31 s before a run has timed it).
The pool's start: 186 to 229 ms for 8 workers from the sources; 27 to 48 ms
from the bundle, all at once; 137 to 142 ms since the workers are started one a
frame (`STATED_WORKER_START_MS`, Decisions).

**The price of a step that takes milliseconds** (2026-11-20, Chromium, the PBMC
from its `.h5`, an instrumented copy of the tree logging every stage of a run on
one clock; one-minute load 1.3 to 6):

- QC flags right after QC metrics, 7 runs (4 shared, 3 handed): the run 66 to 81
  ms. The gang's restart after QC's close took 60 to 64 ms; the price, asked the
  moment the queue is idle (20 to 40 ms after the close), had 0 to 2.3 ms of it
  left (the restart was over in 5 of 7), and counted 37.7 to 44.6 ms (the pool's
  whole start, as no gang start had been measured yet). The run itself waited 0
  ms for it: it opened its chain 33 to 40 ms after it was asked, after its
  stages.
- The same runs cut into what the price counts and what it does not: stages
  before its turn 2 to 11 ms, its claim 2 to 13 ms, the chain's opening 1 ms, the
  step on the chain 15 to 31 ms (the gang's start of the step 1.4 to 3.3 ms, under
  the fill of its inputs, 6 to 26 ms; its phases 6 to 13 ms), reading its answer
  0.4 ms, storing 4 to 15 ms, from storing to landing 4.5 ms (the history's
  reading), landing 10 to 23 ms, and from landing to its step recorded 8 to 10
  ms. The action's own, everything but its step, storing, landing and the start:
  18 to 38 ms.
- Every Prepare step's own (the same measure): QC metrics 31 to 40 ms on the PBMC
  and 33 to 34 on Suo, QC flags 18 to 38 and 7, the deviance 23 to 29 and 23 to
  25, seurat_v3 21 to 25 and 24 to 25. Hence one term for every method, the
  median of what the page measured, stated at 25 ms.
- After the fix, each run alone: the PBMC's six steps in a fresh browser each
  (QC metrics, QC flags, the deviance, PCA, UMAP, Leiden), 15 of 15 runs with
  every step within its factor of 2 (8 handed, 7 shared; one-minute load 6.5 to
  12.8). Price over time: QC flags 0.76 to 1.12 (0.06 to 0.08 s for 0.07 to 0.08
  s), QC metrics 0.72 to 0.78, the deviance 0.95 to 1.00, PCA 0.79 to 0.84, UMAP
  1.00 to 1.23, Leiden 1.25 to 1.33. The workflow walk's price test (Run to
  landed, each result shown), both datasets, 3 runs: all pass; the PBMC's QC
  flags priced 64 to 69 ms for 47 to 48 ms (76 to 77 for 48 to 51 before). The
  scale spec's Suo Prepare, one run a transport (load 8.5 to 9): every step
  within its factor of 2.

**Times on a page in headless Chromium on a large dataset include the software
GL's frames** (about 0.65 s a frame of Suo, during which the page's main thread
is blocked; {ref}`compute-record-store`, Measurements): a step that lands while
the viewer redraws is that much slower there than on a GPU.

**The price of memory against what the model counts** (2026-11-21). The
contract case that holds every fill of QC flags' one step at its first piece (a
300-cell counts page, the computation's credit kept back) priced 106,900 bytes
at its peak against 822,190,484 counted before the rule (seven fills of
117,440,512 bytes), and prices 143,500 against 127,600 counted after (the arena
106,900; the seven fills 1,500 to 4,800 bytes each; the fills' part priced at
1.4 times what they held). Suo, shared, Prepare (`compute-scale.spec`, alone,
`HEAVY_LOAD=8`, loads 6 to 13 through the runs), three runs in Chromium and
three in WebKit, MB priced against counted at the sampler's highest:

| Step | priced | counted, Chromium | counted, WebKit |
| --- | --- | --- | --- |
| QC metrics | 362.3 | 325.4 | 325.4 to 342.0 |
| QC flags | 169.8 (105.7 before: the arena alone) | 105.7 | 105.7 |
| gene selection (deviance) | 587.1 | 576.3 to 584.0 | 567.3 to 583.8 |
| gene selection (seurat_v3) | 574.5 | 554.7 to 571.4 | 554.7 to 571.4 |
| PCA | 1,047.7 | 988.5 to 1,005.1 | 1,005.2 to 1,006.5 |
| neighbors | 688.9 | 571.5 | 688.9 |

Every step is priced at or above its count in all six runs. In WebKit the
sampler caught neighbors' latent fill each time: 117,440,464 bytes counted for
it, the price the same to the byte. Before, the first gene selection was priced
14.6 to 14.9 MB under its count in every run (the pass's rows priced at 4 bytes
a row against the 12 a priority-ordered file's rows hold, and its order's fill
unpriced), and neighbors 117 MB under in a run that caught its fill. Times are
unchanged within the runs' spread. One WebKit run failed on PCA's frame (58 ms
through Playwright: the inspector's, {ref}`compute-record-frames`).

**The pass priced and counted by one function** (2026-11-22). The contract case
of a pass over a 360-entry matrix (CSR with int32 and with float64 values,
dense, CSC) counted 134,223,032 bytes before, within the 21,536 its matrix can
hold after, and a small pass is priced under the two slabs it was counted at
before, on both transports and orientations. `compute-scale.spec` 'Suo, shared: Prepare'
and 'Suo, handed: Prepare' in Chromium, each run twice alone
(`HEAVY_LOAD=8`, loads 5.2 to 10.1), GiB priced against counted at the
sampler's highest:

| Step | shared | handed |
| --- | --- | --- |
| QC metrics | 0.39 / 0.34 to 0.35 | 1.35 / 1.21 to 1.24 |
| QC flags | 0.16 / 0.10 | 0.40 / 0.34 |
| gene selection (deviance) | 0.89 / 0.58 | 1.05 / 0.72 to 0.74 |
| gene selection (seurat_v3) | 0.88 / 0.55 to 0.57 | 0.93 / 0.60 to 0.61 |
| PCA | 1.32 / 0.95 to 0.97 | 5.10 / 4.41 |
| neighbors | 0.64 / 0.53 to 0.64 | 4.23 / 4.12 |

Every step is priced at or above its count and within twice it, every time
within its factor, every longest frame 17 ms. Against the table above, QC
metrics' reads of Suo's float64-valued matrix are now counted at 12 bytes an
entry (325 MB → 0.34 GiB), and gene selection's price rose (587 MB → 0.89 GiB)
by its held stream's posted blocks (Known limits). Times are unchanged within
the runs' spread.

#### A run's own parts, priced from runs of their size

**The price of a run's own parts** (Pancreas, Chromium, alone, load 7.2–8.3).
Before: after a Palantir run, DPT with its map made first priced 183 ms
against 37 ms, and DPT on a kept map 99 ms against 39 ms; on a page that had
run DPT alone it was priced within its time (63–89 ms against 63–107 ms, both
transports). After: Palantir's action's own time 16 ms (was 138); after a
Palantir run, DPT with its map made first priced 55 ms against 35 ms, and DPT
on a kept map priced 64–102 ms against a run of 60–94 ms from Run to its
result landed.

### Tried and reverted

| What | Why it went |
| --- | --- |
| The claim in the plan | It held the writing lock across the queue, and needed a page-side table of writes under way to keep two runs of one recipe from waiting on each other |
| A price of reads and storing by the byte | It needs each output's size before the run; what a method's run took a cell beside its programs is measured instead |
| What a method's run took a cell beside its programs, as one rate | It folded a fill's fixed time, the store's and the landing's into a rate a cell: a short step on a small file was priced near 0 (QC flags 0 → 58 ms) and a large one far under. Fills, storing and landing are now parts of their own |
| One fill rate for every read | It could not price both a kept result's latent (6 ns an element) and the file's (22 ns) within the factor |
| Stated rates at the middle of the files | A call's fixed time (the ring through the page, code run cold in each worker) is most of a small phase's time on a small file, and folded into a rate a count it overstated a large file by up to fifty times (QC flags' `group`, stated at 400 ns, is 8.3 ns of work on Suo) |
| Measuring the decode rate without the decode pool's queue, for QC's first price | The decode term never binds QC's first price on Suo (Measurements) |
| A separate queue event for a step | `progress` carries the step and the phase |
| A step applied again in place with a changed recipe mounted as not made | A result never computed has nothing to mount: no categories, no width, no digests. It is refused and the step kept, flagged |
| A price that named its scope to the reader | Every change of a form left a scope behind |
| `compute.remove` and `compute.result` naming a result with no annotation | A replay on another dataset did not follow the name to the key written there; the string is annotated `x-array: 'slot/key'` |
| A reader round trip at price time that would say each fill's parts exactly | A price is asked on every change of a form, and for a scope it was not told of the reader does not know the cells, so it could not be exact where the bound is loosest (a share); what the plan already knows gives a bound within twice what the fills hold |

### Known limits and open items

- **The first price of a method on a machine that has not run it** comes
  from the programs' stated rates, which are of one machine (above): on
  another it is off by that machine's speed, and on one worker a layout is
  priced up to twice over ({ref}`compute-record-numerics`). From the first
  run on, the machine's own rates price it.
- **The scale gate holds a ceiling's time to at least the run's** (`compute-run-measure.mjs`
  `timeHeldToPrice`: an "up to" price that did not do its most work holds where its time is not under the run's;
  {doc}`02_budgets_and_acceptance` states the rule so). A ceiling is of work; its time holds only at the rates the
  price reads. Doublets' first run on shared memory leaves the room of the PCA's width alone over the work done, so
  its check rests on the rates' error (above). Changing the rule (an estimate for a run with no room of work, or a
  margin in the check) is a decision on the price rule, not taken.
- **Show when done sees only what the history records**: while recording is
  paused, or a domain's recording is off, nothing holds a result back; and
  before the dataset's history records, what the opening does (its starting
  view, its first coloring) is no one's doing either.
- **A camera glide is stopped** when a run asked with Show when done ends
  its work (the gesture is settled before the landing is judged).
- **A replay of steps from another history shows a step that was held back
  when it was recorded**: the replay finds no record here and shows what the
  step asked.
- **`downloadBytes` counts what a run's reads of the file's elements fetch**
  (each `obs`, `obsm` and `obsp` element at the bytes the store keeps of it,
  `compute-reads.js` `storedReadBytes`; where the store cannot say without
  reading, its values at the width it stores them), also when the browser
  already holds them (the status line reads `fetchBytes` instead); for a scope
  of fewer cells, the scope's share of them, as the matrix's facts are priced.
  A gene column and the gene names count a byte a gene, a result's elements
  their values' bytes.
- **A call's fixed time is no term of its own.** On handed-over buffers a call
  costs one to four milliseconds beyond its work at eight workers (the ring
  through the page, code run cold in each worker): a short step on a small file
  is priced a few milliseconds under for each call (QC flags on the synthetic
  file: 28 ms for 50). Counting it needs each program to state how many calls
  its plan makes, which the engine's completeness test can hold as it holds the
  phases.
- **One rate a phase across value kinds.** PCA's readers make Pearson residuals
  inside their calls and log1p values are taken out at `values`' rate; a
  reader's rate measured on a Pearson run is kept under the same key as one
  measured on log1p values.
- **The gang's start of a step** (posting its start, loading the program on a
  worker that has not run it, its arena and the kernels' instance: 0.5 to 4 ms a
  step on this machine) is priced by no term. A step the reader feeds waits for
  its inputs meanwhile, which its fills price; a later step of a chain fed by an
  earlier one waits for it alone.
- **A result made again on first need** (`run.js` `make`) is priced with an
  action's own time though it records no step (it claims, computes and stores
  without the dispatcher's stages): its price is over by the history's part of
  it, about 15 ms.
- **The offer of fewer cells is the most that fit only where the fit grows with
  the cells** (it is a binary search). A plan's fixed part makes small sizes jump:
  neighbors on a 300-cell file needs 145 KB for 10 to 100 cells and 209 KB from 150,
  so in half the least room every cell needs no size fits, and the line says the run
  may not fit with no offer.
- **The price holds no part for the store's write buffers.**
- **A resident stream is priced at its whole held traversal posted at once**
  ({ref}`compute-record-pass`, Known limits): gene selection on Suo, shared, is
  priced 0.89 GiB for 0.58 GiB counted.
- **`recipe.inputs[].from.file` is the dataset's id as the page names it**,
  not a digest of the file's version: the page does not hold that digest,
  and it differs each opening for a file without a version.
- **A result made again whose recipe names both an input mounted no more
  and another whose values are not here** cannot read the first from the
  store; no test covers it.
- **A run that ends is in the queue's state until its chain is closed**, a
  few milliseconds after its action answered (`queue.whenIdle()`).
- **A fill in flight when the cells are read again** (a growth step, Apply)
  ends the run as superseded: the run is the person's to start again.
- **Not covered by a test:** the factor of 2 between price and time at
  fixture sizes (the contract test holds that a share is never priced above
  a larger one, at 10, 25, 50 and 100% for the three methods, and that a
  price after a run rests on measured rates; the factor is held by the scale
  spec on this machine).
- **The scale spec is no part of a hosted runner's suite**: it is held to
  this machine's budgets and needs the datasets repository beside the
  checkout.
- The frames during a run: {ref}`compute-record-frames`.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| Compute on the page | `app/compute/actions.js` (`installCompute`), `app/main.js` | browser `action-catalog-coverage.spec` |
| What a run reads and writes | `app/compute/resolve.js` (`matrixNamed`, `planInto`), `app/compute/candidates.js` (`matrixRead`) | `compute-run-contract` |
| The catalog's completion a plan waits for | `app/state/managers/mapping-manager.js` (`beginMappingCompletion`, `whenMappingCompleted`), `app/state/managers/mapping-groups.js` (`expressionHoldsCounts`), `app/dataset/publication.js` (`completePublishedMapping`), `data/base-anndata-adapter.js` (`completeMappingCandidates`) | `compute-run-paths-contract` (Automatic asked before the completion reads the counts it names; a run asked while the catalog completes reads the mapping it leaves), `data-mapping-groups-contract` (a completion waited for until it settles, either way), `computed-domain-contract` (a completion read before a mount and answered after it), browser `compute-rows.spec` |
| The stages, a result made again | `app/compute/run.js` | `compute-run-contract` (in core: one chain end to end on both transports, the price, the plans, the passes, PCA held where the room holds it, the chain's split and the latent copy; real kernels on real threads, the store on disk, a real history; `tests/helpers/compute-page.mjs`), `compute-run-paths-contract` (the other paths: UMAP over PCA in one chain, a worker that ends and the other failures, the stopped passes, a modality's scope, refusals), `compute-history-contract` (the history of a computed step: replayed on another dataset, made again from its recipe and refused for what the file no longer holds, undo, redo, a branch, out of date, a delete applied again, Show when done) |
| The queue | `app/compute/queue.js`, `app/jobs/cancellable-job.js` | `compute-run-contract`, `cancellable-job-contract` (a card that ends with a button), browser `compute-rows.spec` |
| The price | `app/compute/price.js` (`besideMs`, `fillKindOf`, `STATED_FILLS`, `STATED_STORE`, `STATED_LANDING`, `actionMs`, `STATED_ACTION`, `noteAction`, `sizedMs`, `noteReopen`, `reopenMs`, `withSecondParts`), `app/compute/landing.js` (`shownElements`), `app/compute/run.js` (`ActionTime`), `app/worker-pool/worker-pool.js` (`startWaitMs`), `numerics/program.js` (`workOf`, `exchangesOf`, `workWithinOf`) | `compute-run-contract` (measured rates, the run's own plan, a share never above a larger one, a matrix whose first values fail once, a held stream never priced above reading it again), `compute-methods-contract` (every phase and exchange a plan makes stated with a rate on each transport), browser `compute-scale.spec` and `compute-workflow-counts.spec` (each step within twice its price; alone) |
| The landing, the rows | `app/compute/landing.js`, `app/compute/results.js` | `compute-history-contract` (Show when done on a real history: nothing between, a person's step, an agent's step, another view in focus, a gesture ended by a settler, a theme change, undo then redo, a second run queued, an agent's call, a run's own chain, a replay elsewhere and in the same history, a delete's re-apply), browser `compute-first-class.spec`, `compute-rows.spec` (a result held back, its card and its row's Show) |
| The budgets, one result, memory | | browser `compute-scale.spec` (records in `test-results/compute-scale/`), `compute-long-day.spec` |

#### The price of a method in two parts, and a run's own parts

| What | Code | Tests |
| --- | --- | --- |
| The price's parts | `app/compute/price.js` (`withSecondParts`, `sizedMs`, `noteReopen`, `reopenMs`), `app/worker-pool/kernel-run.js` (`priceChain`'s `bounded`, `nearestMeasuredMs`) | `compute-run-contract`, `kernel-run-contract`; browser `compute-status-line.spec` |
| A run that may not fit, and the cells it would fit at | `app/compute/price.js` (`limitOf`, `smallerOf`, `besideBytesOf`), `app/compute/ui/family-row.js` | `compute-run-contract` (on both transports: in half the room every cell needs, the offer is the most cells that fit; that share has no limit, costs the offer's time and peak and runs; one cell more has the limit), browser `compute-status-line.spec` (the line a warning on one line at both sidebar widths, Run on, the (i) naming the cells `compute.price` offers) |
| A price "up to"; a repeat at the work done; a run's computing plans; sized before its makers | `app/worker-pool/kernel-run.js` (`doneOf`), `numerics/program.js` (`workAtMost`), `app/compute/price.js` (`computingPlans`, `readAcrossChains`), `app/compute/resolve.js` (`sizedPlan`, `refuseSized`), `app/compute/run.js` (`requires`) | `kernel-run-contract`, `compute-run-contract`, `compute-resolve-contract` |

