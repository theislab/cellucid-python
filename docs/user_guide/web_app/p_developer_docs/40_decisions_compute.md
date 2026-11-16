# Decision record: Compute

This page answers: **"Why is Compute (calculating new data in the browser:
neighbors, embeddings, clusters, and what follows them) built the way it is:
where the numbers are computed, where a result is kept, how it becomes data
every other part of the app reads, and how a computation is an action in the
history?"** It records the decisions with their dates, what was measured in
each engine, what was tried and dropped, and what is still open. Update this
page in the same change as the code it describes.

## At a glance

**Audience**
- Developers adding a method or a kernel program, or changing the worker
  pool, the computed store, the reader's mounted view, how a long
  computation is dispatched, queued, priced and recorded, the Compute rows of
  the Analysis panel, or how a computed result travels in a session file, a
  saved AnnData and the Python and R packages.

**Time**
- 90 minutes whole; each part can be read alone, and each has the same six
  sections.

**Prerequisites**
- {doc}`20_read_path_architecture` (the reader), {doc}`29_action_layer_domains_and_history`
  (actions and the history), {doc}`27_decisions_memory_model` (what is
  counted), {doc}`23_decisions_partial_reading` (kept data and its catalog),
  {doc}`39_decisions_cross_origin_isolation` (when memory is shared with
  workers).

:::{note}
Paths are under `cellucid/assets/js/` (the web repository) unless they name
another repository or `scripts/`. Tests are files of `cellucid/tests/`
(`<name>.test.mjs`) and `cellucid/tests/browser/` (`<name>.spec.mjs`).
:::

### The idea

A computation makes **AnnData elements** (an `obs` column, an `obsm` array,
an `obsp` graph, an `uns` record) under scanpy's own keys. They are written
into a store this browser keeps (the computed store), and the reader presents
them as part of the open dataset, so coloring, filters, the data mapping, the
views, the edges, the analyses, figure export, the agents' reads and the
saved AnnData meet a computed array through the call that reads a stored one.
What the history holds of a computation is its **recipe** (every value its
numbers depend on) and the digests of what it made, never its bytes: the
bytes are a cache of the recipe, kept in storage, removed when room is
needed and made again when they are read.

Three methods exist: `neighbors`, `umap` and `leiden`. The rest of the page
is what they stand on.

### The parts

| Part | What it covers |
| --- | --- |
| {ref}`compute-record-methods` | a method declared once, and what is derived from it; recipes, names and keys |
| {ref}`compute-record-numerics` | the elementary functions, the graph's weights, the UMAP layout, Leiden |
| {ref}`compute-record-neighbors` | the approximate and the exact search, their parameters' rule, recall |
| {ref}`compute-record-engine` | kernel programs, the worker gang, shared memory and handed-over buffers, the worker count |
| {ref}`compute-record-store` | where a result's bytes are kept and how they are checked |
| {ref}`compute-record-mounted` | computed elements as elements of the open dataset; the reads a computation makes |
| {ref}`compute-record-actions` | an action that requires others first and prepares its result by long work |
| {ref}`compute-record-domain` | the `computed` state domain and the page's side of a mount |
| {ref}`compute-record-run` | the run, the queue, the price and the landing |
| {ref}`compute-record-rows` | the Compute rows of the Analysis panel and the Computed list |
| {ref}`compute-record-pool` | the history's arrays in storage; an embedding or a graph pushed from a notebook |
| {ref}`compute-record-travel` | the session file, Save AnnData, Python and R |
| {ref}`compute-record-frames` | the page's frames while a computation runs |

### What the measurements were taken on

Unless a table says otherwise: an Apple M1 Pro laptop (8 performance and 2
efficiency cores, 16 GB), macOS, on 2026-11-15; the browsers are Playwright's
builds (Chromium 158.0.8127.18, Firefox 159.0, WebKit 27.2), "three engines"
means those three, and Node is 26.11.1. The machine was shared with other
work throughout, so **each time is given with the machine's load average
beside it** (a load of 10 is every core busy); byte counts, digests, recall
and counts carry no such noise. A heavy run ran alone among heavy jobs, and
any run whose memory was not known beforehand ran under a guard that would
have ended it at 15% free memory (it never fired).

"The 561,947-cell dataset" is the sample dataset Suo (the developing human
immune system) as the datasets repository publishes it: a priority-ordered
AnnData Zarr with a stored 24-column latent space (`scanvi`, 54 MB) and a
stored neighbor graph of 12,558,296 entries. `n_neighbors` 15 is 14 other
cells a cell (k = 14).

(compute-record-budgets)=
### The budgets, and what was measured against them

The scale bar is that dataset at full size, in three engines, on a page that
shares memory with its workers and on one that does not. The budgets below
were set from prototypes of each kernel measured on 2026-11-12, at about 1.6
times the prototype's time, to hold the noise of a busy machine and a cold
page. They
are budgets of this machine, held by `compute-scale.spec` (which no hosted
runner runs), not limits of the product. Seconds; Chromium / Firefox /
WebKit.

| Step | Shared memory, budget | Handed-over buffers, budget |
| --- | --- | --- |
| Neighbors, `n_neighbors` 15 | 6 / 8 / 6 | 8 / 14 / 14 |
| UMAP in 2 dimensions, 300 epochs | 55 / 65 / 40 | 85 / 110 / 60 |
| Leiden, resolution 1, 2 iterations | 20 / 13 / 12 | 20 / 13 / 12 |
| The chain: neighbors, UMAP, Leiden | 75 / 85 / 55 | 115 / 135 / 85 |
| Peak memory of the browser's processes | 3 GiB | 5 GiB |
| The page's longest frame during any run | 50 ms | 50 ms |
| The price said before a run | the run's time and memory within a factor of 2 | the same |

What the product measured against them is in {ref}`compute-record-run`
(times, memory, the price) and {ref}`compute-record-frames` (frames). In
short, on 2026-11-15 and 16: the chain's budgets held in the latest run of
every configuration; single steps missed theirs in fourteen runs, each
listed there beside the load it ran at (from 6.1 s against 6 s to 14.4 s
against 8 s; nine of them Chromium's neighbors step on handed-over buffers,
which follows the machine's load); the memory bars held; in the latest
series, the page opened as a deployed site, the frame bar holds in Chromium
and Firefox on both transports, and WebKit misses it on both (61 to 107 ms
on shared memory, 53 to 198 ms on handed-over buffers); a price made from
measured rates is within the factor, and so is the first price of a method
from the rates its programs state (0.59 to 1.44 of the time taken over 32
records, 0.71 to 1.30 in the latest series), since those were restated for
each transport (before, a first UMAP on shared memory was priced at 2.1 to
2.3 times its time).

(compute-record-methods)=
## The methods and the registry

### What it does now

A Compute method is declared once: `defineMethod({...})` in
`app/compute/methods/<id>.js` (its words) with `app/compute/kernels/<id>.js`
(its numbers), and one line in `METHODS` (`methods/index.js`). Three exist:
`neighbors` (scanpy's `pp.neighbors`), `umap` (`tl.umap`) and `leiden`
(`tl.leiden`). Everything else that knows a method reads the declaration:

| What | Derived by |
| --- | --- |
| The action `compute.<id>`, its parameters, its description, its result | `app/actions/definitions/compute.js`, from the options (`optionParamSchema`), from `does`, `writes` and `inputs[].makes` (`methodSentence`), from `summary` |
| The agent tool, the Python method (`viewer.compute_<id>`), the R function (`cellucid_compute_<id>`), the action reference ({doc}`30_action_reference`) | the generators that exist, from the action catalog |
| The form of its row, and the (i) tips | `renderOptionsForm` from the options; `methodTips()`, taken by the tip registry |
| What it needs first (a graph the dataset lacks) | `inputs[].makes`: the action's `requires`, the price, the row's status line and the tool's description read the same entry |
| The kept kind `compute:<id>` (the code stamp of its results) | `scripts/kept-code-fingerprints.mjs`, from `METHODS`: the kernel module and what it imports |
| The user guide's method reference ({doc}`../h_analysis/15_compute_method_reference`) | `scripts/generate-compute-reference.mjs` |
| The data guard's classes (what an agent's tool may answer) | `app/agent/bridge/data-guard.js`, from `METHODS` |
| How the saved AnnData, Python and R write an element | `STRUCTURES` (`app/compute/structures.js`), shared with the packages as `computed-structures.json` |

A method's **recipe** is every value its numbers depend on (the kernel's
`resolve`: the options asked for and the values a rule derives from the
data's size), its inputs (each by slot, key and where it comes from: the
file, or another result's id), its cells (a digest of their original
positions, null for every cell), its seed and its keys. The result's id is
the SHA-256 of the recipe's canonical JSON (`app/compute/recipe.js`). Two
runs with one recipe are one result, computed once.

A result's **name** and the key of each element are decided before anything
is computed (`app/compute/keys.js` `decideKeys`): the name given
(`key_added`), else the method's usual one (`leiden`, `leiden_r0.5`,
`X_umap`, `X_umap_3d`, `neighbors`), with scanpy's own keys for each output.
A key the file stores is never replaced: the usual name takes the first free
number (`leiden_2`) and a given name is refused with the one that is free.
Among computed keys the option *When the key exists* decides: Replace (the
default), or Keep both.

Each element a method writes names its **structure** (`STRUCTURES`): its
slot, anndata's encoding of it, what a cell outside the result's cells holds
(a missing category, a row of NaN, no edge) and what landing does with it.
Five exist: `obs.labels`, `obsm.embedding`, `obsp.connectivities`,
`obsp.distances`, `uns.record`.

The methods of a run share one chain of kernel programs
(`app/compute/chain.js` `runChain`): a method after the one it needs reads
that one's arrays where they lie.

Every method has four options of its own kind (`SHARED_OPTIONS`): `cells`
(every open cell, the visible ones, a highlight page, or categories of a
field), `key_added`, `if_exists` and `show`.

`tests/compute-methods-contract.test.mjs` walks `METHODS` and fails with one
sentence for each thing a method lacks: a kept kind that covers its kernel
and no words, its options' labels and help, its tips, its action as the
options derive it, a recipe it can say in words, a result of each structure
it writes in the golden history, its scanpy line, a validation test, a price
that never falls with the cells, its section of the reference and of the
guide, its data-guard class, and a row of the first-class matrix for each
structure. Adding a method
is {ref}`adding-a-compute-method`.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | All numeric code is the repository's own, written from the papers and from permissively licensed references | The readers of HDF5 and Zarr are the app's own for the same reason: one result in every engine needs code the app controls to the last operation. `leidenalg`, `igraph` and `louvain` are GPL and cannot be ported into a BSD-3 project | A third-party numeric library, at run time or compiled in |
| 2026-11-11 | scanpy's own keys and `uns` records; a key the file has is never overwritten | scanpy, scVelo and CellRank read the saved file as their own | A `cellucid_` prefix on what Compute writes |
| 2026-11-14 | A key another computed result holds is replaced by default, with Keep both as the other choice | Running a step again must replace what it made, as scanpy does; side-by-side results are asked for, not accumulated | "The next free number" on every run |
| 2026-11-15 | Words in `methods/<id>.js`, numbers in `kernels/<id>.js`; a kernel imports numeric code only | The kernel module and what it imports are the method's code fingerprint. A label or a tip in that closure would make every kept result again when it is reworded | A method in one file |
| 2026-11-15 | A kernel's `elements` reads what the recipe holds (resolved values, inputs, keys), never the options as asked | A result's bytes are then a function of its recipe, so one id is one result | A record that holds a seed nothing drew from |
| 2026-11-15 | An exact neighbor search records no seed | It draws nothing: under every seed it is one result, computed once | A second result for a seed that changed nothing |
| 2026-11-15 | The `uns` records are scanpy's own, key for key (`uns['umap']` holds `random_state` only when it is not 0; a named neighbors result prefixes its matrices) | scanpy's readers take a saved copy as their own; `tl.umap` and `tl.diffmap` were run on the record | A record of Cellucid's own shape |
| 2026-11-15 | A given UMAP name is the key of the embedding and of its record; only the usual names leave `X_` off the record | scanpy's `key_added` writes both under the name given | `uns['mine']` beside `obsm['X_mine']` |
| 2026-11-15 | A file's key moves a usual name to a number; `if_exists` then decides among computed keys | Run again on a file that stores `leiden` must replace `leiden_2`, not add `leiden_3` | The first rule written: the next number free of the file's and the mounted keys, on every run |
| 2026-11-15 | A resolution other than 1 is a column of its own name (`leiden_r0.5`); three dimensions are `X_umap_3d` | Several resolutions and both layouts stand side by side; the data mapping already reads `X_umap_3d`. scanpy writes `X_umap` for either: a documented difference | A second run replacing the first |
| 2026-11-15 | `n_neighbors` has scanpy's meaning: it counts the cell itself | One number means one thing in the form, the scanpy line and the saved record | Counting the other cells only |
| 2026-11-15 | A row of the latent space with a value that is not finite stays in the cells asked for; the programs leave it out themselves (no neighbors, no position, no cluster) and the result counts such rows | The cells of a result are then what was asked, read once, and the count is a function of the recipe and the data | Reading the latent first to take such cells out of the scope (a second read, and a count that belonged to one run) |
| 2026-11-15 | An edgeless cell is in no cluster (a missing category); a cell a layout did not place has a row of NaN | The same value a cell outside the result's cells holds, by the element's structure; scanpy makes singletons, a documented difference | A cluster of one cell for every cell without an edge |
| 2026-11-15 | The four options every method has carry no words in a tool; an annotation (`x-doc`) carries their words for the Python docstrings and the R help pages | They are said once in the agents' instructions: each word in a tool is sent with every request of every turn. The packages' pages still say what `cells`, `key_added`, `if_exists` and `show` do | A description of `cells` in every tool; help pages that give only a default |
| 2026-11-15 | A method's tool carries every option it has | An agent can do what a person can | Options hidden from agents |
| 2026-11-15 | A string parameter that names an array says its slot (`x-array`), left out of a version's shape and of the tools; a result named as `slot/key` in one string is annotated `x-array: 'slot/key'` | A replay on another dataset names the array made there under another key; the annotation changes no value a parameter accepts, so it is no new version of an action | A list of such parameters kept beside the replay; an object form of a result's name |
| 2026-11-15 | The best latent space is ranked by name only (`utils/field-roles.js` `latentRepresentation`), and a name no convention holds is not guessed | A 30-column array of unknown meaning is not a latent space to compare cells in; the method asks which | Neighbors of spatial coordinates or of a batch-effect matrix |
| 2026-11-15 | A kernel checks its programs' parameters and a run of the real size in `resolve` | A run the programs would refuse (a curve with no power, more entries than a row pointer counts) is refused when it is planned, not after its inputs are read | A refusal minutes in |
| 2026-11-15 | UMAP's `alpha` is scanpy's learning rate, the rate its epochs start at (default 1): a parameter of the layout program, recorded in the recipe, an option of the method under More options | scanpy has it, and a layout that starts nearer rest is asked for. An epoch's rate is `alpha * (1 - epoch / epochs)`; times 1 it is the same double, so every layout made with the default has the bytes it had before the option (checked by digest, below). The first build offered none, since the program's step fell from 1 to 0 and took no rate | No option; an option the numbers ignore |
| 2026-11-15 | A method's own option carries its words (its tip in the form) to the Python and R help through `x-doc`, wherever its parameter has no description | The generated help said only "Default 2" for `n_iterations`, `random_state` or `resolution`; a tool is not sent `x-doc`, so the tools' size does not move | Words in every tool; help pages that give only a default |
| 2026-11-15 | A method's sentences on how it differs from scanpy say what was measured | Leiden's said "the modularity reached is as high" as igraph's; at resolution 2 it is 0.0001 to 0.0002 under igraph's on two of four seeds, inside the spread between seeds ({ref}`compute-record-numerics`). It now says so. The tip of `n_iterations` said two iterations give clusters as good as running to the end, which nobody measured; it says what scanpy advises for its igraph flavor | A claim of quality no run holds |

### Measurements that justify it

Node 26.11.1, M1 Pro, 2026-11-15.

- **The agents' tools.** Compute's ten tools take 11,016 characters as
  compact JSON: `compute_neighbors` 1,390, `compute_umap` 1,546,
  `compute_leiden` 1,289, `compute_remove` 808, `compute_list` 497,
  `compute_result` 706, `compute_price` 1,254, `compute_cancel` 687,
  `embedding_push` 1,228, `graph_push` 1,611. That is 5.22% over the other
  189 tools (210,920 characters; 221,936 in all), since `stored_list` and
  `stored_remove` gained a host's request spacing (+336 characters); it was
  5.23% over the 210,584 the others took before. Before UMAP's `alpha` they
  took 10,957 (`compute_umap` 1,487), 5.20% over the others. The eight
  `compute_*` tools alone, when they were added, took
  the list from 210,016 to 218,145 characters (+3.87%); the agents'
  instructions gained 1,056 characters for the four shared parameters, said
  once. `compute-tools-budget.test.mjs` holds the tools to 11,016: the
  ceiling is raised on purpose, in the change that adds a method or an
  option, by what that change measured. A method's tool with every option is
  1,289 to 1,546 characters; at that size the thirty-odd methods planned
  were estimated to add 22 to 24% to the list.
- **`alpha` at its default changes no byte.** One SHA-256 before and after
  the option for every example of the layout program and for the reference
  fixture's three 300-epoch layouts; at the 561,947-cell dataset's size the
  nine elements of a scale run have the digests of the earlier records. With
  `alpha` 0.25 on the fixture the cells are nearer their start after 1, 2, 4
  and 8 epochs (not by an exact share: a cell with several firings in an
  epoch moves from where the last left it).
- **The kept kinds.** `compute:neighbors` covers 6 modules and both
  WebAssembly binaries, `compute:umap` 7 modules, `compute:leiden` 5; none
  reaches a module of `methods/`. Rewording a method's label left its
  fingerprint as it was.
- **Prices of the methods' chains** from the programs' stated rates, 8
  workers on shared memory, 24 dimensions: neighbors 39 ms at 5,599 cells
  (exact) and 51 ms at 5,600 (approximate), 5.3 s at 562,000. No price falls
  from 560 to 562,000 cells, across the size where the exact search gives
  way. Neighbors then UMAP was 76 s at 562,000 with the rates first stated
  and is 37.7 s with the rates as they are stated now
  ({ref}`compute-record-run` has the table).
- **Against scanpy 1.11.5.** On the reference latent the method writes
  scanpy's `obsp['distances']` (same structure, values within 4e-6 relative)
  and `obsp['connectivities']` (same structure, weights within 2e-5), and
  scanpy's `uns['neighbors']`. `tl.umap` and `tl.diffmap` ran on both forms
  of the record the method writes.
- **Against umap-learn 0.5.12.** The method's layout of the reference latent
  (1,200 cells, its own graph, 300 epochs) has a trustworthiness at 15
  neighbors of 0.9467 in 2 dimensions and 0.9594 in 3, against umap-learn's
  0.9466 and 0.9612 at its default epochs.
- **Against networkx 3.6.1 Louvain** run to convergence on scanpy's graph of
  the same latent: the method's modularity is 0.88259 at resolution 0.5
  (Louvain's 0.88259), 0.76846 at 1 (0.76819) and 0.63642 at 2 (0.62326);
  its adjusted Rand index against the planted groups is 0.9775 at 0.5 and
  at 1.
- **The page.** The registry, the kernels and their programs added 95,849
  bytes of JavaScript to the page's bundles (+1.6%).

### Tried and reverted

| What | Why it went |
| --- | --- |
| The suffix rule as first written (the next number free of the file's and the mounted keys) | A step run again added a result instead of replacing its own |
| `uns['umap']` named by stripping `X_` from any name | scanpy writes a given name as it is |
| Cells with a latent row that is not finite taken out of the scope before the search | A second read of the latent, and a count in the summary that was no function of the recipe: a result found again by its recipe would have kept the number of the run that made it |
| Working the type of an empty engine input out from the program | The handoff a fill is handed says its type |
| Validation tests in a folder of their own | The contract runner lists the files of `tests/` only: they are `compute-validation-<id>.test.mjs` |

### Known limits and open items

- **scanpy's Leiden was not run as a reference**: igraph and leidenalg are
  GPL and not in the test environment. Its `uns` record is taken from its
  documentation; the clusters are held to modularity (above, and
  {ref}`compute-record-numerics`).
- **Only the `umap` weighting of a neighbor graph and Euclidean distance**
  exist; scanpy's `gauss` weights and its other metrics do not.
- **A pushed latent space has no structure**: `STRUCTURES` holds no latent
  structure, so a notebook can push an embedding of 2 or 3 dimensions and a
  graph, not a latent space ({ref}`compute-record-pool`).
- **The kernels and their programs are in the page's bundles as well as the
  workers'**: the action catalog and the data guard read the methods.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a method is, and every method | `app/compute/methods/define-method.js`, `methods/index.js`, `methods/<id>.js`, `methods/shared.js` | `compute-methods-contract`, `compute-registry-contract` |
| A method's numbers | `app/compute/kernels/<id>.js` | `compute-validation-neighbors`, `compute-validation-umap`, `compute-validation-leiden` (against `tests/fixtures/compute/scanpy-records.json`, written by `scripts/generate-compute-fixtures.py`) |
| Structures, names, recipes, the chain | `app/compute/structures.js`, `keys.js`, `recipe.js`, `describe.js`, `chain.js` | `compute-registry-contract`; `shared-files-contract` (the packages' copies of `computed-structures.json`) |
| The actions | `app/actions/definitions/compute.js`, `app/actions/schema.js` (`x-array`, `x-doc`) | `compute-methods-contract`, `action-reads-contract`, browser `action-catalog-coverage.spec` |
| The option kinds `cells`, `latent`, `graph` | `app/analysis/options/option-schema.js`, `render-options-form.js`; `utils/field-roles.js` | `analysis-options-schema-contract`, `field-roles` |
| The tools' size | `app/agent/bridge/mcp-tools.js`, `app/agent/instructions.js` | `compute-tools-budget` |
| The method reference | `scripts/generate-compute-reference.mjs` | `compute-methods-contract` |

(compute-record-numerics)=
## The numeric library and the kernels

### What it does now

`numerics/` is the app's own numeric code: pure functions over typed arrays,
importable from any worker and from Node, with no knowledge of the app. A
kernel is written as a **program** (`numerics/program.js` `defineProgram`:
its buffers, its phases of units, the plan that calls them; the engine that
runs one is {ref}`compute-record-engine`).

- **The elementary functions a kernel may use** are `numerics/det-math.js`:
  `exp`, `log`, `log1p` and `expm1` ported statement for statement from
  FreeBSD's msun, with exactly rounded operations only (no fused
  multiply-add), and `tablePow`, a table-driven power to float32 accuracy.
  The expression transform's logarithm (`data/expression-transform.js`) is
  the same `log1p`.
- **A small symmetric eigen solver** (`linalg/sym-eigen.js`
  `symmetricEigen`): cyclic Jacobi rotations in a fixed pair order, pairs
  ordered by falling value with ties by column, a vector's largest component
  made positive.
- **The graph's weights** (`programs/fuzzy-graph.js`): UMAP's fuzzy
  simplicial set from the neighbor lists, exactly symmetric with ascending
  columns (`obsp['connectivities']`), and the lists as scanpy's matrix of
  distances (`obsp['distances']`: a row holds the cell's neighbors nearest
  first, distances not squared).
- **The UMAP layout** (`programs/umap-layout.js`) in 2 or 3 dimensions: a
  start from the latent space's first principal components, each stretched
  to [0, 10], then epochs. An epoch reads every position from the snapshot
  the epoch before wrote and writes the other one; an entry of the graph
  fires at an epoch by its weight alone; a firing gives its vertex the
  edge's pull twice and exactly `negative_sample_rate` pushes, all computed
  from the position before the firing; the vertex a push comes from is a
  draw under the key of (seed, vertex, epoch). `umapCurve` gives `a` and `b`
  for a `min_dist` and a `spread`.
- **Leiden** (`programs/leiden.js`) for modularity with a resolution: a
  fixed number of iterations, a ladder of resolutions one a unit of work, a
  subset's induced subgraph, a vertex's own weight (a stored diagonal)
  handed over apart from its rows and counted once in its strength.

Every program gives the same bytes in one thread, on a gang of any size and
on both transports, in every engine: a unit of work is a piece of the data,
arithmetic is `+ − × ÷`, `Math.sqrt`, `Math.fround` and integer operations,
random draws are functions of a seed and a position (`numerics/rng.js`), and
ties go to the smaller index. `numerics/README.md` holds the invariants and
`numerics/engine/README.md` is the guide for writing a program.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | The same recipe gives the same values in every engine and on any number of cores | A result is a cache of its recipe: it may be removed and made again, in another browser too, and must come back the same. The storage rule depends on it | Kernels whose result follows the order threads run in |
| 2026-11-11 | CPU only, on every core; no WebGPU | Its support is not wide enough, and a feature is built once for all browsers | A path one engine takes |
| 2026-11-15 | Own elementary functions for the kernels | `Math.exp`, `log`, `log1p` and `expm1` are not one function across engines on one machine: of 10 million inputs each, Chromium and WebKit differ from msun in 93 thousand to 975 thousand, Firefox in none (table below). A statement-for-statement port of msun does not equal one engine's `Math` in the last bit either (V8 on arm64 fuses multiply-adds: 411 of 4,000,000 `log1p` inputs differ) | `Math`'s functions in a kernel |
| 2026-11-15 | The expression transform's `log1p` is det-math's; the analyses' statistics stay on `Math` | The transform's float32 values did not change (0 of 76,777,216 outputs differ from `Math`'s in each engine), so it could move with nothing a person sees changing. The statistics compute in float64, where the last bit can differ between engines; moving them changes their printed values and was not decided | Two logarithms for one transform; statistics moved without a decision |
| 2026-11-15 | The power and the random draw are written out in the epoch loop | A called `tablePow` cost 6 to 34% in V8 (Node); the draw's two calls cost 25% in JavaScriptCore (446 to 332 ms an epoch). The bits are unchanged | A call in the hot loop |
| 2026-11-15 | A unit that holds its own hot loop reads its call's arguments by index | Destructuring the frozen arguments in the parameter list made JavaScriptCore run the whole function, loop included, about 16 times slower (4,400 ms an epoch against 268 in a prototype; read by index, 446 ms). The first WebKit chain timed out after 12 minutes in the layouts | `run(c, u, [epoch, weightMost])` on a hot unit |
| 2026-11-15 | One epoch loop for 2 and 3 dimensions | With the third coordinate's step under one branch it is within 2% of a 2D-only loop in Chromium and Firefox and not slower in WebKit (table below) | A loop generated for each dimension |
| 2026-11-15 | Row phases of the weights have a fixed number of ranges (256, and 16 for the incoming-entry phases) | A phase's partial numbers are of a fixed width, so a call answers one count a range and the next call is told where each range begins: no serial prefix pass, and the fill is parallel on handed-over buffers too | A serial pass between two parallel ones |
| 2026-11-15 | umap-learn's floor by the mean of every distance is not computed | It applies only to a cell whose neighbors are all at distance 0, and each of that cell's strengths is 1 whatever its `sigma` is: it changes no weight | A pass over every distance for nothing |
| 2026-11-15 | A neighbor row shorter than the lists are wide is weighed by the neighbors it has | umap-learn's mean over the row's missing entries is infinite and would make every strength of that row 1 | Padding a short row |
| 2026-11-15 | A strength is `fround(exp(−fround(d / σ)))` with det-math's float64 `exp` | umap-learn's float32 `expf` is the C library's; the result is within one float32 step of it | A float32 `exp` of another library |
| 2026-11-15 | A Leiden level is summed from the level under it where both fit side by side in the room of the entries, else from the graph | It took the level sums from 2.6 s to 1.2 s of a run of the 561,947-cell graph (23% of the run), for about 350 MB more touched memory at a ladder's peak | Every level summed from the graph |
| 2026-11-15 | A resolution's random stream is keyed by its value | A ladder's result at a resolution is then byte-equal to that resolution alone | A stream keyed by a resolution's place in the ladder |
| 2026-11-12 | A fixed number of iterations (2 by default) | Run until nothing changes, a prototype took 42 to 50 iterations and over two minutes on the 561,947-cell graph for a gain in the third decimal of the modularity; at 2 iterations it was above igraph's and leidenalg's at 2. A recipe also says how much work was done. scanpy's default runs to convergence: a documented difference | "Until nothing changes" as the default |
| 2026-11-12 | The layout starts from the latent space's principal components, and runs 300 epochs at every size | A spectral start as umap-learn computes it took 209 s and 3.4 GB at 561,947 cells in a prototype; the PCA start 200 to 470 ms. Epochs on snapshots converge a little slower than umap-learn's in-place moves: 300 to 500 match its quality (Measurements) | A spectral start; umap-learn's 200 epochs for a large dataset |
| 2026-11-12 | The layout and the clustering are JavaScript; only the neighbor search's kernels are WebAssembly | Prototypes of both ran at this size in every engine in plain JavaScript (a table-driven power costs nothing measurable against `Math.pow`); the search's distance kernel is about 5 times slower in JavaScript than with SIMD ({ref}`compute-record-neighbors`) | WebAssembly for kernels it does not speed up |
| 2026-11-15 | One Leiden resolution runs on one worker | A resolution is one worker's work from its first move to its last: more workers than resolutions would wait, and each costs 205 MiB of scratch at the 561,947-cell graph | A gang planned and priced for work one member does |
| 2026-11-15 | Reference fixtures come from umap-learn, scanpy, scikit-learn and networkx only, and from FreeBSD msun built without fused operations | No GPL software enters the repository or its tests; nothing of msun's source is kept either, only the vectors it wrote | A fixture written by leidenalg or igraph |

### Measurements that justify it

2026-11-15, M1 Pro. The machine's load average was 4 to 63 during these
runs, so times carry that noise; digests and counts do not.

**The elementary functions.**

| What | Measured |
| --- | --- |
| det-math against msun built with `cc -ffp-contract=off` (FreeBSD release/14.1.0), 8,000,000 inputs a function | 0 differ, for each of `exp`, `log`, `log1p`, `expm1` |
| Accuracy against the true value (computed in integers) | worst 0.74, 0.75, 0.72, 0.73 units in the last place; `tablePow` worst relative error 3.59e-11 |
| The expression transform, det-math's `log1p` against `Math`'s (normalised counts, every whole count to 2^24, float32 values in three ranges) | 0 of 76,777,216 float32 outputs differ, in Chromium, Firefox and WebKit |
| One digest of det-math's own outputs (50 million values) | the same in the three engines |
| Cost of `log1p`, ns a call, det-math / `Math` | Chromium 21.6 / 12.5, Firefox 41.3 / 18.8, WebKit 18.0 / 9.9: a transformed block of a billion values costs about 10 s more CPU, spread over the workers |

`Math` against det-math, float64, inputs that differ of 10 million each:

| | `exp` | `log` | `log1p` | `expm1` |
| --- | --- | --- | --- | --- |
| Chromium | 974,419 | 93,610 | 113,026 | 551,778 |
| Firefox | 0 | 0 | 0 | 0 |
| WebKit | 974,555 | 93,003 | 112,204 | 552,549 |

**The epoch loop**, one worker on shared buffers, milliseconds an epoch of
the 561,947-cell graph in 2 dimensions:

| | one loop for both dimensions | a 2D-only loop | a generated kernel of the prototype |
| --- | --- | --- | --- |
| WebKit | 422 to 441 | 443 to 494 | 383 |
| Firefox | 745 to 777 | 736 to 753 | 639 to 978 |
| Chromium | 463 to 486 | 452 to 483 | 549 to 605 |

**Each program on the 561,947-cell dataset** (24 dimensions, k = 14), through
`app/worker-pool/kernel-run.js`, shared memory, 8 workers. The footprint is
the resident memory of the browser's processes, idle included.

| | search | weights | UMAP 2D, 300 epochs | UMAP 3D | Leiden, resolution 1 | a ladder of 8 resolutions | longest frame |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Chromium | 4.26 s | 0.83 s | 34.0 s | 39.0 s | 8.19 s | 15.5 s | 16.7 ms |
| Firefox | 4.46 s | 1.12 s | 53.4 s | 68.4 s | 7.68 s | 16.0 s | 34.3 ms |
| WebKit | 3.73 s | 0.83 s | 30.1 s | 32.5 s | 10.7 s | 16.4 s | 66.4 ms (the ladder) |

| Footprint, MiB | idle | search | weights | UMAP 2D | UMAP 3D | Leiden | ladder |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Chromium | 161 | 712 | 797 | 797 | 637 | 786 | 2,049 |
| Firefox | 370 | 976 | 1,031 | 1,036 | 894 | 968 | 2,275 |
| WebKit | 64 | 623 | 809 | 553 | 571 | 930 | 2,189 |

One digest an output in Chromium, Firefox and WebKit (the lists, the graph,
the positions in 2 and in 3 dimensions, the labels, the ladder). The chain's
price counted 2,415,632,288 bytes against a footprint of 2.05 to 2.28 GB at
the ladder's peak. The weights' arena is 247 MiB at this size (440 bytes a
cell at k = 14). Leiden in one thread on the stored graph: 7.2 s (moving
3.5, refinement 2.4, level sums 1.2).

**The rates the programs state** (what a price is made of before this
machine has run a program: one worker's nanoseconds for one count of a
phase's work, as the slowest of the three engines ran it on shared memory at
this size, at a load of 10 to 30, so they lean high):

| Program | Phase: ns a count |
| --- | --- |
| `fuzzy-graph` | `sigma` 740, `inCount` 6.9, `inFill` 6.7, `degree` 76, `fill` 120, `distances` 17 |
| `umap-layout` | `moments` 3, `project` 5.2, `epoch` 120 |
| `leiden` | `iterate` 430, `finish` 11 |
| `neighbor-search`, `neighbor-exact` | {ref}`compute-record-neighbors` |

Counts for the two programs that read a graph use the entries the run
declares room for; a stored graph of exact length is underpriced by about
14% until its first run.

**The weights, validated.** Against umap-learn 0.5.12's
`fuzzy_simplicial_set` on the same lists (240 cells, 18 copies of one cell):
the same rows and columns, every weight within one float32 step, for
`n_neighbors` 5, 15 and 30. Against scanpy 1.11.5's `pp.neighbors` on the
same latent (exact search, then the weights): `obsp['distances']` has the
same structure in scanpy's own row order with values within 4e-6 relative,
`obsp['connectivities']` the same structure with weights within 2e-5. At
the 561,947-cell size: exactly symmetric, ascending, no diagonal, no zero.

**The layout, validated.** `umapCurve` is within 1e-5 of umap-learn's
`find_ab_params` for six (spread, min_dist) pairs (its own
Levenberg–Marquardt fit is about 1e-6 from scipy's); the start is within
2e-5 of a numpy PCA start; one epoch of two joined vertices equals a direct
computation. Trustworthiness at 15 neighbors, own at 300 epochs against
umap-learn (same graph and start), the bar being within 0.005:

| | own | umap-learn |
| --- | --- | --- |
| 1,200 cells, 2D, `min_dist` 0.5 | 0.9467 | 0.9466 (at its default 500 epochs) |
| 1,200 cells, 2D, `min_dist` 0.1 | 0.9578 | 0.9574 |
| 1,200 cells, 3D, `min_dist` 0.5 | 0.9594 | 0.9612 |
| 561,947 cells (a sample of 5,000), 2D, `min_dist` 0.5 | 0.9826 | 0.9836 |
| the same, `min_dist` 0.1 | 0.9875 | 0.9888 |
| the same, `min_dist` 0.1, 500 epochs | 0.9877 | 0.9888 |
| the same, 3D, `min_dist` 0.5 | 0.9903 | 0.9917 |

**Leiden, validated.** Two cliques joined by an edge give the known labels
and modularity to 1e-15; a ring of 8 cliques gives 1 cluster at resolution
0.02, the 8 cliques at 1 and 40 singletons at 20; the reported quality
equals the modularity recomputed from the definition within 1e-12. A subset's
result is byte-equal to the explicit induced subgraph's.

| 1,200 cells with planted groups, 2 iterations | own modularity | networkx 3.6.1 Louvain, to convergence |
| --- | --- | --- |
| resolution 0.5 | 0.88259 | 0.88259 |
| resolution 1 | 0.76846 | 0.76819 |
| resolution 2 | 0.63719 | 0.62326 |

The adjusted Rand index against the planted groups is 0.9775 (Louvain
0.9760, spectral clustering 0.9922).

| The 561,947-cell dataset's stored graph, 2 iterations | own modularity | igraph, 2 iterations | leidenalg, 2 iterations |
| --- | --- | --- | --- |
| resolution 0.5 | 0.94808 | 0.94646 | 0.94574 |
| resolution 1 | 0.92138 | 0.91925 | 0.91900 |
| resolution 2 | 0.88171 (other seeds: 0.88183, 0.88327, 0.88353) | 0.88195 | 0.88016 |

(igraph and leidenalg were run as black boxes outside the repository, on
2026-11-12, for these three numbers; neither is in the test environment.)

### Tried and reverted

| What | Why it went |
| --- | --- |
| `highWord` (the high 32 bits of a double) inlined at its call sites | No gain measurable |
| Two sites of the power in the epoch | 2% |
| A 2D-only epoch loop | No gain over the branch (table above) |
| Every Leiden level summed from the graph | 23% of a run (2.6 s against 1.2 s) |
| A called `tablePow` | 1.06 to 1.34 times slower than the written-out one (Node) |
| A `mean` phase of the weights (umap-learn's floor) | It changes no weight (Decisions) |
| A serial prefix phase and a call whose units write scattered elements, for the weights' fill | The fill would have run on one worker on handed-over buffers; the ranges' counts come back through the phase's own merge instead |

### Known limits and open items

- **Firefox's UMAP on 8 shared workers is slow**: 53.4 to 68.4 s (2D and 3D)
  here and 46.6 to 59.0 s through the product, against 30 to 34 s in the
  other two engines. One worker runs an epoch as fast as the prototype's
  kernel did, so the loop is not the cause; the cause is not found. It is
  inside its budget (65 s) in the product's runs
  ({ref}`compute-record-run`).
- **Leiden at resolution 2 on the 561,947-cell graph** is 0.0001 to 0.0002
  under igraph's modularity at 2 iterations on two of four seeds and above it
  on the other two: inside the seed's own spread (0.88171 to 0.88353). At
  resolutions 0.5 and 1 it is above igraph's and leidenalg's.
- **`b` above 3.4 is refused** (a `min_dist` and `spread` that give such a
  curve): the power's tables end there.
- **A graph's `2·n·k` entries must fit a 32-bit row pointer.** Past 2^31
  entries a run is refused when it is planned, with the reason.
- **Leiden's scratch is declared at the graph's entries** (12 bytes each) a
  worker.
- **The stated rates are of one machine at 8 workers**, the middle of
  three engines ({ref}`compute-record-run`). On one worker a UMAP epoch
  measured 27 to 48 ns a count, so the 55 stated for shared memory prices a
  layout on one worker up to twice over. A machine's own first run replaces
  them.
- **A program's phases were restated together**: the scale records held a
  step's time, not its phases', so the phases of a program are scaled by one
  factor, and on handed-over buffers the search and the weights alike (each
  phase 1.27 times its shared figure). A later Chromium record that keeps
  the rates by phase shows the slowdown is uneven there
  (`neighbor-search.finite` about 29 ns against 4.2 stated, `remap` about 59
  against 20; small in seconds); a restatement by phase needs the same
  record from Firefox and WebKit.
- **Restating a rate makes every kept result again**: a rate lives in its
  program's file, which is in every method's code fingerprint.
- **Only the `umap` weighting** is built; scanpy's `gauss` is not. There is
  no start other than the principal components (a start from positions
  given, as a later method would need, does not exist).
- **Two positions nearer than 2^-298 squared are one place** to the layout.
- **Not measured:** the three graph programs on handed-over buffers at this
  size apart from the product's runs; umap-learn's own parallel time;
  leidenalg to convergence; anything above this size for these programs;
  determinism on another processor or operating system
  (`scripts/compare-determinism.mjs` takes another machine's records, none
  was made).
- **The share-cost check** (a part of a dataset never costs more than the
  whole) is on stated work and bytes, not on measured time.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The elementary functions | `numerics/det-math.js`; `data/expression-transform.js` | `numerics-det-math` (reference vectors from `scripts/generate-det-math-reference.mjs`; truth in integers, `tests/helpers/exact-functions.mjs`) |
| The eigen solver | `numerics/linalg/sym-eigen.js` | `numerics-linalg` |
| The graph's weights | `numerics/programs/fuzzy-graph.js`, `graph-input.js` | `numerics-graph` (fixture `tests/fixtures/numerics/graph-reference.json`, from `scripts/generate-numerics-fixtures.py`) |
| The layout | `numerics/programs/umap-layout.js` | `numerics-umap` (`tests/helpers/layout-quality.mjs`) |
| Leiden | `numerics/programs/leiden.js` | `numerics-leiden` (`tests/helpers/cluster-quality.mjs`) |
| Every program, every executor | `numerics/programs/index.js` (`PROGRAMS`) | `numerics-programs`; browser `compute-determinism.spec` with `node scripts/compare-determinism.mjs` |

(compute-record-neighbors)=
## The neighbor search

### What it does now

For every cell of a latent space, its k nearest other cells by Euclidean
distance, as two programs (`numerics/programs/`):

- **`neighbor-search`**, the approximate search, in the order it runs: the
  cells are put in the leaf order of one random-projection tree and the
  latent is permuted to it in place, so cells near in space are near in
  memory; a forest of such trees, a batch of 16 at a time, gives each cell
  its first list from the cells that share one of its leaves; then rounds of
  neighbor-of-neighbor joins, each reading one frozen snapshot of the lists
  and writing the other, until a round changes fewer than 0.001 of the
  entries or 12 rounds have run; then its own recall, measured on an exact
  search of 2,000 sampled cells; then the lists are mapped back to the
  cells' order.
- **`neighbor-exact`**, every pair compared, for a latent of fewer than
  5,600 cells (`EXACT_BELOW_CELLS`, `neighborProgramFor`). Its block kernel
  is the one the approximate search measures its recall with.

The search keeps `kappa` nearest a cell while it runs and returns the first
`k` of them. `kappa` and the number of trees follow one rule
(`neighborSearchParams`), which a result's recipe records the outcome of:

| | to 2^20 cells | above 2^20 cells |
| --- | --- | --- |
| `kappa`, the columns searched (never under k) | 20 at 24 dimensions or fewer, rising in a straight line to 30 at 50 or more | at 50 dimensions 2 more each time the cells double; none more at 24 |
| trees | 16 at 24 dimensions or fewer, rising to 24 at 50 or more | the count doubles once for every three doublings of the cells at 24 dimensions, once for every one at 50 |

Leaves hold 30 cells. Neither number falls as the cells grow, so a part of
a dataset never costs more than the whole.

Everything that costs time is a kernel of `scripts/wasm-numerics/neighbors.c`,
built into `assets/wasm/numerics.wasm` (a 32-bit memory) and
`numerics64.wasm` (a 64-bit one) by `scripts/build-wasm-numerics.mjs`: no
static data, no stack, every array a pointer argument into the run's arena.
`numerics/wasm/neighbors-twin.js` is the same kernels in JavaScript, summing
in the kernels' SIMD lane order: the oracle the binaries are compared with
bit for bit, never a run-time path.

A result's lists hold squared float32 distances with the cell itself left
out, and `-1` / `Infinity` where a cell has fewer than k. A row of the
latent with a value that is not finite is no cell of the search: it has no
neighbors, is no one's neighbor, and the summary counts such rows. Every
result reports its recall (mean and 1st percentile over the sampled cells)
and a distance ratio (the found neighbors' distances over the true ones');
the method's summary says when the recall is under the bar it aims for
(0.95 mean, 0.80 at the 1st percentile: `RECALL_BAR`).

On shared memory a search runs on every worker the pool has; on handed-over
buffers on six at most.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-12 | The search's kernels are WebAssembly with SIMD, one source for both transports | A prototype in JavaScript was 2.2 to 2.9 times slower end to end at 561,947 cells (the distance kernel alone about 5 times). A shared `WebAssembly.Memory` can be made on a page that is not isolated in all three engines, so the kernels are built once, against a shared memory | A JavaScript search; a second build for pages without shared memory |
| 2026-11-12 | The cells are reordered by one tree before anything else | Without the reorder a prototype took 6.2 s instead of 2.8 s at the same recall | Searching in the file's order |
| 2026-11-15 | The search keeps `kappa` columns and returns k | Recall follows `kappa`, not k. At 50 dimensions and k = 15, `kappa` 15 / 20 / 24 / 30 gives a mean recall of 0.876 / 0.936 / 0.959 / 0.980 and a 1st percentile of 0.533 / 0.667 / 0.733 / 0.867; at 24 dimensions `kappa` = k misses the 1st percentile at k = 14 (0.786) | Searching at k (what pynndescent does: 0.92 / 0.57 on the same 50-dimension latent) |
| 2026-11-15 | The trees grow with the cells | At fixed settings recall falls with size: 16 trees miss the bar from 2 million cells (0.955 / 0.733 at `kappa` 15). Trees buy mean recall cheaper than `kappa`: at 2 million cells and 50 dimensions, 96 trees at `kappa` 30 give 0.9725 in 60 s, `kappa` 40 at 48 trees 0.9711 in 72 s and 250 bytes a cell more | One tree count for every size |
| 2026-11-15 | The forest is built in batches of 16 trees | Memory then does not follow the tree count (192 trees at 5 million cells and 50 dimensions) | A forest held whole |
| 2026-11-15 | A tree node draws under its own key | The order tree's 64 subtrees are then parallel units and give the tree one call would have built | The order tree on one worker while the others wait (0.36 to 0.55 s in a prototype) |
| 2026-11-15 | The exact search runs under 5,600 cells, one number for every engine, worker count and transport | Which program runs changes the result, so the switch cannot follow the engine. 5,600 is where the two cost the same in the engine that runs them slowest (Firefox: about 5,650 cells at 24 dimensions and 5,570 at 50, on shared memory). Between 4,000 and 8,000 cells the two programs are within 20 ms of each other in every engine: the number decides which result a person gets, not a time anyone sees. scanpy is exact under 8,192 cells for Euclidean distance | A switch for each engine (it would change the result by engine) |
| 2026-11-15 | Recall is a phase of the search, on 2,000 cells at any size | With the block kernel (a head distance over the first 8 dimensions for a block of 256 rows without a branch, the whole distance only for rows within the bound) it is 4 to 9% of a run at 561,947 cells and above and at most 20% just above the switch, in every engine. The rule was: a phase if it costs under a quarter of the search in every engine | A separate run after the chain; a result that does not say how good its search was |
| 2026-11-15 | The summary also carries a distance ratio | At 50 dimensions a cell's 14th true neighbor is within 1.1 to 7% of its 30th: recall counts near-ties as misses. The 20 worst cells' found k-th neighbor is 0.2 to 2.2% farther than the true one | Recall as the only word on quality |
| 2026-11-15 | At most six workers on handed-over buffers | Each worker holds the whole run (303 MB at this size) and sends the rows it wrote to every other. Six is never slower than four (25% faster in Chromium and WebKit, the same in Firefox); eight was 24% slower than six in Firefox | The 4 a prototype suggested (its own mesh of ports was the cause) |
| 2026-11-15 | The rule is not fitted to the one case that misses the bar (below) | It could be checked at one size only; the result says its own recall and distance ratio | A rule for k = 14 at 50 dimensions from 2 million cells |
| 2026-11-15 | Above what a 32-bit memory holds, the 64-bit build where the browser has 64-bit memories | The same C on a 64-bit memory gives the same bits (prototype: 5%, 3% and 28% slower at 1 million cells in the three engines) and is what ran 10 million cells. Cutting the search into blocks is not free: 7 to 39% of neighbor entries cross a cut of 2 to 64 ranges | A blocked search with a repair pass |
| 2026-11-15 | The kernels' C source lives in `scripts/wasm-numerics/` | The site serves no C and the web-asset inventory lists none | C under `assets/` |
| 2026-11-15 | The build strips the linker's stack pointer and function table, refuses a function that reads the stack pointer or a module with a data section, and writes no digest | The workers of a run share one memory: a kernel with a stack or static data of its own would have them write over each other. `--check` rebuilds and compares, so no hand-kept hash exists | A pinned digest of the binaries |

### Measurements that justify it

2026-11-15, M1 Pro, the product programs run through the engine. Recall and
Node times use 8 `worker_threads` on shared memory unless stated. The
machine's load was 6 to 50 throughout: times carry that noise, recall does
not. "Truth" is an exact search of 2,000 sampled cells made beforehand; "own"
is the program's own sample.

**Columns searched** (the 561,947-cell dataset; the 50-dimension latent is
synthetic):

| d | k | `kappa` | trees | s | own recall, mean / 1st percentile | truth, mean / 1st percentile | bytes a cell |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 50 | 15 | 15 | 24 | 6.72 | 0.8763 / 0.533 | 0.8793 / 0.600 | 590 |
| 50 | 15 | 20 | 24 | 8.41 | 0.9361 / 0.667 | 0.9364 / 0.667 | 707 |
| 50 | 15 | 24 | 24 | 9.91 | 0.9591 / 0.733 | 0.9624 / 0.733 | 807 |
| 50 | 15 | 30 | 24 | 12.35 | 0.9802 / 0.867 | 0.9815 / 0.867 | 957 |
| 50 | 30 | 30 | 24 | 13.11 | 0.9720 / 0.833 | 0.9713 / 0.833 | 957 |
| 24 | 15 | 15 | 16 | 2.85 | 0.9706 / 0.800 | 0.9698 / 0.800 | 486 |
| 24 | 14 | 14 | 16 | 2.63 | 0.9657 / 0.786 | 0.9641 / 0.714 | 468 |
| 24 | 15 | 20 | 16 | 3.79 | 0.9893 / 0.867 | 0.9900 / 0.867 | 603 |
| 24 | 30 | 30 | 16 | 6.57 | 0.9975 / 0.967 | 0.9970 / 0.967 | 853 |

At 50 dimensions, k = 15 and `kappa` 24, 16 / 32 / 48 trees give 0.9567 /
0.9636 / 0.9689 (1st percentile 0.733 / 0.80 / 0.80) in 9.8 / 10.2 / 11.0 s.

**Against scanpy 1.11.5's `pp.neighbors`** (pynndescent 0.6.0) as a black
box on one thread, the same truth:

| d | `n_neighbors` (others) | pynndescent, s cold / warm | pynndescent recall, mean / 1st percentile | own, s on 8 threads | own recall against truth |
| --- | --- | --- | --- | --- | --- |
| 24 | 15 (14) | 50.6 / 28.0 | 0.9932 / 0.857 | 3.55 to 4.11 (20.4 on 1 thread at k = 15) | 0.9907 / 0.857 |
| 24 | 31 (30) | 58.8 warm | 0.9989 / 0.967 | 6.04 | 0.9970 / 0.967 |
| 50 | 15 (14) | 58.6 / 34.9 | 0.9204 / 0.571 | 12.30 | 0.9826 / 0.857 |
| 50 | 31 (30) | 67.6 warm | 0.9794 / 0.833 | 12.54 | 0.9713 / 0.833 |

scanpy's own default search misses the bar at 50 dimensions with 15
neighbors on this latent.

**Recall against size** (a latent made by tiling the dataset's, a shift a
copy and a jitter a cell; k = 15):

| d | cells | `kappa` | trees | recall, mean / 1st percentile | s |
| --- | --- | --- | --- | --- | --- |
| 24 | 1M | 20 | 16 | 0.9852 / 0.867 | 7.6 |
| 24 | 2M | 15 | 16 | 0.9550 / 0.733 | 11.7 |
| 24 | 2M | 20 | 16 | 0.9812 / 0.800 | 15.8 |
| 24 | 2M | 20 | 32 | 0.9861 / 0.867 | 16.5 |
| 24 | 5M | 20 | 16 | 0.9786 / 0.800 | 47.4 |
| 24 | 5M | 20 | 32 | 0.9845 / 0.867 | 48.7 |
| 24 | 5M | 20 | 48 | 0.9882 / 0.867 | 53.6 |
| 50 | 1M | 30 | 24 | 0.9715 / 0.800 | 28.9 |
| 50 | 2M | 30 | 24 | 0.9529 / 0.800 | 44.7 |
| 50 | 2M | 30 | 48 | 0.9611 / 0.800 | 50.5 |
| 50 | 4M | 30 | 48 | 0.9505 / 0.667 | 109 |
| 50 | 4M | 30 | 96 | 0.9639 / 0.733 | 131 |
| 50 | 4M | 34 | 96 | 0.9677 / 0.800 | 155 |

5 million cells at 24 dimensions ran in a 2.87 GiB arena in 49 s; more trees
cost almost no time because the rounds then evaluate less. 4 million was the
largest 50-dimension size a 32-bit arena holds (4,029 MiB).

**The bar with the rule's parameters** (own recall, mean / 1st percentile):

| d | cells | `kappa` / trees | k = 14 | k = 15 | k = 29 | k = 30 |
| --- | --- | --- | --- | --- | --- | --- |
| 24 | 562k | 20 / 16 | 0.9900 / 0.857 | 0.9893 / 0.867 | 0.9969 / 0.966 | 0.9975 / 0.967 |
| 24 | 2M | 20 / 32 | 0.9865 / 0.857 | 0.9861 / 0.867 | 0.9938 / 0.931 | 0.9933 / 0.933 (at 16 trees) |
| 24 | 5M | 20 / 32 | 0.9857 / 0.857 | 0.9845 / 0.867 | | |
| 50 | 562k | 30 / 24 | 0.9809 / 0.857 | 0.9802 / 0.867 | 0.9725 / 0.828 | 0.9720 / 0.833 |
| 50 | 1M | 30 / 24 | 0.9719 / 0.857 | 0.9715 / 0.800 | | |
| 50 | 2M | 32 / 48 | 0.9637 / **0.786** | 0.9642 / 0.800 | 0.9610 / 0.828 (at `kappa` 30) | 0.9657 / 0.833 |
| 50 | 4M | 34 / 96 | 0.9669 / **0.786** | 0.9677 / 0.800 | | 0.9709 / 0.833 |

The rule costs 50 to 65 s at 2 million cells and 149 to 155 s at 4 million
at 50 dimensions, and 1,007 and 1,056 bytes a cell.

**Where the exact search is cheaper** (strided subsets of the dataset, k =
15, best of 3 after a page's first run; milliseconds, exact / approximate):

| cells | Chromium, 8 shared | Chromium, 4 handed | Firefox, 8 shared | Firefox, 4 handed | WebKit, 8 shared | WebKit, 4 handed |
| --- | --- | --- | --- | --- | --- | --- |
| 24 d, 2,000 | 38 / 44 | 26 / 35 | 77 / 82 | 48 / 60 | 22 / 29 | 25 / 37 |
| 24 d, 4,000 | 42 / 47 | 37 / 42 | 83 / 89 | 59 / 71 | 27 / 34 | 36 / 47 |
| 24 d, 8,000 | 74 / 62 | 81 / 68 | 110 / 101 | 103 / 101 | 49 / 46 | 76 / 69 |
| 24 d, 16,000 | 147 / 96 | 215 / 123 | 182 / 133 | 235 / 181 | 114 / 76 | 201 / 124 |
| 50 d, 4,000 | 52 / 60 | | 95 / 115 | | 43 / 53 | |
| 50 d, 8,000 | 118 / 87 | | 162 / 131 | | 99 / 77 | |

**In the three engines at 561,947 cells** (the program through the engine's
gang in web workers; seconds; the last column is the first 16 hex digits of
the output's digest, which Node gives too):

| Run | Chromium | Firefox | WebKit | digest |
| --- | --- | --- | --- | --- |
| 24 d, k 14 (the default), `kappa` 20, 16 trees, 8 shared | 3.64 | 3.80 | 3.28 | `123d55b96f594a63` |
| 24 d, k 15, 8 shared | 3.73 | 3.75 | 3.29 | `70d760bdee3363a0` |
| the same, 6 handed over | 4.92 | 7.95 | 4.51 | the same |
| the same, 4 handed over | 6.60 to 7.09 | 7.83 to 8.15 | 5.79 to 6.23 | the same |
| the same, 8 handed over | 4.59 to 4.92 | 9.64 to 9.68 | 4.03 to 4.61 | the same |
| the same, 1 worker | 20.75 | 20.16 | 18.99 | the same |
| 24 d, k 30, `kappa` 30, 8 shared | 6.77 | 6.51 | 5.91 | `4c9f740b06ee8680` |
| 50 d, k 14, `kappa` 30, 24 trees, 8 shared | 12.75 | 13.08 | 11.50 | `c75b0b2e9977fb42` |

Node, 24 dimensions: 1 / 2 / 4 / 8 shared threads 20.4 / 10.3 / 5.6 / 3.5 s;
2 / 4 / 8 handed over 10.9 / 6.5 / 4.3 s. The recall phase takes 0.22 to
0.28 s at 24 dimensions and 0.81 to 1.01 s at 50 on 8 shared workers in the
three engines (6 to 9% of the run), 1.5 to 1.7 s on one worker (8%), 4 to 19
ms just above the switch (8 to 10% at 24 dimensions, 17 to 20% at 50). The
search's memory is 603 bytes a cell at 24 dimensions with `kappa` 20 and 957
at 50 dimensions with `kappa` 30.

**The rates the two programs state** (one worker's nanoseconds for one count
of a phase's stated work, as the slowest of the three engines ran each phase
on shared memory at 561,947 cells and 24 dimensions, load 6 to 11):
`neighbor-search`: `finite` 3.3, `orderTop` 0.95, `orderSub` 1.8, `permute`
3.8, `trees` 0.71, `init` 0.63, `reverse` 4.7, `join` 1.8, `recall` 0.14,
`remap` 16; `neighbor-exact`: `search` 0.29. How true the stated work is,
each phase's measured time over its count across 45 Node runs (562,000 to 5
million cells, 24 and 50 dimensions, `kappa` 14 to 45, 16 to 48 trees): the
most over the least is 1.55 for `trees`, 1.81 for `init`, 2.26 for
`reverse`, 1.78 for `join` and 3.00 for `recall` (which is not proportional
to the dimensions, a small error on a phase of 4 to 9%). `reverse` and
`join` assume 5 rounds; real runs took 3 to 6. A run of 4.5 million cells at
50 dimensions was priced at 277 s from these and took 284.7 s.

**Above this size, from prototypes of the kernels** (2026-11-15; Chromium,
shared memory, 8 workers, 24 dimensions, k = 15, latents tiled in memory;
the machine's load was 7 to 170). The product's programs were not run above
5 million cells.

| Cells | Search | Weights | UMAP, 300 epochs (scaled from 200) | Leiden | Chain | Peak above idle |
| --- | --- | --- | --- | --- | --- | --- |
| 561,947 | 3.0 s | 0.88 s | 31 s | 7.2 s | 42 s | 0.43 GB |
| 1M | 5.6 s | 1.5 s | 57 s | 15.3 s | 80 s | 0.67 GB |
| 2M | 12.6 s | 2.9 s | 148 s | 36.5 s | 3.3 min | 1.2 GB |
| 5M | 42 to 46 s | 7.9 s | about 530 s | 101 to 112 s | 11.5 min | 3.4 GB |
| 10M (a 64-bit memory) | 170 s | 17.5 s | 1,279 s | 255 s | 28.7 min | 6.6 GB |

A 32-bit WebAssembly memory (4 GiB) holds the search to about 7.7 million
cells at 24 dimensions and k = 15 (5.9 million at 50 dimensions, about 4.5
million at k = 30).

### Tried and reverted

| What | Why it went |
| --- | --- |
| A cap on reverse neighbors separate from `kappa` | The recall of 1.25 × `kappa` for a few percent less time at the same memory: not worth a second parameter |
| A stamp array of n integers a worker for "met already" | No faster than the small hash set, and it grew with the cells |
| Abandoning a candidate by its head distance inside the rounds | No gain |
| A smaller stopping share (0.0002) | One more round, the same recall |
| Leaves of 60 cells | The recall of twice the trees, no cheaper |
| Trees stepping once per factor of 8 in cells at every dimension | 0.9505 / 0.667 at 4 million cells and 50 dimensions |
| The exact recall sample as a kernel of its own, row by row (the prototype's) | It cost as much as the search in Chromium (3.9 s at this size, 34 s at 5 million cells) |
| A 64-bit module run in tests by a helper that copied the arena in and out of a 64-bit memory | The engine runs a 64-bit arena itself; the comparison test runs the 64-bit binary natively and the helper is gone |

### Known limits and open items

- **One default misses the recall bar above the scale bar.** At 50
  dimensions from 2 million cells with k = 14 (`n_neighbors` 15), the 1st
  percentile is 0.786 against 0.80: the hardest 1% of cells miss 3
  neighbors, and 3 of 15 is 0.80 where 3 of 14 is 0.786. For k = 15 and 30
  the bar holds at every size measured, three times exactly at 0.80. What
  would meet it at 2 million cells: 192 trees at `kappa` 30 (0.9848 / 0.857
  in 82 s against 50 s, no more memory) or `kappa` 44 at 96 trees (0.9805 /
  0.857, 76 s, 1,307 bytes a cell). At 4 million nothing that meets it for
  k = 14 could be measured in a 32-bit memory. The rule is kept; the result
  says its recall and its distance ratio (1.0020 on average under the rule
  at 2 and 4 million cells, a worst cell of 1.04 to 1.055).
- **The rule is measured at 24 and 50 dimensions only**; outside that range
  it keeps the nearer value. At 50 dimensions the tree count doubles with
  the cells (192 at 5 million, 384 at 10 million), which is the only trend
  the data supports and is unmeasured past 4 million.
- **A cell of the approximate search can have fewer than k neighbors**; the
  graph's weights handle a short row.
- **Not held by a test:** a run above 4 GiB with pointers above 2^32
  through the engine in every engine (one ran in Chromium,
  {ref}`compute-record-engine`).
- **Not measured:** dimensions other than 24 and 50; sizes above 5 million
  cells at 24 dimensions and 4 million at 50 with the product's programs;
  any real latent space other than this dataset's; stopping a full-size
  run's time in a browser beyond {ref}`compute-record-engine`'s table.
- **Which values scanpy passes to pynndescent** was not checked: the
  comparison is of scanpy's result as a black box.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The two programs, the rule, the switch, the bar | `numerics/programs/neighbor-search.js`, `neighbor-exact.js` | `numerics-neighbors` (the exact search against brute force, every row of the approximate search, the recall it reports, the rule never falling with the cells), `numerics-programs` |
| The kernels and their twin | `scripts/wasm-numerics/neighbors.c`, `numerics/wasm/neighbors-twin.js`, `assets/wasm/numerics.wasm`, `numerics64.wasm` | `numerics-neighbors` (the 64-bit module against the 32-bit one, the modules against a rebuild), `numerics-programs` (the binaries against the twin) |
| The build | `scripts/build-wasm-numerics.mjs`, `scripts/lib/wasm-toolchain.mjs` | `wasm-codecs-contract`, `numerics-neighbors`; `node scripts/build-wasm-numerics.mjs --check` |
| The method on a latent of the reference size | `app/compute/kernels/neighbors.js` | `compute-validation-neighbors` |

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
WebAssembly memory), members take units from a shared counter and meet at a
barrier after each phase call (`control.js`), and the reader worker fills
inputs and reads outputs in place. On any other page (a notebook frame can
never be isolated) each member holds an arena of its own on buffers handed
over: after a call each member posts the others the bytes of the ranges it
wrote, and an output's ranges go to the first member only. What one member
posts for another goes to the page as an event of the run, and the page
passes it on at once to the other member's worker with the same buffers
transferred again (`KERNEL_PASS`, `member.js` `deliverToMember`). The page
reads nothing of a message, copies nothing and keeps nothing.

**A computation is a chain of programs in one arena** (`engine/chain.js`
`planChain`, `engine/layout.js` `chainLayout`): the arena is laid out for
every step before the first runs, with each buffer's lifetime, so a later
step reads an earlier step's output where it lies (a `link`) and no step
waits for the collector to free the one before it. The arena is a 64-bit
WebAssembly memory when the whole chain passes what a 32-bit one holds
(65,535 pages).

**An array reaches a run or leaves it as a handoff** (`engine/handoff.js`):
a region of the shared arena, or a port it crosses in pieces of whole rows of
about 16 MiB, under credit (a window of 2 pieces, then one more for each
piece done). An input and an output cross between the reader worker and the
gang's first member; the page holds no array on either transport.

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
the layout come from one function. A chain's memory is counted while it is
open (the `'compute'` part of the working set, {doc}`27_decisions_memory_model`).
After a chain on shared memory its arena is kept for the next that fits, as a
holder of the `analysis` share; on handed-over buffers the gang's workers are
ended, which is what gives their arenas back.

**The worker count follows the machine, never an engine's name**: the pool's
size, what each program takes (`workers(transport, poolSize, S)`), the
memory the page may use, and the page's own frames
(`app/worker-pool/frame-watch.js`). Only a frame the page waited for with
its thread free, and with nothing of its own being drawn, is counted: what
held the page's thread is taken off each frame, and a frame that closes
behind the viewer's own drawing is not judged
({ref}`compute-record-frames`). A chain whose runs had such a wait longer
than 50 ms lowers the count for the next chain, to the workers it ran on
scaled by 50 ms over its longest wait (one worker fewer at least), unless
the page waited as long just before it; two chains in a row without
one raise it by one; a raise the next chain takes back doubles the chains
the next raise waits for. The count is kept across visits under the browser
and its cores. A result is the same at any count.

**Time is priced from rates by worker count.** A run measures each phase of
each program and keeps the time one count of the phase's work takes *on the
number of workers it ran on* (`'<program>.<phase>@<workers>'`,
`noteKernelNs`; an earlier measurement on the same number counts half as
much as the one after it; kept across visits). A price takes, for each
phase, the rate of the workers the step would run on now: measured on that
number, that measurement, and the price is not an estimate; measured on two
or more other numbers, a part every run has and a part divided among the
workers, fitted by least squares (neither below zero), `estimated`; measured
on one other number, that measurement divided among the workers,
`estimated`; never measured, the rate the program states for one worker,
divided among the workers, `estimated`.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | Shared memory is a transport, not a second algorithm | The kernels are deterministic, partitioned work, so a result never depends on threads; where memory cannot be shared the same kernels run on handed-over buffers | Two implementations of a kernel |
| 2026-11-12 | Memory is shared where the page is isolated | Prototypes at 561,947 cells: the neighbor search is 2 to 4 times faster and holds 0.7 to 1.6 GB against 4.0 to 6.8 GB on 8 workers (copied, the workers sent each other 7.5 to 14.6 GB of rows a run); UMAP is 1.4 to 1.9 times faster (one shared copy of the positions stays in the processor's cache, eight private copies do not) and about 500 MB lighter; Leiden's ladder about 600 MB lighter at the same speed | Handed-over buffers everywhere |
| 2026-11-15 | A unit declares what it writes, and a guard holds it to that | On handed-over buffers a member must post exactly the bytes it wrote; a unit that wrote elsewhere would give a result that depends on the transport. The one-thread executor runs every example under a write guard | A program trusted to write only its own |
| 2026-11-15 | One arena a chain, laid out before the first step | Steps that allocated their own buffers left the finished ones to the collector: WebKit grew from 2.8 to 6.3 GB over four steps at 5 million cells in a prototype | A step that relies on the collector |
| 2026-11-15 | A price is the plan the run follows | The workers, the bytes and the layout are computed once, by the same function, so what was said before Run is what runs | A price worked out beside the run |
| 2026-11-15 | Links are given when the chain is opened; a fill is `(target, signal)` | The layout needs the links. A fill's signal aborts when the run stops or fails: without it a stopped run left a sender waiting for ever | Links named at each run; a fill with no end |
| 2026-11-15 | A member goes back to its worker's tasks between units | An analysis sent to every worker during a search came back in 5 to 53 ms in every engine on both transports | A second pool for kernels, each sized for the whole machine |
| 2026-11-15 | A port is closed only after its end was answered | Firefox loses a message posted on a port closed before it is joined to its other end: an empty input's end, sent and closed in one task, never arrived (the one hang of the first browser run). Ports in use are also held from module-level sets, so no engine collects one whose only holder is its own handler | A sender that closes after its last piece |
| 2026-11-15 | A chain on handed-over buffers is closed by ending its workers | It is the one sure way to give their arenas back; it costs 60 to 240 ms | A release message that leaves the memory to each worker's collector |
| 2026-11-15 | A held worker is never replaced or retired; a cancelled task on one comes back at the next checkpoint | On a page that shares no memory it holds its part of the run | The pool's idle rule applied to a member |
| 2026-11-15 | The worker count follows the page's frames, by the frame budget over the longest wait for a frame | Frames grew about as the workers did (Firefox on handed-over buffers over ports: 142 to 175 ms at 6 workers, 92 at 5, 108 to 117 at 4, 33 to 43 at 2 or 3). Lowering by one worker a chain from the pool's size did nothing while the search's own cap of 6 was under it, and needed four chains to settle | A worker count by engine name; one worker fewer a chain |
| 2026-11-15 | A raise that the next chain takes back doubles the wait before the next raise | A machine that holds only so many workers is asked for one more ever more rarely | A probe every other chain for ever |
| 2026-11-15 | Rates are stated by a program until a machine has run it, for each transport (`rates: {shared, handed}`, `numerics/program.js` `TRANSPORTS`; one code path reads them, `kernel-run.js` `stepTime`), as the middle of the three engines | A first run needs a price. The first build stated one number a phase, the slowest engine's shared-memory figure: it priced a first UMAP step on shared memory at 2.1 to 2.7 times its time (70.7 s said, 26.4 to 33.3 s taken in Chromium and WebKit) and neighbors on handed-over buffers at about half. A single UMAP price within a factor of 2 of every record would have to lie between 41.8 and 52.8 s, with no margin at either end, so each transport has its own. Restated from 32 records, every first price is 0.59 to 1.44 of the time taken ({ref}`compute-record-run`). The machine's own rates replace them from its first run | No price before the first run; one number for both transports; the slowest engine's shared figure for both |
| 2026-11-15 | Measured rates are kept by worker count | The frame rule changes the workers between runs, and a phase does not scale linearly on every transport. Kept as worker-time and divided by the next count, a UMAP after a run that lowered the gang from 8 to 3 was priced at 8/3 of what was measured (176.5 s said in Firefox, 115.5 s in WebKit, against steps of 83.6 s and 55.6 s on 8 workers). A count that never ran now says it is an estimate | One rate a phase as worker-time; a scaling curve stated in code (a number of one machine and transport) |
| 2026-11-15 | On handed-over buffers a gang's bytes go through the page, in every engine | Firefox routes a message between two workers of one page through its parent process, on the thread that also sends the page its frame ticks: over ports six workers exchanging 5.6 GB took 2,733 to 2,882 ms with frames of 100 to 116 ms; passed on by the page 788 to 856 ms with frames of 18 to 36 ms. Chromium and WebKit are equal or faster by the page ({ref}`compute-record-frames`). One path for all engines | Ports between members; a path by engine; a hub worker with the members as its children (the pool's workers are the page's) |
| 2026-11-15 | No measurement of the page's memory is taken while a computation's shared memory lives | The browser counts a shared buffer once in every thread that holds it: it reported 5 to 9 GB for searches that held 0.7 to 1.6 GB on 8 workers, and the excess would trim every cache | Sampling during a shared run |
| 2026-11-15 | No buffer size is assumed | The largest `ArrayBuffer` an engine grants has changed between builds ({doc}`27_decisions_memory_model`); the engine is asked, and an array it refuses is made in a WebAssembly memory, a 64-bit one past 2^32 bytes | A constant for an engine's largest buffer |
| 2026-11-15 | Nothing is refused for its size | A price names a `limit` (the memory the page may use; a 64-bit memory the browser lacks) and the run stays the person's to start; an allocation the engine refuses is the limit | A cap on cells |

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
  `compute-determinism.spec` runs every example of every program in an
  engine on one worker and eight, on both transports; `node
  scripts/compare-determinism.mjs` holds the engines' records to one result
  ("30 runs: one result in chromium, firefox, webkit").
- **Memory counted.** 339 MB shared; 1.91 GB on 6 handed-over workers (one
  318 MB arena each).
- **A 64-bit arena.** 4.5 million cells at 50 dimensions (a tiled latent) in
  Chromium ran in a 64-bit memory of 4.98 GB in 284.7 s, longest frame 16.7
  ms. The price before the run, from the stated rates, was 277 s.
- **Prices.** A price made from a run's own rates repeats that run within
  3% on the same workers.
- **The frame rule over five chains in one page** (Firefox, handed over,
  over ports, before the raise's damping): 6 workers (142 ms) → 3 (43 ms,
  40 ms) → 4 (108 ms) → 2 (41 ms). The cost is time: 7.3 s at 6 workers,
  9.0 s at 3, 11.5 s at 2.

What an engine grants (Playwright's builds of 2026-11-15): one `ArrayBuffer`
or `SharedArrayBuffer` of 8 GiB in Chromium and 16 GiB in Firefox and
WebKit; a 32-bit `WebAssembly.Memory` of 2^32 bytes in all three; a 64-bit
one was granted to 16 GiB in all three. The code assumes none of these.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Lowering the worker count by one a chain from the pool's size | Two chains changed nothing under the search's cap of 6, and Firefox needed four chains to settle |
| A sender that closed its port right after its end | It hung Firefox (Decisions) |
| A release message for the workers' arenas instead of ending the workers | It leaves the memory to each worker's collector |
| One rate a phase as worker-time | Wrong by the ratio of the worker counts wherever a phase does not scale linearly (Decisions) |
| Ports between the members of a gang on handed-over buffers, the page in no round of a run | Firefox's frames ({ref}`compute-record-frames`); smaller pieces did not help (1 MB: 83 ms frames; 64 KB: 282 ms) |
| The search held to a 32-bit memory until it alone passed it | The chain has one arena: it is 64-bit when the whole chain passes a 32-bit memory, so between about 6 and 7.7 million cells at 24 dimensions the search runs the 64-bit build |

### Known limits and open items

- **A count cut far comes back slowly**: one raise for two clean chains,
  fewer after a raise was taken back; a count cut from 8 to 2 by one wait of
  200 ms takes twelve chains to come back. The count is kept across visits;
  the patience of the raise is not.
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
- **Not tested:** a worker that dies in the middle of a gang's round in a
  browser. The pool's failure path ends every run of the gang, and a
  contract test holds a worker that fails mid-run through the product's run
  ({ref}`compute-record-run`).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a program is, and its checks | `numerics/program.js`, `numerics/rng.js` | `numerics-engine-contract` (toy programs: a malformed program refused by name, the write guard, the reversed order, a stop, a unit that throws, both transports, progress, the random numbers) |
| The executors, the layout, the chain, the handoff | `numerics/engine/inline.js`, `member.js`, `gang.js`, `control.js`, `layout.js`, `chain.js`, `handoff.js` | `numerics-engine-contract` (a chain's layout, an array over a port within the receiver's credit, messages passed and none after the run), `numerics-programs` |
| The pool and its gangs | `app/worker-pool/worker-pool.js`, `pool-worker.js`, `task-types.js`; `app/analysis/operations/worker-tasks.js` | `kernel-run-contract` (runs, chains, prices, stops and tasks during a gang, on real threads, on both transports), `worker-pool-dispatch-pacing`, `worker-idle-retirement-contract` |
| Prices, chains, rates by worker count | `app/worker-pool/kernel-run.js`; `utils/machine.js` (`kernelNs`) | `kernel-run-contract`; browser `compute-scale.spec` |
| The frame rule | `app/worker-pool/frame-watch.js`; `utils/machine.js` (`gangWorkers`) | `kernel-run-contract` |
| Memory: the `'compute'` part, the hold on the browser's measurement, 64-bit memories | `data/memory-budget.js` (`holdMeasuredSamples`), `utils/large-arrays.js` (`makeMemory`, `wideMemoryAvailable`) | `memory-budget-contract`, `large-arrays-contract` |
| One result in every engine | `scripts/compare-determinism.mjs` | browser `compute-determinism.spec` |

(compute-record-store)=
## The computed store

### What it does now

What a computation makes is kept in this browser, so a result is computed
once and read like stored data from then on. A **result** is one run of one
method. It is a small AnnData-shaped Zarr store (version 2, uncompressed):
each element the run made sits under the path it has in an AnnData
(`obs/leiden`, `obsm/X_umap`, `obsp/connectivities`, `uns/neighbors`; a
modality's own `var` and `varm` under `mod/<name>/`), encoded as anndata
encodes it. An array of one value per cell holds the cells of the result's
scope in ascending original position.

Where its bytes are:

| What | Where |
| --- | --- |
| Zarr documents, and arrays of up to 64 KiB | the result's `entries`, beside its record in the catalog of kept data (IndexedDB `cellucid-kept`) |
| every other array | one file a result, `cellucid-computed/<dataset>/<id>.bin` in the origin-private file system, each array starting on a 16 KiB page |
| a result whose arrays come to less than 1 MiB | no file: its bytes are kept with its entries |
| a result the browser has no room for, and every result of a window without storage | memory, for as long as the dataset is open in the tab |

`<dataset>` is the digest of the file with its version (and its address's);
a file whose version cannot be told gets a folder of the opening's own,
which goes when the dataset closes or its tab dies. `<id>` is the SHA-256 of
the result's recipe (what its values depend on), so asking for the same
computation again finds the result.

The reader worker of the open dataset is the one writer
(`data/kept/computed-store.js`): `computedClaim(id)` answers the record of
the result kept or a write to store it with; `computedPut` stores one
element from arrays in hand or handed over by a kernel run (read where they
are in shared memory, or as they arrive over a port, a piece at a time);
`computedFinish` writes the record last. A second tab that asks for a result
being written waits and is answered the first one's record. Reading goes
through the page checksums: a page that does not match forgets the result,
which is then made again.

Each element has a **digest**: of its arrays' data types, shapes and the
CRC-32 of each 16 KiB page, with its literals (categories, a shape, the JSON
of an `uns` value). It is taken as the bytes pass and is the same however the
array arrived and wherever it is kept.

A record carries two **code stamps**: how the result is laid out, and the
kernel of the method that made it (one fingerprint a method, derived from the
methods the app registers; the WebAssembly binaries are part of it when the
method calls them). A result stamped by other code is never read; it is made
again from its recipe.

Results are kept **by reference** (`computedRefer(holder, ids)`). The tab
refers to every result a step of the open history names, a saved state to
the results it names; what nothing refers to is the first to go when room
is needed, and is removed when a page idles. Session › Stored › Manage lists
a dataset's computed data as one row, with its results behind *Results*.

**The cells of a scope** (the cells a result was computed on, as ascending
original positions, named by their digest, held as an encoded cell set) are
kept exactly as long as something names the scope. In the catalog: beside
the first result computed on it, or beside the reference of a holder that
names it, so a result that is named and not made (one of a session opened
as recipes) still has its cells after a reload; the transaction that removes
the last record or reference that names a scope removes the scope. In the
store's memory (counted in the working set as `computed scopes`): only what
the catalog does not hold and something still needs: a scope told for work
that has not ended, one a result kept in memory is computed on, or, where
nothing lasts, one the open history names. A told scope is settled by its
result being written, by a holder naming it, or by `releaseScopes` (the work
ended with no result). `scope(digest)` answers either place.
`computedRecord(id)` answers whether a result is kept, with
no claim (a price asks it).

### Decisions and why

All of 2026-11-15, each from the measurements below.

| Decision | Why | Weighed against |
| --- | --- | --- |
| one file a result, no manifest, no file an array | a result is the unit that is made, referred to and removed; one engine counts every small file as a megabyte | a directory a result with a manifest (four small files a result, and in every walk of what is kept); a file an array |
| a result under 1 MiB has no file | WebKit's storage estimate charges a 64 KiB file 1 MiB, and twenty of them 20 MiB (Measurements); a cluster column of a million cells is 1 MB | a file for every result (twenty small results would count as 20 MiB of the quota) |
| arrays start on a 16 KiB page, and an array's digest is made of its own pages' CRC-32s | the checksum a read is checked against is the checksum the digest is made of: taken once as the bytes pass, at the rate of a checksum, on either transport; SHA-256 over the values would be a second pass (46 MB/s without WebCrypto, and WebCrypto takes no shared view and no stream) | SHA-256 of the values; one digest a result |
| every piece is copied into a buffer of the worker's own before it is written | a synchronous access handle accepts a view of shared memory in every engine, but WebKit writes from one at 197 MB/s against 4.4 GB/s from an ordinary buffer (Measurements); one path for every engine and both transports | writing straight from the arena region where an engine is fast at it (two paths) |
| a categorical's codes are narrowed to anndata's width as they pass | a kernel labels in 32 bits; a million cells in 8 clusters are 1 MB kept, not 4, and the element is what anndata would write | storing the kernel's width |
| a write the browser refuses twice keeps the result in memory | the computation is done and the person waits for it: losing it to a full disk would run it again for the same refusal | failing the run; a size refused before the write (an estimate is not a limit) |
| a result of a file without a version belongs to the opening | nothing tells a later opening that the bytes are the same; a result of other bytes must never be shown | keeping them under the address (wrong values after the file changed) |
| the method's kernel has a fingerprint of its own | a fix to one kernel makes that method's results again and no other's; the layout's fingerprint covers only what decides a kept result's bytes and names | one fingerprint for all computed data (every kernel change would empty every result) |
| a method's fingerprint follows its kernel module and the programs it runs, never the engine (`numerics/engine/`), the pool (`app/worker-pool/`) or the description of a program (`numerics/program.js`) | those decide when and where work runs; a change to scheduling must not make every result again | covering everything a kernel imports |
| an array over a port is read and filled only under a signal, and the store adds one that ends with the dataset | a sender that is gone (a run stopped, a worker replaced) would leave the store waiting for a piece for ever, holding the result's writing lock | a wait without an end |
| an element that fails part-way stops its result | its bytes are already in the result's file; a result is written whole or not at all | removing the element's bytes from the middle of a file |
| the Stored listing and the place of results are a module the page loads without the writer | the page lists, removes and collects; only the reader worker writes | one module (the page would carry the writer) |
| a scope's cells are the store's, kept exactly as long as something names the scope (2026-11-16): in the catalog while a kept result computed on it, or a holder, names it, removed in the transaction that removes the last of them; in memory only for work that has not ended, for a result kept in memory, or where nothing lasts | the history names a scope by its digest alone, so the cells must outlive a result's mount somewhere, and the store is where a later visit looks anyway. As first built no code deleted a scope's record, and the memory copy of a scope whose run ended without a result had no owner | the reader holding every scope it was told of for as long as the dataset is open (4 bytes a cell for each, also for a run refused or stopped); holding a scope from a run's naming to its mount (the reader cannot tell which claim a scope is for, and a queued run may wait behind other mounts); scopes listed in Stored on their own |
| a run or a push that ends with no result hands its cells back (2026-11-16): the resolver records each telling of a scope, and the run hands them back once no method's action is under way (`run.js` `settleScopes`, on `actions.whenPrepared()`); a count of tellings lets two runs on the same cells end in either order | a scope told for a run that was refused, stopped or superseded stayed in the store's memory for as long as the dataset was open | a scope released by the run that told it, whatever other run still needs it |
| the cells of a result that is named and not made are kept in the catalog beside the reference (2026-11-16): the tab and each saved state say the scopes of the results they name (`catalog.setRefs(holder, ids, {named, cells})`) | a session opened as recipes had its scopes in the store's memory only, so after a reload the autosaved history named a scope nothing held and making the result was refused. The catalog is where the reader worker already looks, it is keyed by the dataset's version and shared by tabs, the sweep runs there, and an unsaved tab's history has no array store | the history's array store |
| a kept result is not byte for byte what a saved AnnData holds | a result is uncompressed, on its scope's rows, each array at its real width; a copy lays an element out for the file it joins (the file's rows, chunked by role, deflated). The values are the same | one layout for both (a compressed result would be decoded on every read; a result on the file's rows would be mostly missing values for a subset) |

### Measurements that justify it

Chromium 158, Firefox 159 and WebKit 27.2 (Playwright's builds), macOS, one
machine, a page with cross-origin isolation on a loopback server, a
persistent profile; 2026-11-15.

| What | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| a synchronous access handle written from, and read into, a view of a `SharedArrayBuffer` (8 MiB, and a 4,000-byte view at an offset) | works, bytes the same | works | works |
| writing 8 MiB pieces from a shared view | 1,365 MB/s | 3,602 MB/s | 197 MB/s |
| the same from a buffer of the worker's own | 3,242 MB/s | 3,017 MB/s | 4,364 MB/s |
| what the storage estimate adds for one file of 64 KiB / 256 KiB / 1 MiB / 4 MiB / 16 MiB / 64 MiB | its size + about 160 bytes | its size | 1 MiB / 1 MiB / 2 MiB / 8 MiB / 32 MiB / 64 MiB |
| twenty files of 64 KiB (1.25 MiB of data) | 1.25 MiB | 1.25 MiB | 20 MiB |
| the estimate after everything was removed (87 MiB written) | 0 | 0.47 MiB | unchanged (384 MiB) |
| a page reading one result's `File` while a worker writes another file of the same folder, for 3 s | 5,932 reads, none wrong, no error | 6,567 | 3,961 |

The same small results as values of an IndexedDB store instead (random
bytes, one transaction each):

| What the estimate adds | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| twenty values of 64 KiB (1.25 MiB) | 1.26 MiB | 1.53 MiB | 1.25 MiB |
| one value of 1 MiB | 1.00 MiB | 1.01 MiB | 1.00 MiB |
| after the store was cleared (2.25 MiB written) | 0.02 MiB | 1.62 MiB | unchanged (2.25 MiB) |

So: shared views can be written directly but are not (WebKit); small
results are not files but values beside their record (WebKit's megabyte a
file against the bytes themselves in IndexedDB, in every engine); WebKit's
estimate does not fall when files or values are removed (Firefox's falls
late for a database), which is why room is never refused on an
estimate and a refused write is the limit; two tabs may read one result
through `File` while another result is written beside it.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Writing each piece of an array in shared memory straight from the arena region | 22 times slower in WebKit than a copy first (Measurements); one path was kept |
| The tab's lock (`cellucid-tab/<tab>`) as the lock a tab-only result goes with | the reader worker writes the results and holds no page's lock; the folder's own lock, held by the store for its life, says exactly whether the store that wrote them is gone |
| `release()` of a lock as a plain call | a lock is free some tasks after its holder lets go, so a removal right after a release found it held; `release()` now answers a promise |

### Known limits and open items

- **A result's record holds what a list needs of each element** (`about`:
  categories and their sizes, a range), so a categorical with very many
  categories makes a large record, and the Stored listing reads every
  record. Nothing is cut.
- **A result kept in memory** (a full disk, a window without storage) is the
  tab's only: another tab computes it again, and it is gone when the dataset
  closes.
- **The storage estimate is not trusted downward in WebKit**: it does not
  fall after a removal, so "free" in Stored › Where it's kept can understate
  what is free there.
- **`stored.list` / `stored.remove`** (an agent, a notebook) list and remove
  a dataset's computed data as one item; one result is removed in the dialog
  only. Naming results there changes the action catalog, a file shared with
  the Python and R packages.
- **A method's fingerprint needs the methods' module to load in Node** (the
  generator imports it): it must not touch the DOM when it is imported.
- A damaged page is found when it is read, not before: the read fails,
  the result is forgotten, and whoever shows it has it made again
  ({ref}`compute-record-mounted`).
- **A session's scopes of results the opened history never names** stay in
  the store's memory until the dataset closes.
- **Where a window keeps nothing** (no IndexedDB), the cells of a result
  that is named and not made die with the page, and making it after a
  reload is refused with a sentence.
- **The eviction order under pressure has no browser walk**: the long-day
  spec's results are each under 1 MiB and kept with their records.
- **Converted R objects and MatrixMarket folders kept in a browser are
  converted again once** after this change, and kept gene indexes rebuilt
  once: the element writer and the views their code stamps cover changed
  (the decoder record's module is in the gene index's fingerprint as well).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a kept result is | `data/kept/computed-format.js` | `computed-store-contract` |
| The store, its place, listing and removal | `data/kept/computed-store.js`, `data/kept/computed-results.js`, `data/kept/handoff.js`, `data/anndata-reader-worker.js` (`computed*`), `data/anndata-reader-client.js`, `data/base-anndata-adapter.js` | `computed-store-contract`, browser `computed-store.spec` |
| Code stamps | `scripts/kept-code-fingerprints.mjs` | `kept-code-fingerprints-contract` |
| Stored › Manage | `app/ui/modules/kept-stores-dialog.js` | `kept-stores-dialog`, browser `kept-stores-dialog.spec` |
| References from the tab and the saved states | `app/compute/refs.js`, `data/kept/catalog.js` (`setRefs`, `dropHolder`), `data/kept/room.js` | `computed-domain-contract`, browser `compute-long-day.spec` (the catalog ends holding exactly what the history's references name) |
| The catalog of every kept kind, its locks and its room | `data/kept/catalog.js`, `locks.js`, `room.js` ({doc}`23_decisions_partial_reading`) | `kept-catalog-contract`, `kept-catalog-bounds` |

(compute-record-mounted)=
## The reader's mounted view, and what a computation reads

### What it does now

#### Mounted elements

What a computation made is **presented as part of the open dataset**. A
computed column is an `obs` column of the reader, a computed embedding an
`obsm` array, a computed graph an `obsp` graph, a modality's computed
`var`/`varm` element a child of that modality: every reader method, the data
mapping, the field lists, a saved AnnData and the neighbor graph read it
through the call that reads a stored one. Nothing that reads asks whether an
element was computed.

`AnnDataReader.mount(requests)` (`data/anndata/reader/mounted.js`) names the
whole set to present, and the reader applies the difference:

```
requests: [{ id, scope: { digest | null, cells? }, elements: [{ slot, key, modality?, about }] }]
answer:   { generation, obsKeys, notes, probes, added, removed, replaced,
            results: [{ id, made, reason, bytes, path, elements: [{ slot, key, modality, digest }] }] }
```

The file's own keys keep their order and the mounted ones follow in the
order of the requests, so a stored element keeps its place in every list
(`obsm/{i}`, a field's index). A key the dataset already has is refused.
`mount` of the set already presented does nothing and answers the same
table.

The reader keeps two **bases** (the store as stored, and the root of the open
cells) and builds its two roots from them at every mount
(`views/mounted.js` `mountedRoot`: a group with children added,
`view-nodes.js` `groupWith`). The bases are never changed, and one object
stays one object when nothing but the file is open.

A result's array holds one value per cell of its **scope** (the cells it was
computed on, ascending original positions). How a base's rows lie on a
scope's is a **placement** (`placementOf`), made when an element of the
scope is first reached on that base:

| The base's rows on the scope's | What a node is |
| --- | --- |
| the same (every cell in file order, scope every cell) | the result's own node |
| each a row of the scope | the result's rows gathered through the open cells' row lookups (`cell-subset.js` `columnRows`, `obsmEntryRows`), read by ranges of the result's local file |
| some rows outside the scope | the gathered rows with the rest missing: a categorical gains a missing code, a number is NaN, an `obsm` row is NaN, a cell outside a graph's scope has no edges |

The reader holds a scope's cells and the placements made of them only while
a mounted element is of the scope: they are counted in the working set as
`computed maps` (a placement is 4 bytes a row of the base plus the row
lookups, 16 bytes a cell of the scope) and go at the end of the mount that
leaves no element of the scope. A scope it does not hold is found in the
computed store ({ref}`compute-record-store`): a mount holds what it finds; a
computation's read and a save hold it only while they run.

A computed **graph** on other rows than its own is never built whole
(`views/placed-graph.js`). `graphPlacement` names the stored graph and the
two maps, which `graph-lines.js` reads lines, rows or an induced subgraph
through, in the stored graph's own rows (the path the edges and the k-NN
tool take). Its own arrays, for a caller that reads the matrix (a saved
AnnData), are read a range at a time: `indptr` from the stored pointers
alone, a range of `indices` or `data` by gathering the stored lines it
covers, renaming their columns and putting each line in ascending order.

A categorical column says how many categories it has before it is read
where the reader knows that without a read (`getObsFields()`'s
`categoryCount`: a computed column's result holds it, a Zarr store's
metadata holds a stored one's), the same key for a stored and a computed
column.

#### A result that is not here

A result named by a request and not in this browser (never made here,
removed for room, written by other code, found damaged) is mounted all the
same, from what the request says of each element (`about`: kind,
categories, shape, data type). It is listed, and the data mapping shows it;
a read of its values is refused with `ComputedNotMade`
(`data/kept/not-made.js`, code `COMPUTED_NOT_MADE`, `details: {id, slot,
key}`). The snapshot says which (`made: false`) and why (`reason`:
`never`, `evicted`, `other-code`, `damaged`).

A damaged page of a result that is mounted is the same refusal: the store
forgets the result, the reader closes its root so every later read of it is
refused the same way, and the result stands in from then on.

The page answers the refusal in one place:
`AnnDataReaderClient.setNotMadeHandler(fn)`. A call the worker refuses with
`COMPUTED_NOT_MADE` (any call but `mount`, and none that handed buffers
over) awaits `fn({id, slot, key}, {signal})`, which has the result made and
mounts again, and is then sent once more. So a result removed for room is
made again on first need, by whichever read needs it.

#### What follows the mount

- **A reopening.** The mount is carried when the cells open are read again
  (grown, cut, put in priority order, another subset): the same results are
  presented on the new rows, placements made anew, results held throughout.
- **A resumed worker.** The client keeps the requests and sends them again
  to a worker started in place of one the browser stopped.
- **A saved AnnData.** `storedRoot()` (what a copy is written from) includes
  the mounted elements on every cell of the file, and refuses with
  `ComputedNotMade` when one of them is not made; `storedRoot({without})`
  leaves named elements out.
- **The adapter** (`BaseAnnDataAdapter.applyMount(snapshot)`): the
  data-mapping catalog is assembled again from the snapshot's probes with
  the embedding slots the opening resolved; fields that joined are described
  and those that left go; what was cached of a changed element is let go. It
  answers what changed by slot (`added`, `removed`, `replaced`).
- **Layouts** (`DimensionManager.rebind({provider, pathOf, dropped,
  replaced})`): the layouts of the mapping keep their keys and origin
  (`mapping`); a layout whose array was replaced is read again; one whose
  array left is unregistered, and refused while a view shows it or it is
  the default.
- **The file's own record of computed results**
  (`uns['cellucid']['computed']`, which a saved AnnData carries) is read at
  opening as `getFileMetadata().computed`: each id with the keys written. An
  unreadable record is an empty list, never a refusal.

#### What a computation reads

A computation reads the open dataset through calls of the reader worker
(`data/anndata/reader/compute-reads.js`), each a function of the reader:

| Call | What it answers |
| --- | --- |
| `defineScope(cells)` | the digest and count of a scope (null: every cell); the reader names it and tells the computed store |
| `scopeCells(digest)` | the cells of a scope named here or on an earlier visit (what a session file carries of it) |
| `fillObsmRows(key, {scope, columns, target})` | a latent space's rows, read in the order the store reads them fastest, each put at its scope row; with the scope rows that hold a value that is not finite |
| `graphShape(key, {scope})` | a graph's size among the scope's cells before it is read: the cells, a bound on the entries, whether the bound is exact, and what the reader holds while it hands the graph over |
| `fillGraph(key, {scope, check, targets})` | a neighbor graph in rows (`indptr`, `indices`, `data`, and the cells' own entries apart): `'symmetric'` through the check the drawn edges pass, or `'rows'` as stored |
| `readUns(path, {modality})` | an `uns` record with its arrays |

Each array goes where the computation holds it: a region of shared memory
written in place, or a port it crosses in pieces. Everything is read from
the store as stored, at the file rows of the scope's cells, so a result does
not depend on which cells are open or in what order the file holds them.
There is **one check of a graph with two finishers**
(`data/connectivity-edges.js`): the drawn edges' strengths and a
computation's symmetric rows are built from the same checked upper triangle
(bounds, ascending partners, no duplicate coordinate, finite non-negative
weights, exact symmetry of topology and weight; a duplicate or an asymmetry
is refused with the reason, never summed or symmetrised). While a fill runs
what it holds is counted in the working set (`compute read <n>`: its scope
rows, two slabs and the pieces under way; `compute read <n> graph`: the
check's triangle and the row merge).

### Decisions and why

All of 2026-11-15.

| Decision | Why | Weighed against |
| --- | --- | --- |
| computed elements are nodes of the reader's roots | one read path: every method group, the mapping probe, the copy and the graph readers work on a computed element with no branch; a twin test holds each answer to a stored element's | a second lookup beside the store at each call site (a branch in every reader method, and every new method a place to forget it) |
| `mount` names the whole set | the caller holds one truth (what is shown now) and cannot leave a stale element behind; the reader works out what joined, left or was replaced | `mount`/`unmount` pairs (order-dependent, and a failed half leaves the reader between two states) |
| the bases are kept and the roots rebuilt at each mount | a mount never changes what the file's own readers hold; removing a mount is building without it | editing the roots in place |
| a result's arrays are stored on scope rows and placed when read | a result is the same bytes whatever cells are open, so a reopening recomputes nothing; a placement is 4 bytes a row | storing every result on every cell (a subset's result would be mostly missing values); storing on the open cells (remade at every resize) |
| a result is read with no chunking, and ranges joined across one 16 KiB checksum page | a result is uncompressed in a local file: a read costs its bytes, and every byte read is checked against its page, so a gap shorter than a page is read anyway (Measurements: 49 ms against 1.7 to 2.1 s for the first 100,000 rows) | chunked like a remote store (a decoded-chunk cache for bytes that need no decoding); no joining |
| a placed categorical keeps the code width of the stored one | the placed column is what anndata would write for those cells; a missing code fits every signed width | widening to 32 bits (four times the bytes of a cluster column on the page) |
| a placed graph's own arrays are read a range at a time | built whole it held 8 to 16 bytes an entry for as long as the graph was presented (Measurements); the edges and the k-NN tool never read those arrays. Cellucid-ready files are priority-ordered, so the whole build would have been the common path at 10 million cells | building `indices` and `data` once (the cost of every graph, paid whether or not a copy is ever made) |
| a result that is not here is mounted from its request, and its values refuse | a saved state lists what it shows before anything is computed; the first read that needs values has them made | failing the mount (a state could not be restored until every result was made again); making every result at restore |
| one refusal, answered in the client | every read of the page goes through the client: one place has the result made and repeats the call | each caller catching the refusal (every feature a place to forget it) |
| damage found while reading is the same refusal | a damaged result and a removed one are the same to a reader: its values are not here and can be made | a separate error path to the page |
| layouts keep the origin `mapping`, and the manager gains `rebind` | a computed embedding is an `obsm` array of the mapping like any other: one origin, one provider, one way a session names it | a third layout origin (a branch in every place a layout's origin is read) |
| the reader holds a scope's cells only for its mounted elements | holding every scope it was told of kept the working set from returning to its start over a long day; the computed store keeps them anyway | a scope held while a history step names it |
| a stored categorical of an `.h5ad` or `.h5mu` says no count before it is read | saying it would load each column's group at every HDF5 opening. The count is null until known, in every format, and a reader that knows it without a read says it | reads added to every HDF5 opening so that a stored column says what a computed one does |
| one check of a graph, two finishers | a graph the page draws is the graph a computation reads, and a matrix one refuses the other refuses with the same words | a second check written for computations |
| the rows of a symmetric graph are merged from the checked triangle in ascending order | each cell with an edge still due stands in the list of the partner that edge names, so the lower entries of a row are found without the transpose. What is held beside the triangle is three cursors a cell and the pieces, on both transports: the graph is never held whole | building the transpose (the whole graph in memory, twice) |
| a matrix asked for as stored (`'rows'`) is handed over as it is, zeros and a cell's own entry included, through the same refusals of an entry | scanpy's `obsp['distances']` is not symmetric, and a method that reads it must read what scanpy would | symmetrising what is not symmetric |
| a latent row carries its scope row over a port where the file's order is not the scope's | the reader never holds the array | assembling the array in the reader first |
| a weight too small for a float32 stays an edge (the smallest float32 above zero); one past float32's range is refused | an edge must not vanish in a narrowing, and an infinity must not be handed to a kernel | rounding to zero; handing over an infinity |
| a call that handed a port over is not sent again by the not-made handler | the port went with the first sending; the caller has the result made and asks again with a new handoff. A fill into shared memory is sent again like any read | cloning a port |

### Measurements that justify it

**The mounted view** (2026-11-15; Node 24, macOS, a synthetic store of
2,000,000 cells and results in a local file):

| What | Measured |
| --- | --- |
| an `obsm` array (2 columns) of every cell through a full permutation | 0.35 to 0.43 s (a stored one in file order: 25 to 38 ms) |
| a categorical's codes of every cell through a full permutation | 0.34 s |
| the placement of 2,000,000 rows | 8 MB, and 32 MB of row lookups (16 bytes a cell) |
| the first 100,000 rows of a result in priority order, each run read alone | 1.7 to 2.1 s |
| the same with reads joined across a 16 KiB page | 49 ms |
| a mount of 5 results beside 10,000 records in the catalog | 11 ms |
| a mount of 200 results beside them | 157 ms |
| the same set mounted again | 1 ms |
| a column read after the mount | 3 to 4 ms |
| a placed graph of 18,000,000 entries (137 MiB) read whole, a range at a time, rows in priority order | 2.2 to 3.5 s, about 125 to 200 MiB live while reading, nothing held after |
| the same graph's arrays built whole | 5.0 to 5.5 s, 330 to 430 MiB held for as long as it is presented |
| its edges through the placement (`graph-lines.js`) | 0.2 to 0.6 s |

So: joining across a checksum page is what makes a priority-ordered read of
a result cost its rows; a mount is cheap enough to follow every change of
what is shown; a placed graph is read through its placement, and its own
arrays cost nothing until a copy asks for them.

**A computation's reads** of the 561,947-cell dataset (the priority-ordered
Zarr over loopback HTTP; three engines; load 6.5 to 11). Seconds; two
figures are a first and a second run.

| Fill | Chromium, shared | Chromium, port | Firefox, shared | Firefox, port | WebKit, shared | WebKit, port |
| --- | --- | --- | --- | --- | --- | --- |
| Latent (24 columns), every cell | 0.37, 0.23 | 0.34, 0.21 | 0.55, 0.29 | 0.59, 0.30 | 0.41, 0.27 | 0.33, 0.24 |
| Latent, columns 4 to 14 | 0.21 | 0.21 | 0.32 | 0.32 | 0.24 | 0.23 |
| Graph `'symmetric'`, every cell | 1.32, 1.48 | 1.32, 1.48 | 1.49, 1.43 | 1.80, 1.55 | 1.54, 1.49 | 1.53, 1.50 |
| Graph with the cells' own weights apart | 1.35 | 1.34 | 1.35 | 1.55 | 1.49 | 1.47 |
| Graph `'rows'`, every cell | 0.73, 0.74 | 0.72, 0.73 | 1.19, 1.20 | 1.47, 1.41 | 0.97, 0.99 | 0.98, 0.94 |
| Latent, 140,000 cells | 0.04 | 0.05 | 0.04 | 0.05 | 0.06 | 0.06 |
| Graph `'symmetric'`, 140,000 cells | 0.29 | 0.29 | 0.47 | 0.49 | 0.26 | 0.25 |
| Graph `'rows'`, 140,000 cells | 0.44 | 0.40 | 0.84 | 0.85 | 0.43 | 0.43 |

| Counted in the working set at the peak (the same in every engine) | Shared | Port |
| --- | --- | --- |
| Latent | 118 MiB | 118 MiB |
| Graph `'symmetric'` | 175 MiB | 175 MiB |
| Graph `'rows'` | 70 MiB | 168 MiB |

Each array's SHA-256 was taken by the receiving worker and compared with
scipy's reading of the same store: all 66 fills equal. `graphShape` took 12
to 39 ms. Merging the rows from the triangle costs about 0.5 to 0.7 s of the
1.3 to 1.5 s (Node, off any file read): most of it is the random reads a
transpose makes. The peak is the counted figure, not a measured one (the
browser processes' resident memory moved between −347 and +714 MB with
caches and collection). No constant was set from these: the piece size is
the engine's own, and the yields use the edge layer's existing step.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Reading a result's rows run by run (no gap joined) | 35 to 40 times slower for the first cells of a priority order (Measurements) |
| A placed graph's `indices` and `data` built whole at first read | 330 to 430 MiB held beside a graph of 137 MiB; replaced by ranges |
| Each placed line ordered by a general sort | a line of a neighbor graph is short: an insertion sort up to 96 entries took the whole read from 5.4 s to 3.5 s |
| The streamed placed graph for a MuData modality's stored graph too | a modality's graph is compressed and in a remote file: gathering its lines by ranges in another order decodes each chunk many times (39.6 s against 5.0 s built whole, measured); it keeps its one pass in stored order |
| Sorting a row's earlier cells one at a time as they are met, in the row merge | no faster: the cost is the random reads into the triangle, not the sort |
| Two passes over the lines for `'rows'` on every cell | 2.1 to 2.25 s in Firefox against 1.2 s once the counts came from the row pointers |
| A scope named in two places (the reads telling the store, the mount keeping the cells) | they agreed, and one should call the other: a scope is named in one place, the reader's |
| The reader holding every scope it was told of while the dataset is open | a refused or stopped run left its scope (4 bytes a cell) for the whole opening, and the working set never returned to its start |
| Holding a scope for a run from its naming to its mount | the reader cannot tell which claim a scope is for, and a queued run may wait behind other mounts |
| A count of a computed column's categories kept beside the field list by the page | the reader's own descriptor says it for a stored and a computed column alike |

### Known limits and open items

- **Row neighbors of a placed graph come in another order than a stored
  twin's** (the same set, with the same weights): `getConnectivityRows` of a
  computed graph on other rows than its own lists a row's neighbors in the
  stored graph's order.
- **A result's place is named by the first 32 hex digits of its id**, in
  the reader's paths as in the store's: two ids that share them are one
  result by design.
- **`reason: 'evicted'`** is said only of a result the reader saw made
  while the dataset was open; one removed before that is `never`, as one
  that was never made here.
- **An opening's `obsKeys` include the mounted keys** once a mount is
  carried into it.
- **A MuData modality's stored `obsp` graph is still built whole** when a
  caller reads its matrix arrays (`modalities.js` `placedGraph`); its edges
  and rows never do. Two functions build one node shape: a single one
  needs ranges that follow the stored chunks.
- **A handler that cannot make the result** leaves the call refused with
  `COMPUTED_NOT_MADE`; what the person is told is the computed domain's.
- **A stored categorical of an `.h5ad` or `.h5mu` says no category count
  before it is read**, where a computed one and a Zarr store's do
  (Decisions).
- **`'rows'` over a port is assembled in the reader first** (8 bytes an
  entry), then sent; in shared memory it is written in place. No method
  reads a graph as `'rows'` yet: it is tested against scipy on
  `obsp['distances']`.
- **The check holds the triangle** while it runs: 4 bytes a stored entry
  (6 while lines in another order are placed), 114 MB at the 561,947-cell
  graph, about 1.2 GB at 125 million edges.
- **A computed graph asked for on its own scope** is read through its
  placed node and checked like any graph: correct, one check more than
  needed.
- **Not measured:** the reads above this size; a slow link (the store was
  on loopback); the mounted view's figures in a browser (they are Node's).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The refusal | `data/kept/not-made.js` | `mounted-elements-contract` |
| Nodes: placements, placed columns, rows and graphs, stand-ins, the roots | `data/anndata/views/mounted.js`, `views/placed-graph.js`, `views/view-nodes.js` (`groupWith`), `views/cell-subset.js` (`columnRows`, `obsmEntryRows`) | `mounted-elements-contract` (each fixture, each opening, held to a stored twin) |
| The reader's mount, a scope's life | `data/anndata/reader/mounted.js`, `data/anndata/reader.js` | `mounted-elements-contract`, `kept-catalog-bounds` (a mount of five results reads its own records), browser `compute-long-day.spec` |
| Worker, client, adapter | `data/anndata-reader-worker.js` (`mount`, `mounted`, `computedRefer`, the reads), `data/anndata-reader-client.js` (`setNotMadeHandler`), `data/base-anndata-adapter.js` (`applyMount`, `sharesReaderWith`, `mountedIds`) | `mounted-elements-contract`, `anndata-reader-worker-contract`, browser `mounted-elements.spec` |
| Layouts | `data/dimension-manager.js` (`rebind`) | `mounted-elements-contract`, browser `mounted-elements.spec` |
| A computation's reads | `data/anndata/reader/compute-reads.js`, `data/anndata/graph-lines.js` (`storedGraph`, `graphLinesOn`), `data/kept/handoff.js` | `compute-reads-contract`, `graph-csr-contract` (fixtures `tests/fixtures/graph-csr/`, against scipy) |
| The one check of a graph | `data/connectivity-edges.js` | `graph-csr-contract`; {doc}`24_decisions_graph_edges_at_scale` |
| A categorical's count before it is read | `data/base-anndata-adapter.js` (`getObsFields`) | `mounted-elements-contract` (a stored and a computed twin say the same before either is read), `categorical-integration-contract` |

(compute-record-actions)=
## The action layer's parts for a computing step

The rules of the action layer itself (stages, readings, staleness by part,
required actions, the groups of a chain) are recorded where the action layer
is: {doc}`33_decisions_actions_domains_and_history`, "Work that takes
minutes: required actions and prepared results", with their measurements and
limits, and {doc}`29_action_layer_domains_and_history` says how to use them.
This part is what Compute takes from them and why they exist.

### What it does now

A Compute action is an ordinary catalog action with `prepares: true`.

- **Its plan runs in order** with every other action and reads the cells,
  the inputs and the keys from one state. Its numeric work (`prepare`) then
  runs holding no part of the state, so the person keeps working, undoing
  and branching. The result lands as one step at the head as it is when the
  work ends.
- **What a method needs first** (neighbors before clusters) is other Compute
  actions (`requires`), each dispatched and recorded as a step of its own
  under one go-ahead. A chain's steps are one group of the history when they
  are consecutive on one branch and the person's; every required step says
  what it was for in its label (", for <the action that required it>").
- **The step records the inputs its plan read**, as they were then, and only
  those (`planned.reads`, a subset of the declared ones): a filter change
  during the work makes the result out of date from the start and names the
  step that changed it; clusters of every cell are not out of date when a
  filter moves.
- **Results are out of date one by one.** An owner may say which part of its
  value a step made and which it read (`partRead(of)`, `partMade(of)`,
  `part(value, which)`); the `computed` owner answers by result
  ({ref}`compute-record-domain`). A later unrelated result leaves earlier
  ones up to date; a replaced input makes its dependants out of date and
  names the step that replaced it; Undo makes them up to date again.
- **A step that names a stored array reads it.** One schema walk
  (`app/actions/param-names.js`) says what a step's parameters name: a field
  of the cells, an embedding, an analysis variable, a string annotated
  `x-array`. A replay maps those names to the arrays made on the other
  dataset (`namesMapped`); the history adds as an input any domain whose
  owner `holds` a named array (`arraysNamed`). A definition may also say
  what its step names beyond its parameters (`names(params, before)`: an
  analysis run names what its settings do).
- **A replay follows the keys it wrote.** An action names the arrays it
  made in its outcome (`arrays: [{slot, key}]`); a replay on another dataset
  pairs the two lists output by output and renames them for its later steps
  only.
- **An owner may `settle()`**, called once every domain of a restore is
  back: the `computed` owner drops there what the restored value does not
  name.
- **`idle()` does not wait for a computation**; `whenPrepared()` does.
- **A loaded history ends the work planned in the one it replaces**
  (`dispatcher.closePlanned`, a cancellation of kind `closed`), as closing
  the dataset does; an undo, a redo, a jump and a tracker switched end
  nothing.

### Decisions and why

The rows are in {doc}`33_decisions_actions_domains_and_history`. The ones a
reader of this page needs, in short (all 2026-11-15):

| Decision | Why | Rules out |
| --- | --- | --- |
| The plan is ordered, the work is not | A history move restores domain by domain; a scope read outside the order could be the cells of no state. The plan is milliseconds; the minutes hold nothing | Reading the inputs outside the order; holding the domains (and every Undo) through the work |
| Required steps stay when a later one fails | Each is a valid result a retry reuses and Undo takes back alone | A chain that leaves nothing behind when its last link fails |
| A chain is one group only when its steps are consecutive, on one branch and the person's | A group is consecutive steps and holds whole turns; the person may act in between | Groups that cut a turn or span branches |
| Staleness by part of a keyed domain | With every result in one `computed` value, comparing whole values would show only the latest Compute step as out of date, and any later result would read as a change of every earlier step's input. The step record, the history model and the session file are unchanged: the owner answers from the step's own facts | A second record of what a step read |
| A `prepares` action may declare a domain it also touches (`computed`, `mapping`, `filters`, `views`) | Such an input is compared with the value the step landed on and, from the value it left, with the head | A catalog rule that forbade what every method does |
| What a step's parameters name is read from the parameter schema, by the one walk a replay maps names with | No action is listed anywhere: a coloring, a filter, a view's embedding, `mapping.set`, a method's inputs and `compute.remove` are found by it, and so is an action added later | A list of actions that name an array |
| A replay's renamed arrays live in the mapping the replay applies while it runs, never in the mapping a tracker keeps | A pair holds only from the step that made the array; a kept list would be applied from the first step by the next replay, and would change the session's model in three repositories | `arrays` in the model's `Mapping` record |
| A loaded history ends the work planned in the one it replaces | A computation under way was planned on a state of a history that is gone; landing in the loaded one, it would be a step nobody asked for there, on inputs it never held, written into a saved state the load continues | Letting the result land in the loaded history flagged out of date |
| A step applied again in place (a deleted step's dependant) never computes and adds no required step | A delete's walk rewrites records in place: a step before the one it rewrites has no place in it; and a delete must not turn into minutes of work | A re-apply that adds steps or runs kernels while it walks the tree |

### Measurements that justify it

In {doc}`33_decisions_actions_domains_and_history`, "A prepared action
against an ordinary one" (Node 26.11.1, M1 Pro, 2026-11-15): the stages cost
what an ordinary dispatch does (0.104 ms against 0.105 ms median), an open
reading costs nothing measurable to the actions beside it (0.048 ms against
0.050 ms), and comparing by part costs a walk of 20,000 steps what comparing
whole did (15.5 ms against 15.2 ms).

### Tried and reverted

| What | Why it went |
| --- | --- |
| A progress callback into the dispatcher | It shows none and nothing would have read it: the work's owner reports progress where it is shown |
| Array pairs kept in the tracker's mapping | Wrong for steps before the one that made the array, and a model change in three repositories |
| One function of a value and a step for a part (`readPart(value, views)` widened) | A comparison kept by step would be wrong after a step's record is rewritten in place; "which part" first and "that part of a value" second is kept by two hashes and a small key |
| The cause of an out-of-date input as the first step that moved it away | For a result replaced and made again under its key it named a change that was undone; the cause is the step since which the input has not been what was read |

### Known limits and open items

- **A delete applies again every Compute step below a deleted step that
  changed a domain Compute may write** (by the action's declared `touches`).
  The work itself is found under its recipe, not computed again; a step
  whose recipe the delete changed is kept, flagged
  ({ref}`compute-record-run`).
- **Steps that set or open an analysis make no part** of the `analysis`
  value, so they are compared whole; a run's step is compared by the result
  it made ({ref}`compute-record-domain`).
- **The comparisons kept are never let go** while the dataset's history
  lives.
- **A reading is taken from what the history shows**: a change made outside
  an action and not yet kept is not in it.
- **Three kinds of history defect found only beyond the seeds the suite
  runs** (a 9,000-seed run of the property test, on the code before this
  work too) are not fixed: a step in a turn its tracker does not hold; a
  group cutting a turn after `group.create`; a gesture's first value held in
  the pool until the next prune. Three that the widened test brought
  inside the suite's 2,100 seeds were fixed with it (a branch delete that
  joins two lines; undoing "Set as main" after the old main was archived;
  a note on a squashed step), recorded in
  {doc}`33_decisions_actions_domains_and_history`.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| `prepares`, `requires`, `plan`, `prepare`, `closePlanned`, `whenPrepared` | `app/actions/catalog.js`, `app/actions/dispatcher.js` | `action-prepare-contract` (toy actions, `tests/helpers/prepared-actions.mjs`), `action-dispatch-stop-contract` |
| The reading, the step's recorded inputs, the chain's group | `app/history/history.js` | `action-prepare-contract`, `history-group-autosave-contract`, `history-v2-turns` |
| Staleness by part, the cause | `app/history/provenance.js`, `app/history/parts.js`, `app/actions/domains.js` (`partRead`, `partMade`, `part`, `holds`, `settle`) | `history-v2-stale`, the history's property test (`tests/history-tree-properties.mjs`: a toy keyed domain held against an independent reading) |
| What a step's parameters name | `app/actions/param-names.js`, `app/actions/schema.js` (`x-array`), `app/history/replay.js` | `computed-domain-contract` (a walk of the catalog over every action with an array-naming parameter), `analysis-options-schema-contract` |
| A delete's re-apply | `app/history/delete-restore.js`, `app/history/history.js` (`reapplyMs`) | `history-v2-restore`, `compute-run-contract` |

(compute-record-domain)=
## The `computed` domain and the page's side of a mount

### What it does now

The results of computations a dataset is shown with are one state domain,
`computed`, put back second (after the open cells, before the data mapping).
Its value is plain JSON (`app/compute/computed-value.js`):

```js
{ results: [{ id, method, asked: { type, v, params }, recipe,
              elements: [{ slot, key, modality, role, structure, digest, about }], summary }],
  inputs:  { [id]: { method, recipe } } }
```

A result is named by the hash of its recipe. It is listed with the elements
it still presents: another result made under one of its keys takes that key,
and a result left with none is listed no more. `inputs` keeps the recipe of
every result the listed ones were computed from that is listed no more, so
any of them can be made again. The value holds no array of values and
nothing a machine decides (where the bytes are, whether they are in this
browser), so two machines hold the same value, and the same hash, for the
same state.

`app/compute/computed-data.js` holds two sets: the state's (the value) and
what the reader presents. They differ only while a history move is under
way. A move **arrives** (one mount of both states' results: what the target
names is there before the data mapping, the views, the colorings and the
filters that name it are put back) and, once every other domain is back,
**settles** (a second mount, of the state's results alone). After every
mount the page follows the reader: the data mapping's choices, the layouts'
bindings, and the obs fields in every view's lists. A result this browser
does not hold is mounted and listed like any other; a read of its values is
answered in one place (`make(id)`, the reader client's not-made handler),
which has it made by the maker the run provides and mounts again, so no
caller of the reader knows a result can be missing.

What the page offers of it: `land(prepared, {show})` for any action that
touches `computed`, `remove(ids)` (which moves the data mapping and the
views off the arrays first), `statusOf(id)` (`{made, reason, bytes,
digests}`, with `stored: true` for a result the open file holds), `value()`,
`mounted()`, `subscribe(fn)`, and `provide({make, lands})`, the seam the run
fills.

`app/compute/refs.js` says which results this tab and each saved state refer
to, which is what keeps their bytes ({ref}`compute-record-store`).

### Decisions and why

All of 2026-11-15.

- **A move adds first and drops last.** The domains after `computed` name
  its arrays as the file's own, with no value of their own changed. Dropping
  at the restore would leave the data mapping naming an array that is gone
  until its own restore; adding at the settle would have it restore onto an
  array that is not there yet. A layout whose array is dropped is refused
  while it is enabled, a default or shown, and with this order that never
  has to happen.
- **Nothing that reads is awaited inside a mount.** Mounts take turns. The
  page's side of one is synchronous; what must be read because of it (a view
  showing an embedding another array replaced, the mapped graph) follows
  after the turn. A read that waits for a result to be made ends with a
  mount, so a mount that waited for a read could wait for itself.
- **A move, a restore and a landing never compute.** Only a read of values
  does, through the one handler. A state that names a result this browser
  does not hold is shown as it is, at once.
- **Made or not is the reader's word** (the snapshot's `made` and `reason`),
  not a catalog lookup by the owner.
- **What names a computed array follows `computed`.** The data mapping, the
  views, the coloring, the filters, the colors and the highlights are
  captured with it (`DERIVED_DOMAINS`) after an action, a restore and a
  settle. An array that leaves, or that another result replaces under its
  key, takes with it what was held of it, and that change is then part of
  the step that caused it. Without it every action that lands or removes a
  result would have to declare six more domains, and a restore that replaced
  a key would leave the history believing a filter was still there. (A
  `compute.<id>` action still declares its full `touches`: the dispatcher
  orders by what is declared.)
- **A replaced key is another field.** The old column's filter and colors
  go, and a highlight group made from one of its categories keeps its cells
  and its label and names the field no more. A view colored by the old
  column is colored by the new one: when a result lands, the landing reads
  the new column and colors the view again; in a history move the coloring's
  own domain, put back after `computed`, does (the move itself reads no
  column). Carrying a hidden category over by its label was weighed and
  dropped: cluster 3 of another run is not cluster 3.
- **A result that was made is the same array.** The reader reports a key as
  replaced whenever what reads it changes, also when a result that stood in
  gets its values. The page treats a key as replaced only when another
  result is under it or the same result holds other values than were
  presented or than the state names. Otherwise the very load that had the
  result made would be cancelled as superseded by it.
- **A file's own fields never move.** A computed column is listed after the
  file's and before a person's own in every view's list, whatever its kind,
  in the order its result was mounted, on a mount and after the cells are
  read again. A field load names its place in the list; moving the file's
  fields would end loads of them under way as superseded each time a result
  landed.
- **Staleness by part.** A step is compared by the result it made (by id,
  with the digests of the elements it presents) and by the results it was
  computed from and the keys it was mounted under, found through an index
  kept with the value object. A step that followed the data mapping says
  which of its roles it followed (its outcome's `followed`: "knn latent",
  words of `MAPPING_ROLES`) and is compared by those alone, so an embedding
  turned on later leaves it up to date.
- **The session fingerprint identifies the dataset, not the session.** Its
  cell order is taken over an embedding the file stores (the live view's
  when it is one, else the first enabled one that is), and a key the
  session's own computed elements carry is not asked of the dataset it is
  opened on. A recipe-only result has no values to digest when a session
  opens.
- **The computed data is a reader's, not an adapter's.** Reading the open
  dataset's cells again (a share of them, more of them, in place or as a new
  reading) gives it a new adapter over the reader it had. The state's set
  stays through it, and what the reader presents is what the reader kept.
  Another reader is another dataset and starts with nothing computed. Keyed
  on the adapter, a read in place emptied the state's set while the reader
  still presented every result: the column stayed a field, `compute.list`
  named nothing, and the `cells.open` step recorded the results as gone.
- **A result the open file holds is the file's.** A copy saved with its
  computed results records them in `uns['cellucid']['computed']` (each id
  with the keys written), which the reader reads at opening. A state that
  names one of those results on that file (a session restored onto the copy)
  is not mounted over the file's arrays: the elements the file holds are
  left out of the mount, the result counts as made (`statusOf` says
  `stored`), every reference by key reads the stored array, and when the
  state names the result no more the array stays, as any array of the file.
  The value is unchanged, so the session's hashes are the same on the copy
  as on the original. Weighed against mounting under another key (two
  columns of the same values, and every step that names the key would name
  the wrong one) and against dropping the result from the value on restore
  (the state would differ from the one saved).
- **A step that names a computed array reads it.** Whatever inputs its
  action declares, a step whose parameters name an array the `computed`
  value shown holds records `computed` as an input, and is compared by what
  is under that key: out of date once another result is under it, or none,
  naming the step that did it ({ref}`compute-record-actions`). A step that
  names only the file's arrays records nothing more than before.
- **An analysis on computed clusters reads them, set and run.** An
  analysis's field options are selects whose choices are made from the
  dataset when the form is drawn, so the kind alone never said what the
  string names. An option entry says it (`names: 'obs'`), its action
  parameter carries the annotation, and `analysis.<mode>.set` is found like
  any action. A run names no array in its own parameters: what it computes
  on was chosen by the steps before it. Its definition says where
  (`names(params, before)`), so the run's step is out of date once other
  clusters are under the key, or none, and not when another result lands.
  For the last to hold a run also says which roles of the data mapping it
  read (its outcome's `followed`), as a Compute run does: a layout that
  lands is turned on in the mapping, and a run that read the mapping whole
  was out of date from that step. Weighed against a new option kind for a
  field (the form, the validation and the docs table of every option would
  change for one word of schema) and against reading the run's inputs out of
  its result (the step must know before the result exists, and a run that
  fails has none).
- **An analysis result is the groups it ran on.** Its groups are in it
  under the names the column gave them when it ran, and no capture, save,
  drawing or restore reads the column again or asks the dataset for the
  field. The analyses are captured after every Compute landing, removal and
  move; a result that asked the live column for its groups threw there once
  the column was another one. The record is
  {doc}`37_decisions_analysis`.
- **A run of an analysis stays compared** (2026-11-16). The `analysis`
  owner says which part a step of `analysis.run` made (its analysis and
  where it ran: the panel, or a window by its number) and what that part is
  in any value: the keys of the result's payload its analysis declares as
  computed (markers `stats`, dot plot `summary`, composition `composition`,
  correlation `data` and `metadata`, differential and signature every key),
  with every shared value written out. So a run's step is still looked at
  after another analysis was opened, set or run and however its result is
  drawn, and is out of date once what it was computed on changes. The part
  cannot be the result's kind and provenance (provenance holds nothing of
  the column's content, so after "other clusters under the key, then Run
  again" the old run's step would stay out of date for good), nor the whole
  saved result (it holds how the result is drawn, so a display option would
  end the look at the run's step). A reference in an encoded result counts
  every value before it, so the part is taken with the references written
  out (`writeOutResultRefs`).
- **Quick and Detailed are found by the same rule** (2026-11-16). An
  analysis without options says what it follows (`follows` on its entry of
  `ANALYSIS_MODES`); the parameters of `analysis.quick.set` and
  `analysis.detailed.set` are built from it, and `analysis.open`,
  `analysis.pages.set` and `analysis.window.copy` name what such an analysis
  reads when it is opened. A Quick or Detailed step on a computed column is
  out of date once the column is replaced, and both follow `field:changed`,
  so a column computed again under the same name is shown at once.
- **A data change never rewrites what a person chose of the data**
  (2026-11-16). An analysis option that names a computed column keeps it
  when the result is replaced or removed; the form says the field is gone
  and only a run is refused. Before, restoring settings that named a column
  that had left was refused, so with Quick set to a computed column,
  `compute.remove`, one more Quick setting and then Undo failed, and every
  Undo after it. The record is {doc}`37_decisions_analysis`.
- **A view carried over a reading of other cells settles what it put back**
  (2026-11-15). `session/view-carry.js` gives the carried domains back
  owner by owner, `computed` among them, then calls `domains.settle` for
  them, as the history does after a move: the computed data presents the
  carried results alone and lets go of the carry's `heavy`. Without the
  settle it kept the ended `cells.open`'s heavy-work question and handed it
  to any result made later, and the reader went on presenting whatever
  stood beyond the carried set.
- **References.** The tab refers to every result any step of the open
  history names, so undo, redo and a restore from Recently deleted find the
  bytes. A saved state keeps what a person asked for wherever a step names
  it, and what was computed on the way (a neighbor graph) only where work
  goes on from: each branch's tip and the head. The rest is made again from
  its recipe when a move needs it.

### Measurements that justify it

2026-11-15; Node, the reader worker in process over a storage on disk, 120
cells, one element a result. They say what the page's side and the history
cost a result, not what a read of a million cells costs.

| A move between two states of | every result another | one result more or less |
| --- | --- | --- |
| 5 results | 2.5 ms (the two mounts 2.3 ms, the page's side 0.3 ms) | 0.6 ms |
| 50 results | 15 ms (14.4 ms, 0.6 ms) | 1.0 ms |
| 200 results | 54 ms (52 ms, 1.6 ms) | 2.5 ms |

The value is about 530 bytes of JSON a result (107 KB at 200).
`history.stale()` over 200 steps that each landed a result: 2.6 ms the first
time, 0.3 ms again, 0.6 ms after one more step. Landing one result into a
state of up to 200, with its step and the captures of the domains that
follow: 2.8 ms median, 4.7 ms for the last ten. No constant came out of
these.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Telling the dataset by its adapter | Right until the cells were read again (Decisions) |
| Listing the fields in the reader's order (every numeric column, then every categorical one) | A computed score moved every categorical field of the file, and each move ended a load under way as superseded |
| Waiting for field loads under way before listing the fields again (as a new latent space does) | A load that waits for a result to be made is waiting for the mount that waits for it |
| Recoloring a view from inside the mount when the column it showed was replaced | The same cycle. It follows after the turn, and in a restore the coloring's own domain puts it back |
| Holding the page to "replaced" as the reader says it | A result made on first need cancelled the read that needed it |
| Letting a computation under way land in a history loaded meanwhile | `computed` and `mapping` then differed from the loaded tree's head (Decisions; {ref}`compute-record-actions`) |

### Known limits and open items

- **A result the open file holds is taken on the file's word**
  (`uns['cellucid']['computed']`: the id and the keys). A file edited since,
  with the record kept and the column dropped, is not noticed; and a file
  that stores a key under another result's id, or under none, keeps its own
  array and refuses a computed one under that key (the state's `computed` is
  then not restored, and the load says so). Checking digests at opening
  would read every such array.
- **Steps that set or open an analysis make no part**, so they are compared
  whole.
- **A run in a window is compared by the window's number**; closing an
  earlier window ends the look.
- **A list of records with an item met before the list** is stored item by
  item in an encoded result, so its part reads differently.
- **Before a choice Quick shows the first two fields of each kind**; no step
  names those.
- **Options that name a page still reset inside the page change's step**
  (an analysis's cells set to a page, Differential expression's Group A and
  Group B).
- **The analysis panel's "Stale · Run" chip does not say that other
  clusters were computed under a result's key**: a result's provenance holds
  nothing of the column's content. The history does (the run's step).
- **Gene signature colors its category groups from the field as it is now**,
  by name.
- A saved state's holder is told once the state is listed among this
  browser's saved states; a holder of a state removed by another tab's page
  is dropped by that page.
- `var`, `varm` and `uns` elements are mounted and carried by the value;
  the page's side follows them only through the data mapping's choices.
- **The one order of fields is held by a contract with a computed numeric
  column**; no method writes one yet, and the reader lists categorical
  columns last, so a browser cannot show a difference.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The value | `app/compute/computed-value.js` | `computed-domain-contract` |
| The page's computed data | `app/compute/computed-data.js` | `computed-domain-contract` (a move, a re-read, a load over a real computation, a result the file holds), browser `computed-domain.spec` (on `compute.neighbors`, `compute.leiden`, `compute.umap`, `compute.remove`) |
| The owner; the mapping by roles | `app/state/domains/computed.js`, `app/state/domains/mapping.js` (`MAPPING_ROLES`, `partRead`, `part`), `app/actions/domains.js` (`DERIVED_DOMAINS`) | `computed-domain-contract`, browser `state-domains-roundtrip.spec` |
| Fields entering and leaving the lists | `app/state/managers/field/dataset-fields.js` (`adoptObsFields`) | `computed-domain-contract`, browser `compute-first-class.spec` |
| References | `app/compute/refs.js`, `app/history/dataset-history.js`, `app/history/autosave.js` | `computed-domain-contract`, browser `compute-long-day.spec` |
| The session fingerprint | `app/session/session-context.js` (`verifySessionFingerprint`) | `computed-travel-contract`, browser `computed-session.spec` |
| An analysis's option that names a column; a run's `names` and `followed` | `app/analysis/options/option-schema.js`, `*-options.js`, `app/actions/definitions/analysis.js`, `app/analysis/actions.js` | `analysis-options-schema-contract`, `computed-domain-contract` |
| An analysis result is the groups it ran on | `app/analysis/shared/analysis-result-session.js`, `app/analysis/genes-panel/genes-panel-controller.js` (`markerGroupId`) | `analysis-session-results-contract`, browser `compute-first-class.spec` (`markers-kept`, `composition-kept`) |
| The analyses' part of a run; what Quick and Detailed follow; settings kept over a data change | `app/state/domains/analysis.js` (`analysisPartMade`, `analysisPart`), `app/analysis/options/analysis-modes.js` (`follows`, `computed`), `app/analysis/shared/analysis-result-codec.js` (`writeOutResultRefs`), `app/analysis/ui/base-analysis-ui.js`, `app/analysis/ui/analysis-ui-manager.js` (`_dropUnselectablePages`) | `analysis-session-options-roundtrip`, `analysis-session-results-contract`, `computed-domain-contract`, `analysis-options-schema-contract`; browser `compute-first-class.spec`, `actions-settings-layout-analysis.spec` |
| A carried view settles what it put back | `app/session/view-carry.js` | `computed-domain-contract` |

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
data), the landings of computations apart (`undisturbed`). A gesture that is
a step only once it settles (a camera drag) is ended and recorded at the end
of `prepare`, as the history does before a move. A selection gesture under
way (a lasso being drawn, a proximity or KNN drag, an annotation drag,
between its press and its release) is someone doing something else: the
viewer is asked (`viewer.isSelectionGestureActive()`, a read), the gesture
is not ended, and the result is held back. Held back, the result lands
as with the option off; its step says `shown: false`; the run's notification
offers Show (the row's own `showActions`) and stays until used, closed or
another dataset is opened. A step applied again in its place, or replayed in
the history that holds it, shows what its record says. A result whose values are not in this
browser is listed and mapped like any other but never shown at landing:
showing reads its values, which would compute. `showActions` gives the
existing action that shows each element later (`view.embedding.set`,
`color.by`, `mapping.set`), so showing a result later is a step like any
other.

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
is made of the same plan the run follows: the engine prices the chain of the
run's programs ({ref}`compute-record-engine`), and what a method's reads and
storing take is added from what its earlier runs on this page took a cell.
It answers `{ms, peakBytes, downloadBytes, workers, transport, estimated,
cells, steps: [{method, title, ms, why, reuse}], limit, smaller, words}`. A
method whose result is here already (shown made, or kept in this browser
though not mounted) costs nothing and says `reuse`. A run that may not
finish here is priced all the same, with why (`limit`) and the number of
cells it would fit at (`smaller`).

**What ends a run** is one sentence. A worker that ended, a read superseded
because the cells were read again, a store that refused: each is a refusal
of the action that says what happened and to run it again, with no step, the
write taken back and the chain closed; the steps a run already landed stay.
The run's own Stop and its dataset closing are cancellations.

The other actions: `compute.list` (the mounted results as rows, each by its
name `slot/key` with its state: `ready`, `not-made`, `out-of-date`,
`values-changed`, `input-changed`), `compute.result`, `compute.remove`
(refused naming the results computed from it unless they go too),
`compute.price`, `compute.cancel`.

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
| 2026-11-15 | The latent space a graph was made from is read from the graph's own recipe, else from the neighbors record the file stores beside it (`use_rep`, `n_pcs`), else `X_pca`, else as a latent left to automatic | UMAP starts from the principal components of the space its graph was made in | Starting a layout from another space than its graph's |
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
| 2026-11-16 | A landing or a follow that colors the view draws the view's surfaces (the legend, the Color by menu) before the run's action ends (`computed-data.js` `refreshView`, the UI handle's `refreshActiveView`) | `state.setActiveField` tells no control: the legend was drawn for the new clusters only by the next frame's visibility refresh, the Color by menu never, and a reader at the action's end raced that frame (`compute-rows.spec.mjs`, isolated Chromium, 12 failures in 12 under load) | A coloring the controls learn of at the next frame |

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

**Seconds a step, the fourth series** (2026-11-15, the page served from this
machine's sources):

| | neighbors | UMAP 2D | Leiden | UMAP again (workers) | load before → after |
| --- | --- | --- | --- | --- | --- |
| Chromium, shared | 5.3 [6] | 30.2 [55] | 8.1 [20] | 31.0 (8) | 14 → 14 |
| Firefox, shared | 6.1 [8] | 44.5 [65] | 7.4 [13] | 51.0 (6, an estimate) | 30 → 13 |
| WebKit, shared | 4.4 [6] | 26.4 [40] | 9.3 [12] | 37.6 (5, an estimate) | 5 → 9 |
| Chromium, handed | **11.9 [8]** | 54.7 [85] | 8.7 [20] | 57.6 (8) | 33 → 27 |
| the same, a second run | **10.3 [8]** | 61.7 [85] | 8.8 [20] | 60.8 (8) | 35 → 44 |
| Firefox, handed | 8.5 [14] | 68.1 [110] | 8.7 [13] | 63.3 (8) | 17 → 13 |
| WebKit, handed | 6.6 [14] | 41.0 [60] | 9.7 [12] | 46.9 (8) | 14 → 37 |

After the rates were restated (Chromium only): shared 5.8 / 32.1 / 9.6 s and
33.3 s for the second UMAP on 8 workers (load 16 → 27); handed
**8.9 [8]** / 57.6 / 9.6 s and 58.7 s (load 25 → 16).

**Seconds a step, the third series**:

| | neighbors | UMAP 2D | Leiden | UMAP again (workers) | load before → after |
| --- | --- | --- | --- | --- | --- |
| Chromium, shared | 5.6 [6] | 32.2 [55] | 9.1 [20] | 35.7 (8) | 25 → 37 |
| Firefox, shared | 6.4 [8] | 51.8 [65] | 7.8 [13] | 51.1 (8) | 27 → 30 |
| WebKit, shared | 4.8 [6] | 30.3 [40] | 10.2 [12] | 34.3 (7, an estimate) | 34 → 28 |
| Chromium, handed | **8.2 [8]** | 60.1 [85] | 8.2 [20] | 56.2 (8) | 53 → 45 |
| Firefox, handed | 9.4 [14] | 77.6 [110] | 10.2 [13] | 96.4 (8) | 14 → 69 |
| WebKit, handed | 7.2 [14] | 47.3 [60] | 9.4 [12] | 52.7 (5, an estimate) | 42 → 27 |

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
| Chromium, handed, neighbors (latest series) | 11.9 s, 8 | 33 → 27 |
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
| Shared, first series | 2.43 | 2.56 | 2.69 |
| Shared, second series | 2.15 | 2.05 | 2.50 |
| Shared, third series | 1.68 | 2.22 | 2.13 |
| Shared, fourth series | 2.05 | 2.17 | 2.50 |
| Shared, latest series | 1.53 | 2.25 | 2.47 (2.74 in the second run) |
| Handed, first series | 4.17 | 4.78 | 3.08 |
| Handed, second series | 3.71 | 4.12 | 3.40 |
| Handed, third series | 3.26 | 3.91 | 3.67 |
| Handed, fourth series | 3.81 (3.32 in the other run) | 4.09 | 4.38 |
| Handed, latest series | 4.03 | 4.00 | 3.18 (4.71 in the second run) |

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

### Tried and reverted

| What | Why it went |
| --- | --- |
| The claim in the plan | It held the writing lock across the queue, and needed a page-side table of writes under way to keep two runs of one recipe from waiting on each other |
| A price of reads and storing by the byte | It needs each output's size before the run; what a method's run took a cell beside its programs is measured instead |
| A separate queue event for a step | `progress` carries the step and the phase |
| A step applied again in place with a changed recipe mounted as not made | A result never computed has nothing to mount: no categories, no width, no digests. It is refused and the step kept, flagged |
| A price that named its scope to the reader | Every change of a form left a scope behind |
| `compute.remove` and `compute.result` naming a result with no annotation | A replay on another dataset did not follow the name to the key written there; the string is annotated `x-array: 'slot/key'` |

### Known limits and open items

- **The first price of a method on a machine that has not run it** comes
  from the programs' stated rates, which are of one machine (above): on
  another it is off by that machine's speed, and on one worker a layout is
  priced up to twice over ({ref}`compute-record-numerics`). From the first
  run on, the machine's own rates price it.
- **Show when done sees only what the history records**: while recording is
  paused, or a domain's recording is off, nothing holds a result back.
- **A camera glide is stopped** when a run asked with Show when done ends
  its work (the gesture is settled before the landing is judged).
- **A replay of steps from another history shows a step that was held back
  when it was recorded**: the replay finds no record here and shows what the
  step asked.
- **`downloadBytes` counts the arrays a run is handed as stored**, also when
  the browser already holds them.
- **The price holds no part for what the reader holds while it hands a
  latent space over, nor for the store's write buffers.**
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
| What a run reads and writes | `app/compute/resolve.js`, `app/compute/candidates.js` | `compute-run-contract` |
| The stages, a result made again | `app/compute/run.js` | `compute-run-contract` (real kernels on real threads, the store on disk, a real history; `tests/helpers/compute-page.mjs`) |
| The queue | `app/compute/queue.js`, `app/jobs/cancellable-job.js` | `compute-run-contract`, `cancellable-job-contract` (a card that ends with a button), browser `compute-rows.spec` |
| The price | `app/compute/price.js` | `compute-run-contract`, `compute-methods-contract` (a share never above a larger share), browser `compute-scale.spec` |
| The landing, the rows | `app/compute/landing.js`, `app/compute/results.js` | `compute-run-contract` (Show when done on a real history: nothing between, a person's step, an agent's step, another view in focus, a gesture ended by a settler, a theme change, undo then redo, a second run queued, an agent's call, a run's own chain, a replay elsewhere and in the same history, a delete's re-apply), browser `compute-first-class.spec`, `compute-rows.spec` (a result held back, its card and its row's Show) |
| The budgets, one result, memory | | browser `compute-scale.spec` (records in `test-results/compute-scale/`), `compute-long-day.spec` |

(compute-record-rows)=
## The Compute rows and the Computed list

### What it does now

**One registry draws the Analysis accordion's rows**
(`app/analysis/options/analysis-rows.js` `analysisRows({families,
computedTip})`, made from `ANALYSIS_MODES`): the analyses' rows, then a
Compute section with one row a method family that has a method, then
**Computed**. The sections are built once (`app/compute/rows.js`
`ACCORDION_SECTIONS`) for the page and for `analysis.open`, whose
enumeration is the rows' names (parameters version 2). A row that is not an
analysis is drawn by a renderer its owner registers with the accordion
(`comparisonModule.registerRowRenderer(rowId, {mount, shown, unmount})`;
`app/compute/ui/install.js`); it is the open row of the `analysis` domain
like any other, recorded and restored with it. Two families have a method
today: Neighbors and embeddings (neighbors, UMAP) and Clustering (Leiden).

- **A family row** (`ui/family-row.js`) is written once and filled from the
  registry: a Method select (hidden for a family of one), the method's
  options through `renderOptionsForm`, one status line with its (i), Run,
  and Cancel beside Run while a run of the family is under way. The form is
  a draft; Run dispatches `compute.<id>` with every option. A method's
  further options stand open under "More options".
- **The status line** is one line that never wraps, at any sidebar width,
  because it holds only words of a known length (`priceLine`): what is made
  first ("Needs neighbors"), or the cells, and the time; "Cannot run as set"
  for a form Run would refuse; "May not fit in this browser" for a limit;
  "<Method> failed" after a failure; while a run is under way its title,
  percent and time left, or "Queued, 2nd · <method>".
- **The line's (i)** is the tip `compute-status` of the method registry
  with two parts the row keeps current under its title: the sentence (a
  refusal's, a failure's, a limit's with the number of cells that would
  fit), and a table of the steps (as priced: what is made first, what is
  found computed already, each one's time, the cells, the memory, what is
  read from the file, the workers; while a run is under way: each step and
  which one is running).
- **What is read out.** The line is a polite live region. While a run is
  under way it holds two parts: what a person sees (the percent, moving
  several times a second; `aria-hidden`) and what is read out (the run's
  title, its step, each quarter of its way). A run is announced a few times,
  never at every change.
- **Computed** (`ui/computed-list.js`) lists the runs under way (an ordered
  list, each with its Cancel; not a live region) and one row a result: its
  name on a line of its own, its method under it with its state in words
  beside it. A row opens its buttons on one line (quiet buttons: the
  actions `compute.showActions` gives, Run again or Make, Remove) and its
  details (what it was computed from, its numbers, the scanpy line, the
  differences from scanpy). A value longer than 16 characters stands on a
  line of its own under its label (`LONG_VALUE`), so a number or a name is
  never broken in the middle at the narrowest sidebar. The header counts the
  results (`ComparisonModule.setRowCount`).
- **A pushed array** (a notebook's embedding or graph) has details of its
  own: its kind, its dimensions, who pushed it (the author of the step that
  added it, as the State panel names one) and where it is written. It has no
  Run again and no scanpy line.
- **The list and the rows follow the history** (`history.subscribe`): a
  step or a move changes what is out of date and what a run would read.
- **The keyboard keeps its place**: when Cancel leaves it is on Run; when a
  result is removed it is on the result that took its place, the last one,
  or the Computed row's header.
- **The arrays a method can read and the automatic choice** are said once
  (`app/compute/candidates.js`) for the form's selects and for the run's
  resolver.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | Compute is rows of the Analysis accordion: one a family, and one listing what was computed | Organised and reachable, not bloated, never blocking: compact, one short status line per control, the detail behind an (i) or a click-to-open table, nothing that wraps or truncates | A panel of its own; a dialog a method |
| 2026-11-15 | One list of the analyses makes the accordion's rows, the UI registrations and what `analysis.open` names | Before, the rows were written in three places and a spec held a fourth; the registrations carried page counts, icons and tooltips nothing read (and the counts disagreed with each analysis's own requirements). Nothing a person sees changed: pictures before and after are byte-identical | A list of rows in `main.js` beside the action's enumeration |
| 2026-11-15 | A row that is not an analysis is drawn by a renderer its owner registers | The accordion imports nothing of Compute; a later owner of a row needs no change to it | Compute's rows written into the analyses' module |
| 2026-11-15 | The family rows and Computed are rows of the one accordion, one open at a time, recorded through `analysis.open` / `analysis.close` | A row that opens is a step like any other row's | A second accordion with a state of its own |
| 2026-11-15 | The count in "Computed (n)" is set from outside the row's renderer | A renderer exists only once its row was opened; the header must count while it is closed | A count the row draws for itself |
| 2026-11-15 | The further options of a method stand open under "More options" (a `flat` group) | A schema whose every further option is one group needs no second thing to open | A disclosure inside a disclosure (the first walk needed two clicks to reach "Neighbor graph") |
| 2026-11-15 | The status line holds no array key and no sentence | A key is as long as its author made it and a sentence is longer than the narrowest sidebar: either would wrap or be cut. What a run reads is in the form above the line and in the steps behind its (i) | The price's one-line words in the row (they stay the line of the notification and of an agent's estimate); a refusal that wraps |
| 2026-11-15 | A refusal, a failure and a limit are a short line with the sentence behind the (i), on Run's title and on the line's title | One short status line per control, the detail behind an (i) | A sentence under the form |
| 2026-11-15 | Cancel stands beside Run, not in the status row | The line, its (i) and a Cancel do not fit 280 pixels together | A line that is cut off while a run is under way |
| 2026-11-15 | A run is read out at its start, its steps and each quarter of its way | A live region that changes five times a second is read out five times a second | `role="status"` on the moving percent |
| 2026-11-15 | A result's row is its name, its method and its state; its cells are in its details | "Leiden clusters · 561,947 cells" beside "out of date" is wider than the narrowest sidebar; a method's title and a state always fit | A second line that wraps on a large dataset; a third line a result |
| 2026-11-15 | A result's buttons are quiet buttons at the row's text size, on one line, Remove at the far end | Three pills wrapped onto a second row; quiet buttons are what a list row's actions are elsewhere (a note's Edit and Remove) | An overflow menu for three actions |
| 2026-11-15 | A result not made yet offers Make in place of Run again | Make computes the values of that result and records nothing; Run again would record a step for the same values; four buttons do not fit | Two buttons that compute the same thing |
| 2026-11-15 | A button of the list dispatches as every control does | A refusal is said once, where the app says refusals | A status line of the list's own |
| 2026-11-15 | Remove asks only when other results were computed from the one removed | Otherwise it removes at once and Undo brings it back | A question before every removal |
| 2026-11-15 | A pushed array's details are not its recipe's rows | A digest is not a person's detail; what it is, how large and who handed it over are. The digests are for the store and for an agent (`compute.result`) | The record's text in the sidebar |
| 2026-11-15 | The control walk (the test that operates every control) operates a draft's control back itself, and knows a chain | A form that is a draft keeps its choice through the history's moves, so a method's Run was never reached; and "one Run computes the missing steps, each as its own history step" is two steps by design: several new steps pass when they follow one another, share one group and as many undos put every domain back | A control listed as unreached; "exactly one step a control" judged against a run that computed its neighbors first |
| 2026-11-15 | The first-class matrix has a fixture of its own (`compute-first-class.h5ad`: the full data-mapping fixture with a stored `uns` record) | The matrix needs a stored twin of every structure, and the full fixture is read by many other tests | Changing a fixture other contracts hold bytes of |

### Measurements that justify it

**The rows' states** are walked by `compute-rows.spec` on a 300-cell file
and held, at the sidebar's narrowest (280 px) and widest (560 px) widths, in
three engines, to: no one-line part wider than its box or on two lines, no
row of controls on two rows or running out of its row, nothing outside the
sidebar (`tests/browser/helpers/walk.mjs` `lookAt`, the one walk helper of
the browser specs, which takes its pictures before it asserts, so a state
that breaks the rule leaves its picture). The family row's
states: priced, "Needs neighbors", refused, running with percent, queued,
cancelled, failed; the Computed list's: empty, ready, queue, out of date,
input changed, not made, pushed, details; a result held back by Show when
done (its row with Show first, and the card, whose Show is pressed from the
keyboard and described by the card's words), and a lasso drawn and not let
go while a result asked with Show lands (the gesture stays under way, the
view and the mapped graph are unchanged, Show is offered). With
`CELLUCID_WALK_DIR` set the walk saves a picture of each state at both
widths in the light and the dark theme; the late interface was looked at in
about 75 such pictures in three engines, on 2026-11-16. The line is read out 5 times for 101 shares of a run in the
contract, and at most 12 times in the browser.

**The first-class matrix** (`compute-first-class.spec`, three engines)
holds, for each structure a method writes, that the same actions answer the
same way for a stored twin and the computed element:

| Structure | Walked |
| --- | --- |
| `obs.labels` | listed, counted, color, filter, rename, summary, undo and redo, Marker genes and Composition kept across other clusters under the key, a re-read of the cells, a session, a saved AnnData |
| `obsm.embedding` | enabled, shown, undo and redo, a figure, a re-read, a session, a saved AnnData |
| `obsp.connectivities` | mapped, read by a method, edges drawn, a re-read, a session, a saved AnnData |
| `obsp.distances` | mapping it is refused for both twins alike; a session, a saved AnnData |
| `uns.record` | read as a neighbors record against the stored one; listed by its result; a re-read; a saved AnnData |

It compares answers in forms that do not depend on values (a stored
clustering and a computed one hold other clusters); the reader's contract
holds values against stored twins.

**The control walk** of Compute's rows alone: 117 controls, 90 change
nothing, 19 make a step, 5 links are left out, 3 are unreached (the three
Cancel buttons, each of which exists only while a run is under way; the
rows' spec presses them by pointer and from the keyboard).

**An agent's walk**: one test runs the tools `compute_price`,
`compute_leiden` with nothing mapped, `compute_list`, `compute_result`,
`field_categories`, `view_picture` before and after, and `compute_remove`
(refused naming the dependant, then removed with it), in three engines.

**While a layout of the 561,947-cell dataset runs**
(`compute-never-blocking.spec`): with a UMAP of every cell under way (900
epochs on 8 workers) the walk opens another row, colors the view by another
field, takes that back, queues Leiden behind the layout and cancels it.
Every one answers while the layout runs and the row's line keeps moving; the
layout lands without changing what the view shows (Show when done off), and
Leiden with Show when done on colors the view. The spec draws on the
machine's GPU and opens the app as a deployed site, as a person's browser
gets it, and holds each of those actions to a longest frame of 100 ms and
the frame rule to its count. On the code as it is, an action during the run
costs what it costs at rest in every engine: on the deployed page 17 ms in
Chromium, 17 to 18 ms in Firefox, 18 to 49 ms in WebKit (Undo the longest),
with the run to its landing at 17, 67 and 42 ms; the tables, and the same
walk on the page's sources, are in {ref}`compute-record-frames`.

The first walk ran in Chromium as the suite launches it (shared memory, load
14 to 18, the layout under way for 94 s, the row's line taking 123 to 126
values) and reported the page's longest frame by what was being done, in two
runs (ms):

| | first run | second run | with nothing running (second run) |
| --- | --- | --- | --- |
| the run alone | 33 | 300 | |
| opening another row | 317 | 300 | |
| coloring by a field | 1,700 | 17 | 17 |
| Undo | 2,233 | 2,550 | 300 |
| queueing a second method | 1,483 | 33 | |
| cancelling the waiting one | 17 | 2,067 | |
| the run to its landing | 1,333 | 2,283 | |

None of these was the product's. They are frames of a page whose WebGL is
drawn on the CPU: the suite launches Chromium without the machine's GPU, and
a frame of every cell of this dataset holds the page's thread 265 to 288 ms
there with nothing running. Undo is the one that repeats (about eight times
its own cost while the layout holds every core). The others are the
coloring's and the Undo's frames counted under the next thing done (the walk
changed its label when an action answered, before the frame the action asked
for was drawn) and the walk's own looks (a resized sidebar's last frames; a
retrying assertion's script in the page). The spec was rewritten for each of
the three ({ref}`compute-record-frames`,
{doc}`38_decisions_testing_and_hosted_runners`).

### Tried and reverted

| What | Why it went |
| --- | --- |
| An "Advanced" disclosure inside "More options" | Two clicks to reach an option |
| A refusal as a sentence in the status line | It wrapped onto three lines at 280 px |
| Cancel in the status row | With the (i) the row was wider than the narrowest sidebar |
| Method, cells and state on a result's second line | Wider than the narrowest sidebar from about 100,000 cells with any state but "ready" |
| Name and state on one line of a result's row | WebKit cut a long key off there |
| A neighbors result named by its first output (`obsp/…distances`) | A person thinks of it as the neighbor graph: a result is named by the element that lands |
| Following the history with `history.on(event, …)` | The history has `subscribe`; the list never heard a step, so a result that went out of date said "ready" until something else redrew it |
| Comparing the stored and the computed twin by value in the browser | A stored clustering and a computed one hold other clusters |
| The walk remembering the option a select chose, to reach a draft's Run | Five more controls became unreached; the walk operates a draft's control back itself |

### Known limits and open items

- **`compute-never-blocking.spec` needs a machine with a GPU** (it refuses
  a software renderer) and the 561,947-cell dataset beside the checkout, so
  no hosted runner runs it; it runs at the end of a larger change with
  nothing else heavy beside it.
- **The state "values changed"** (a result made again by other code holds
  other values than its step recorded) is drawn by the same row as every
  other state and is held by the domain's contract; it is not reached in a
  browser walk.
- **A stored column of an `.h5ad` says no category count before it is
  read**, where a computed clustering does ({ref}`compute-record-mounted`);
  the matrix compares the twins' counts once both are read.
- **The control walk walks Compute's rows when its Analysis part is walked
  whole**; alone they are walked with `CELLUCID_CONTROL_WALK_KEYS`. The
  rule that puts a draft's control back and the chain's judgement apply to
  every part of the walk; the other parts were not run again after them by
  the change that added them.
- **The Show walk failed once in six runs in WebKit** (load 39): a click
  pressed on the Computed row's header right after Run was released on
  another element, because the Analysis panel had grown from 542 to 559 px
  in between. In Chromium the Clustering row changes by 0.3 px around a run
  (its status line arriving); what grows 17 px was not found. Three reruns
  passed.
- **The status line's words are not held by a test** (no test pins prose);
  its states and that it stays one line are.
- **`analytics/tracker.js` and `analytics/schema.js` still list the
  analyses by hand**: an allowlist by design.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The accordion's rows, the renderer seam | `app/analysis/options/analysis-modes.js`, `analysis-rows.js`, `app/analysis/ui/analysis-types/factories.js`, `app/analysis/comparison-module.js` (`registerRowRenderer`, `setRowCount`), `app/analysis/actions.js` | `analysis-single-type-registry-contract`, `analysis-session-results-contract`, browser `analysis-accordion-rows.spec` |
| Compute's sections and what draws them | `app/compute/rows.js`, `app/compute/ui/install.js`, `family-row.js`, `computed-list.js`, `app/compute/candidates.js`; `assets/css/components/_analysis.css` | browser `compute-rows.spec`, `ui-reachability.spec` |
| The form's controls for `cells`, `latent`, `graph` | `app/analysis/options/render-options-form.js`, `option-schema.js` | `analysis-options-schema-contract`, browser `compute-rows.spec` |
| Tips | `app/compute/methods/index.js` (`methodTips`), `app/ui/components/info-tips.js` | `info-tips-contract`, `compute-methods-contract` |
| First class | `tests/browser/helpers/compute-first-class.mjs` (`FIRST_CLASS_MATRIX`) | browser `compute-first-class.spec`; `compute-methods-contract` (a row for each structure) |
| While a run is under way | | browser `compute-never-blocking.spec`; the control walk (`tests/browser/helpers/control-walk.mjs`) |

(compute-record-pool)=
## The history's arrays in storage, and the pushes

### What it does now

**The history's arrays are kept by digest, in memory or in the browser's
storage.** The history's value pool (`app/history/value-pool.js`) keeps
every typed array once, by digest, apart from the values and the step
parameters that name it. What shown state uses (what is shown, the head's
values, a paused draft, work under way, whatever is loaded for a move or a
writer) stays in page memory and is counted in the working set. Of the rest
the pool keeps the share `history` (1/32 of what the working set leaves) and
moves the least recently used to the saved states' own store of arrays in
IndexedDB (`cellucid-history`, `arrays`, with a record of `held` a pool and
an array). An array is dropped from memory only after the transaction that
wrote it has committed. A value with an array out is kept as its shape (each
array named `{"$array": digest}`); comparisons read shapes, a move loads
first. This is needed whether or not anything is computed, and it is what
lets a pushed array's history cost storage, not memory. The record of the
pool itself is in {doc}`27_decisions_memory_model` (the share, its
measurements) and {doc}`33_decisions_actions_domains_and_history`.

**A pushed embedding or graph is a computed result.** `embedding.push` and
`graph.push` (beside `field.push` for a column) take the arrays in their
parameters, as a binary frame of the viewer channel carries them or as plain
lists; Python's `viewer.push_embedding()` / `viewer.push_graph()` and R's
`cellucid_push_embedding()` / `cellucid_push_graph()` dispatch them. Each
push is a result of the method `pushed` (`app/compute/methods/index.js`
`PUSHED_METHOD`): its recipe names the digests of the arrays, its key and
the cells its rows are of; its values are stored on its cells' rows in the
dataset's computed store and it lands through `computedData.land`
(`app/compute/pushes.js`). From there it is listed, mapped, shown, saved and
applied by the code that does so for any computed array. The step's
parameters hold the arrays (the pool keeps them); the store's copy is the
first to go under pressure and is made again from the step (`pushes.make`).
The same arrays pushed again are the same result and make no step.

### Decisions and why

All of 2026-11-15.

| Decision | Why | Rules out |
| --- | --- | --- |
| The history's arrays out of memory live in the autosave's `arrays` store in IndexedDB, one array a transaction, kept alive by a Web Lock of a living page | The autosave writes every array there already, so there is no second copy and usually no second write; the array and its holder commit in one transaction, which is what "dropped only after its write is confirmed" needs; a restore reads arrays whole anyway. The origin-private file system measured faster and would have been a second copy and a third store | A third place for arrays; a drop before a commit |
| A push keeps its arrays in the step's parameters and stores a copy in the computed store | One rule serves a pushed column, embedding and graph; the dispatcher records what was dispatched, with no handler that rewrites a record; the history's storage bounds the memory | A third place for pushed arrays; a step that holds only an id whose values can be evicted for good |
| `pushed` is a result's method beside `METHODS`, never in it | Everything derived from `METHODS` (an action, a row, tips, a kept kind, the reference) would be wrong for it; a reader of a result's method asks only its id, title, outputs and recipe labels (`resultMethodOf`) | A kernel-less entry every derivation has to skip |
| A pushed result is made again from the step that pushed it, found by its outcome's `result` | The parameters may be a plain list (an agent's call) with no array in the pool; one path serves both; the recipe's digests still make the same arrays the same result | A lookup by digest that works for typed arrays only |
| A graph is pushed in compressed rows with neighbors as original positions, and passes the one check of a stored graph | "Original position" is how the protocol names a cell; a graph the viewer could not draw or compute from is refused where it enters, in the check's own words | A second check; a graph in scope rows the notebook would have to know |
| A key the file stores, and a key a computation wrote, are refused; a pushed key is replaced | The file is never overwritten; replacing a computed result by a push would silently detach the steps that computed it | A push that changes what `leiden` or `X_umap` means |
| Embeddings of 2 or 3 dimensions only | `STRUCTURES` has no latent structure yet; a pushed latent space comes with the structure a method that writes one adds | A push no structure describes |
| Not a `prepares` action | Storing is milliseconds a megabyte: nothing to run beside the person | A queue entry for a copy |

### Measurements that justify it

- **A history array to storage and back**, in three engines:
  {doc}`27_decisions_memory_model`, "Measurements" (16 columns of 1 million
  cells, 61 MB: written in 114 / 296 / 1,362 ms and read back, checked, in
  77 / 277 / 86 ms in Chromium / Firefox / WebKit, with 0 MB of the arrays
  left in page memory).
- **The tools.** `embedding_push` is 1,228 characters and `graph_push`
  1,611 ({ref}`compute-record-methods`).
- **The push walk** (`compute-pushes.spec`, 300 cells): both pushes, the
  mapping, the view, the edges and the undo in 3.5 s of Chromium.

### Tried and reverted

| What | Why it went |
| --- | --- |
| A trim in the microtask after a value was put | It moved a value out before the history had named it as shown; trims run in a task of their own |
| Classifying the pushes with the summary reads of the data guard | A stepful action is classified with the changes that declare a result |

### Known limits and open items

- **A pushed result no step of the open history names any more** (the
  history cleared) cannot be made again here; it is pushed again from the
  notebook. A session file carries a pushed result's values whenever it
  holds values at all ({ref}`compute-record-travel`).
- **`push_graph` and `cellucid_push_graph` take a graph over every cell**;
  the action itself takes any subset (`cells`).
- **A pushed embedding's row with NaN is a cell without a position**; an
  infinite coordinate is refused.
- **One pushed array of hundreds of MB is held, for the length of the
  action**, as pushed, as its scope-ordered copy and (a graph) as its edge
  list while it is checked.
- **One large array in IndexedDB is slow in Firefox and WebKit**, as the
  autosave already is for it; **a save, a share or a named save reads the
  history whole into memory** for the write. Both are in
  {doc}`27_decisions_memory_model`.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The pool's two places | `app/history/value-pool.js`, `app/history/autosave-store.js` (`held`), `data/memory-budget.js` (the share `history`) | `history-pool-storage`, browser `history-pool-storage.spec` |
| The pushes | `app/compute/pushes.js`, `app/actions/definitions/compute.js`, `app/compute/methods/index.js` (`PUSHED_METHOD`) | `compute-pushes-contract`, browser `compute-pushes.spec` |
| Python and R | cellucid-python `src/cellucid/jupyter/_viewer.py`, `anndata_session/_results.py`; cellucid-r `R/round-trip.R` | cellucid-python `tests/test_round_trip_contract.py`; cellucid-r `tests/testthat/test-round-trip.R` |

(compute-record-travel)=
## How computed results travel: the session file, Save AnnData, Python and R

### What it does now

A computed result is named in the state by its recipe; its values are in the
computed store of the browser that made it. Three things take a result out
of that browser.

**The session file.** `manifest.computed` (`app/session/history-file.js`,
checked by `app/history/model.js` `validateCarried`) lists every result a
`computed` value of the file mounts:

```js
{ results: [{ id, scope,                      // scope: a key of `scopes`, or null for every cell
              elements: [{ slot, key, modality, role,
                           literals,          // what is no array: a column's categories, a shape, an uns record
                           arrays }] }],      // part name -> the digest of an `array` chunk
  scopes:  { [cellSetDigest]: arrayDigest } } // the cells a result was computed on, ascending
```

`computed` is in the manifest only when the file names a result, and the
scope's `intermediates` only when they are included, as `cells` and `genes`
are there only when used. So a file written before they existed reads, and a
file of a history nothing was computed in is byte for byte what it was.

A result that travels with its values has `literals` and `arrays` on every
element; one that travels as its recipe has both null, and the recipe itself
is in the `computed` value as for any result. The arrays are ordinary
`array` chunks, stored once whatever names them, on the rows of the result's
cells. A scope's cells are always among the first chunks; a result's arrays
are among the first chunks when the step the file opens on mounts it.

What travels with values is the share's choice (`share-scope.js`): a result
with an element a person asked for follows **Results**, a result of
intermediates only (a neighbor graph) follows **Intermediates**. The Share
dialog opens on Results included and Intermediates computed again; a full
save and the session a notebook collects carry both. A result this browser
does not hold travels as its recipe whatever is chosen. A file of steps only
names no result. An embedding or a graph a notebook pushed always carries
its values when the file holds values at all: nothing computes it again.

On opening (`session-serializer.js`), the dataset check runs first and does
not ask the dataset for a key the file's own results present. Then each
scope's cells are checked against the dataset and named to the reader, each
carried result is checked against its recipe and put into this browser's
computed store (`keepCarried`), and only then is a state that mounts them
shown. A recipe-only result is mounted as any other and made the first time
its values are read.

**The copy** ("Save AnnData with this state…",
`app/history/exports/anndata-copy.js`). The plan has one row an element,
before every other row. The copy is written from the reader's presented
root, where a mounted result is an element beside the file's own, so each is
streamed from the computed store onto the file's rows by the code that reads
it. `uns['cellucid']['computed']` records each result written: `{id, method,
recipe, keys}`, as JSON text. A file opened later says by that record which
results it holds ({ref}`compute-record-domain`).

**Python and R** (`anndata_session/_computed.py`, `R/session-computed.R`)
plan the same rows from the same value and `manifest.computed`, and write
each element by its structure from `computed-structures.json`: one writer
for each pair of encoding and what a cell outside the result's cells holds.
They compute nothing. A row's status is `write`, `unchanged` (the object
records the same result id under that key), `replace` (an earlier apply's
key, with `overwrite`), or `not-applied` (the key is the object's own; or an
earlier apply's without `overwrite`; or only the recipe is at hand).

**Methods, pseudocode and the report** say a Compute step with what to cite
(`history/exports/step-text.js`; the outcome's `cite`).

**A published starting view holds nothing computed.** `computed` is one of
the domains a starting view does not hold (`session/published-default.js`
`STARTING_VIEW_OMITTED_DOMAINS`, beside the open cells, the expression
values and the layout): its one state has no `computed` value and its
manifest names no computed result. Publishing refuses a capture whose kept
values name a computed array, in one sentence that names the array
(`computedArraysNamed`); a capture in which things were computed and the
view shows none of them publishes without them.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | Final results travel as values, heavy intermediates as recipes, and the Share dialog lets a person change either | A clustering and an embedding are small and are what was asked for; a neighbor graph is tens of megabytes and can be made again from its recipe with the same values | Every array in every file; recipes only |
| 2026-11-11 | A saved AnnData holds computed results under scanpy's keys, with the recipe recorded in `uns['cellucid']` | scanpy, scVelo and CellRank read the file natively, and Cellucid recognises its own results | Keys of Cellucid's own |
| 2026-11-11 | Python and R apply stored results; no method is implemented in the packages | One implementation of each kernel; the packages write what the browser computed, exactly as the browser's copy does | A second Leiden in Python and a third in R |
| 2026-11-15 | The bytes travel beside the history, never inside a value | A value with arrays in it would sit in the value pool on opening, and the file's hashes would differ from the page's | A file form of the `computed` value with the arrays inside |
| 2026-11-15 | The two additions to the file are keys it may leave out | Built first as required keys, they made every earlier file unreadable, the published starting views of the sample datasets among them, which are republished only after a person has looked at them. Left out at their defaults, no file changes that names no computed result | A new required key in the session file |
| 2026-11-15 | Every element of a result has values, or none has | A result half here cannot be mounted as made, and making the rest would compute what the file already holds | A result carried in part |
| 2026-11-15 | A scope's cells are always carried and always read first | A recipe cannot be made again without its cells, and a result cannot be placed on the dataset's rows without them | A recipe whose cells stayed in the sender's browser |
| 2026-11-15 | A save never computes | A result that is not in this browser is written as its recipe, and the copy leaves it out and says how to get its values. Computing for a save would turn a button that writes a file into a job of minutes | A save that starts kernels |
| 2026-11-15 | The dataset check reads the manifest, before any chunk | A session that shows its own UMAP names it in its data mapping; refusing it for a key the dataset lacks would refuse every session Compute was used in | A fingerprint over arrays the session itself brings |
| 2026-11-15 | The copy does not carry arrays in its changes; it is written from the reader's mounted view | The reader already presents a mounted result as an element, placed on the file's rows with what a cell outside holds: one placement for reading and for the copy, and no array held whole | Each computed array passed to the writer as a change |
| 2026-11-15 | `unchanged` is decided by the recorded result id | Comparing values would read every array of the object to say that nothing changes. A key recorded under another result is another result's values | A comparison of every value at every apply |
| 2026-11-15 | A key the object holds that Cellucid did not write is never replaced, whatever `overwrite` says | `overwrite` is for what an earlier apply wrote | An apply that overwrites a person's own column |
| 2026-11-15 | The record is JSON text | A recipe holds nulls and lists of records, which an AnnData `uns` mapping does not keep | A nested `uns` mapping |
| 2026-11-15 | R writes where `cellucid_view()` reads | A clustering is a factor column, an embedding `X_<name>` the reduction or `reducedDim` `<name>`, a graph a Seurat `Graph` or a `colPair`, a record in `misc` or `metadata`. An object with no place for an embedding or a graph (a SummarizedExperiment, a data frame) gets a row that says so | A place only the apply knows |
| 2026-11-15 | A pushed result always carries its values | Nothing computes it again; "Cellucid computes it again" would be untrue. One the saving browser no longer held gets a note of its own ("push it again"), and the Share dialog counts pushed arrays apart | A pushed array left to a recipe that cannot be run |
| 2026-11-15 | A published starting view holds no `computed` domain | A starting view is a view of the file as published, and opening a published dataset must never start a computation. The published starting views of the sample datasets stand as they are, byte for byte | Capturing the reviewed views again with an empty value (new bytes and digests for no change a person sees); starting views that carry computed results (every visitor would compute or download them on opening) |

### Measurements that justify it

2026-11-15; Node 26.11, the M1 Pro, the computed store on disk as a browser
keeps it; not a browser page. The 561,947-cell dataset; its neighbor graph
has 12,558,296 entries.

| A session file carrying | Written | File | Peak while writing | Opened into another store | Peak while opening |
| --- | --- | --- | --- | --- | --- |
| labels (69 categories) and a 2-D UMAP | 0.20 s | 4.3 MB | 22 MB | 0.04 s | 10 MB |
| the same and the neighbor graph | 4.9 s | 82.6 MB | 306 MB | 0.61 s | 167 MB |

Peaks are JavaScript memory (heap and buffers) beyond what was held before.
The graph's arrays are 102 MB as stored: the writer holds an array and its
compressed bytes at once, and the reader holds the file's arrays until the
load ends. This is why Intermediates is left out of a share unless asked
for.

| A copy of the dataset (reader in process, 256 MB for the gene-major block) | Time | File | Peak beyond the open dataset |
| --- | --- | --- | --- |
| nothing computed | 37.7 s | 223.2 MB | 129 MB |
| a computed clustering | 22.6 s | 223.6 MB | 138 MB |
| a computed clustering and a computed neighbor graph | 28.9 s | 288.9 MB | 153 MB |

The graph adds 65 MB to the file and 15 MB to the peak: it is streamed, not
held. The first row's time includes reading the store from a cold disk.

In two browsers on real computations (`computed-session.spec`): a file that
carries a clustering as its recipe alone computes the clusters again in the
other browser, with the sender's values cell for cell.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Arrays in the copy's changes (`obsm`, `obsp`, `varm`, nested `uns`) | Replaced by the mounted view (Decisions) |
| A file form of the `computed` value with the arrays inside it | The page memory this design avoids, and other hashes in the file than in the page |
| `manifest.computed` and the scope's `intermediates` as required keys | Every earlier file became unreadable (Decisions) |

### Known limits and open items

- **The session writer holds each carried array whole with its compressed
  bytes**, and the page puts carried arrays into the store by copy and holds
  the file's until the load ends (the table's peaks). Streaming an array
  between the file and the store is not built. Page memory in a browser was
  not measured.
- **A save is refused with a sentence when nothing knows the cells of a
  scope a carried result was computed on**: the reader holds them for
  mounted results and the computed store for the rest. A result that
  arrived as its recipe alone has its cells kept in the catalog beside the
  reference that names it, so a reload finds them; only in a window that
  keeps nothing do they die with the page ({ref}`compute-record-store`).
- **The library file carries recipes only**, and no scope's cells.
- **The copy's peak is measured on one dataset** (0.24 GB) only.
- **`scanpy.tl.umap` and `scanpy.tl.diffmap` were run on the applied golden
  object's cells; `scanpy.tl.leiden` and `scanpy.tl.paga` were not** (the
  test environment has no igraph).
- **Python and R hand a session's manifest on with the two defaults filled
  in**; the web reader hands it on as written.
- **A pushed graph or embedding a SummarizedExperiment or a data frame has
  no place for** is a row that says so, not a write.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The file | `app/history/model.js` (`ComputedCarried`, `validateCarried`), `app/session/history-file.js` (`computedOf`), `share-scope.js` (`carriedComputed`), `session-serializer.js` (`computedSource`, `keepCarried`) | `computed-travel-contract`, browser `computed-session.spec`, `history-share-results.spec` |
| The copy | `app/history/exports/anndata-copy.js` (`planComputed`), `app/history/anndata-copy-save.js`, `data/anndata/write/copy-target.js`, `data/anndata-cellucid-metadata.js` | `computed-copy-contract`, `history-anndata-copy`, browser `history-anndata-copy.spec` |
| Starting views | `app/session/published-default.js` | `session-starting-view-contract`; cellucid-datasets `tests/session-presets-contract.test.mjs` |
| The golden history's branch "Computed", made by the real kernels | `scripts/generate-history-golden.mjs` | `history-golden-fixture`, `compute-methods-contract`; both packages read it |
| Python | cellucid-python `src/cellucid/session.py`, `anndata_session/_computed.py`, `_apply.py` | cellucid-python `tests/test_session_computed.py` |
| R | cellucid-r `R/session-file.R`, `R/session-computed.R`, `R/session-apply.R` | cellucid-r `tests/testthat/test-sessions.R` |
| Every structure through a session and a saved AnnData | | the `session` and `anndata` walks of browser `compute-first-class.spec` (anndata reading the copy, cellucid-python applying the saved session) |

(compute-record-frames)=
## The page's frames while a computation runs

### What it does now

The bar is no frame of the page longer than 50 ms during any run, in every
engine and on both transports ({ref}`compute-record-budgets`). What keeps
the page its frames:

- **The page computes nothing and holds no array.** The kernels run in the
  pool's workers, the reader worker hands inputs over and takes outputs, and
  on handed-over buffers the page only passes a member's message for another
  on, its buffers transferred ({ref}`compute-record-engine`).
- **The pool is two workers short of the cores**, and the worker count of a
  gang follows the page's own frames (`app/worker-pool/frame-watch.js`): a
  chain during which the page waited over the budget for a frame, with its
  thread free, lowers the count for the next.
- **Only what the gang did counts.** The watch takes the page's own part off
  each frame before anything is concluded:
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

  The rule's arithmetic is as it was, on that measure
  ({ref}`compute-record-engine`).
- **A custom property a script sets does not inherit.** Every custom
  property the page's scripts set while it is used is registered as one that
  does not inherit (`@property … { inherits: false }`, beside the rule that
  reads it) and set on the element whose rule reads it, with twelve listed
  exceptions that elements inside one part of the page read by inheritance.
  The notification stack publishes how far up it reaches
  (`--notification-stack-block-size`) on its one reader, the phone menu's
  scroll box. The three lengths other parts keep clear of
  (`--agent-panel-inline-size` and `--agent-dock-block-size` from
  `app/agent/dock.js`, `--select-bar-block-size` from
  `app/ui/modules/select-bar-placement.js`) have seven readers in different
  places; `app/ui/core/published-lengths.js` sets each on every one of them
  (`publishLength`) and gives what is published to a reader added to
  `<body>` later (the history tour's bar, the camera path's transport and
  caption, the notification cards).
- **A graph released or replaced with no edges shown draws no frame.**
  `setShowConnectivity`, `clearEdgesV2` and `clearKnnEdges` invalidate the
  frame themselves, only when edges were drawn or a k-NN gesture was on
  screen (`rendering/viewer.js`).
- **A kept copy is read with 8 MB in flight.** The reads of a kept result's
  blobs hold at most 8 MB between them beside their count
  (`formats/zarr/stores/mapped.js` `BYTES_IN_FLIGHT`, `stores/common.js`
  `createLimiter`'s `bytesInFlight`): a kept array's 4 MB chunks are read
  two at a time, small ranges still sixteen at once, and a read longer than
  the bound runs alone.
- **A worker is one file on a deployed page.** A page served under any name
  but this machine's runs its bundle and starts each worker from one bundle
  file ({doc}`38_decisions_testing_and_hosted_runners`). The pool's workers
  start inside a first run; on handed-over buffers the gang's workers are
  ended at each chain's close, which is the one sure release of each
  worker's arena, and started at the next chain's opening. No worker is
  started ahead of a run.

### Decisions and why

Of 2026-11-15, but the last three rows, of 2026-11-16. Each cause was found
by timing, in the page, every entry of script into its thread and every
WebGL call, and listing what ran inside each long frame.

| Decision | Why | Rules out |
| --- | --- | --- |
| The notification stack's size is a registered, non-inherited property set on its one reader | It was written on the root element, and a custom property is inherited: each card that came, grew or left had every element of the document compute its style again, inside the frame's rendering step (so no script showed in any trace). On the 561,947-cell dataset (5,414 elements) that was one frame of 67 to 78 ms in WebKit for each such change, at rest as well as during a run: the job's card at one second, the read's card, the cards leaving at the end. On a 3,696-cell dataset (4,586 elements) it was 41 to 48 ms, just under the bar, which is why it was only seen at scale | Publishing it only on a phone layout (a phone is where the property is read and where the engine is WebKit); leaving it inherited on the scroll box (the menu holds most of the document's elements) |
| Every custom property a script sets is registered as one that does not inherit and set on the element whose rule reads it; the lengths the select bar and the agents' dock publish are set on each of their readers by one module | The notification stack's defect was one of a class: a property written on the root or on `<body>` at run time has every element of the document compute its style again. In WebKit on a page of 5,478 elements a write of each on the root cost one frame of 80 to 145 ms; registered and set on its readers, 17 to 18 ms. The dock writes its two on each change of the sidebar's class or style and of the window's size, the select bar its one as a selection goes on. `--agent-panel-width`, written by the dock and read by nothing, went with its writer's line | An inherited property on `<body>` (28 to 59 ms a write: `<body>` holds the document); one cut off at the sidebar (it restyles whatever stands beside the sidebar, a floating panel included); handing a registered property down by `inherit` (below: WebKit does not follow it); registering the properties that descendants read (a floating panel's height, the history graph's row columns, the Cell info card's columns, the cell layers' two colors): each would need its readers set by hand for no measured gain |
| The three viewer calls that release a graph invalidate the frame only when something drawn changed | A data-mapping step that changes the graph, a computed graph landing as the mapped one included, turns the edges off, clears the edge layer and drops the k-NN tool's graph, and each of those calls counted as a change of the picture. One frame of every cell followed: 250 to 680 ms in the suite's Chromium, 73 to 113 ms in WebKit, 9 ms in Firefox. Nothing was uploaded or freed in that frame (no buffer or texture call over 1 MB, no WebGL call over 4 ms): the edge buffers were not the cost. The same path serves stored and computed graphs ({doc}`24_decisions_graph_edges_at_scale`, {doc}`28_decisions_rendering_layers`) | Slicing the edge buffers' upload and release across frames (the first reading of the profile) |
| On handed-over buffers a gang's messages go through the page | Firefox routes a message between two workers of one page through its parent process, on one thread (`PMessagePort::Msg_PostMessages`, on the CPU 95% of the late frames' time in a profile), and that thread also sends the page its frame ticks (`PVsync::Msg_Notify`); while it copies the gang's bytes the ticks wait (gaps of up to 80 ms). The page's thread itself was idle: a 4 ms timer on it was never more than 18 ms late. A page's own workers are reached inside its process | Ports between members; smaller pieces (1 MB: 83 ms frames; 64 KB: 282 ms); fewer workers as the only answer (three: 35 ms, at 132.8 s for a UMAP against 76.3 s on eight) |
| The frame rule, not an engine's name, sets the workers | What leaves the page its frames depends on the machine and on what else it runs | A worker count for Firefox, another for WebKit |
| The frame rule judges only a wait the page had with its thread free and nothing of its own being drawn | The rule was built on the longest interval between two frames. That interval is long for two reasons that call for opposite answers: the page was ready and the frame did not come (the gang, or the machine, kept it from the page), or the page made the frame late itself. A person who colors the view by a field, takes a step back or opens a row while a layout runs owes the page a frame of every cell or a layout of the panel; counted, each such action lowered every later computation of the page. Before the change, on the 561,947-cell dataset with a UMAP on 8 workers: in the suite's Chromium two color-by actions gave frames of 10.4 and 11.9 s and the rule answered 1 worker; in Firefox one color-by gave a frame of 82 ms, all of it the viewer's own upload and draw on the page's thread, and the rule answered 5 | Counting a frame only when no action of the page ran in it (the page has no list of its own work: a landing, a restore, a panel's layout); the Long Tasks and long-animation-frame entries (Chromium only); taking the viewer's last frame cost off the next frame (a GPU's pipeline hides the first frames of a burst; the fence says when the GPU has finished); leaving the frames of the page's own drawing in the count with their held time off (where a GPU draws the frame the thread is free and the frame is as late) |
| The thread counts as held from a gap of 25 ms between two of its answers, half the budget | A lower threshold reads a free thread that a busy machine wakes late as held; a higher one lets a hold of the page's own slip through (both measured, "Tried and reverted") | 16 ms (two heartbeats); 34 ms (the budget less a display frame) |
| A frame is as long as the shorter of its two clocks says | Under a mesh of ports Firefox's frame timestamps jump further than its callbacks are apart; the other way round, a callback that a task of under 25 ms puts off reads longer than its timestamp | The callbacks alone (counted 48 ms in Firefox where no frame was over 50 ms by its timestamp); the timestamps alone |
| How the count recovers is unchanged: two chains in a row without a long wait raise it by one, and a raise the next chain takes back doubles the chains the next raise waits for | What lowers the count now is a wait the page had with its thread free, which the gang causes, or something else on the machine; the page cannot tell the two apart, so the count must be able to come back. A raise is a probe that costs at most one chain with a late frame. A chain on fewer workers than the count (one Leiden resolution runs on one) counts as a chain without a wait: it shows nothing of the count, but leaving it out would only slow the way back, and a raise it brings is tested by the next gang | A count that only falls; a raise at every chain |
| A kept copy's blobs are read with at most 8 MB in flight | WebKit serves a worker's `Blob` read through the page's own thread, and the answers of reads that end together are handled there back to back: sixteen 4 MB chunks read at once held the page's thread for the whole read (42 to 48 ms for 256 MB on a bare page; pieces of 51 to 217 ms in the product). The cost is taken in every engine for one implementation: a kept copy is read at 2.7 instead of 4 GB/s in Chromium and 1.7 instead of 2 GB/s in Firefox; in WebKit it costs nothing (83 ms against 80 to 87 ms for 256 MB) | A bound of 4 MB, one chunk at a time (the same frames as 8 MB); a synchronous access handle for the reads (26 to 52 ms for 256 MB where there is a file system, and no Blob at all, but it is exclusive in two of the three engines, and a kept result is read by every tab that shows it); a path for WebKit alone |
| `compute-never-blocking.spec` launches Chromium on the machine's GPU and refuses a software renderer; it holds each action during a run to a longest frame of 100 ms and the frame rule to its count | The spec holds what a person feels of the page while a computation runs, and a person's browser draws on the GPU. The suite's headless Chromium draws WebGL on the CPU, where a frame of every cell takes hundreds of milliseconds at rest and seconds under a gang ({doc}`38_decisions_testing_and_hosted_runners` has the row). 100 ms is what answers a person at once; the frames of the run with nothing done stay the scale spec's (50 ms) | A frame time of a page under computation taken on a software rasterizer; the suite's launch changed for every spec |
| The scale and never-blocking specs open the app as a deployed site (`DEPLOYED_APP_ORIGIN`) in every engine, and the scale spec in a window with a file system | From this machine's own name every worker starts from its sources, tens of module files each, and in WebKit each of those loads crosses the page's thread: a gap of 62 ms on the 95 requests for the pool worker's modules in a first run, 85 and 104 ms on a decode worker's. A person's browser gets the bundle, where a worker is one file. A window that keeps nothing has no file system in WebKit, so a kept result would be a Blob in memory there, as in a private window, not the file an ordinary window keeps ({doc}`38_decisions_testing_and_hosted_runners` has the rows) | Frames of a page served from its sources taken as a person's |
| The handed gang's workers are ended at each chain's close and started at the next one's opening; no worker is started ahead of a run | On the deployed page the eight starts inside a first run and the eight restarts at each chain's close cost no frame over 50 ms in WebKit (worst gap of the thread 14 ms; Measurements): the frames that fell on worker starts were the sources' module loads. Ending a worker is the one sure release of its arena | Keeping the handed gang's workers across chains; starting workers ahead of a run |
| A kept result is read as a `Blob`, 8 MB in flight; no reader through a synchronous access handle is built | Measured on a bare page: a synchronous access handle reads 256 MB in 18 to 19 ms in WebKit against 90 to 169 ms as `Blob` reads, faster in Chromium and Firefox too (52 and 26 ms against 58 to 133 ms), and never touches the page's thread. But the WebKit hold it was meant to cure falls between the reads, with a file as with a Blob in memory (Measurements). A handle is exclusive per file in Firefox and WebKit while the reader holds a kept result's path shared across tabs, so its reads would open, read and close under an exclusive Web Lock by path, or read the `Blob` while another tab holds the file, and a window without a file system keeps the `Blob` reader anyway: two readers, for a read rate alone (a decision left open) | Two readers of a kept result built for a frame they do not cure |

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

The series before it (2026-11-15: the page served from this machine's
sources, each worker started from tens of module files; the watch was still
being changed between these runs; the WebKit run on shared memory is from
before a frame was timed by the shorter of its two clocks):

| | neighbors | landing neighbors | UMAP | landing UMAP | Leiden | UMAP again (workers) | Leiden again | load |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Chromium, shared | 17 | 17 | 17 | 17 | 17 | 17 (8) | 17 | 14 → 14 |
| Firefox, shared | **67** | 17 | 33 | 17 | 18 | 18 (6) | 18 | 30 → 13 |
| WebKit, shared | **84** | 18 | 20 | 23 | **84** | **66** (5) | **56.5** | 5 → 9 |
| Chromium, handed | 17 | 17 | 17 | 17 | 17 | 17 (8) | 17 | 33 → 27 and 35 → 44 |
| Firefox, handed | 18 | 18 | 32.5 | 18 | 18 | 18 (8) | 18 | 17 → 13 |
| WebKit, handed | **84** | 22 | 30 | 19 | **189** | **66** (8) | 44 | 14 → 37 |

The nine digests are equal in all six records and equal to those of the
series before. The Firefox run on shared memory is the rule's own case: one
frame of 67 ms in the search, a wait, and the second UMAP ran on 6 workers;
in WebKit on shared memory the 84 ms wait in the search lowered it to 5.
On the deployed page Firefox's 67 ms did not come again (one diagnostic run
and one scale run: every frame 18 ms, the gang stayed at 8).

The series before that (a gang's messages through the page, the frame rule
on the longest interval):

| | neighbors | landing neighbors | UMAP | landing UMAP | Leiden | UMAP again | Leiden again | load |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Chromium, shared | 17 | 17 | 17 | 17 | 17 | 17 | 17 | 25 → 37 |
| Firefox, shared | 18 | 18 | 18 | 17 | 33 | 33 | 18 | 27 → 30 |
| WebKit, shared | 35 | 28 | 50 | 22 | **60** | **115** | **78** | 34 → 28 |
| Chromium, handed | 17 | 17 | 17 | 17 | 17 | 17 | 17 | 53 → 45 |
| Firefox, handed | 50 | 18 | 33 | 17 | 18 | **50.1** | 18 | 14 → 69 |
| WebKit, handed | **90** | **54** | **80** | 17 | **217** | **81** | **55** | 42 → 27 |

The series before those (a gang's messages over ports between the members):

| | neighbors | landing | UMAP | landing | Leiden | UMAP again | Leiden again | load |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Chromium, shared | 17 | 17 | 17 | 17 | 17 | 33 | 17 | 24 → 38 |
| Firefox, shared | 18 | 18 | 34 | 17 | 18 | 18 | 18 | 45 → 31 |
| WebKit, shared | 35 | 31 | 29 | 18 | **53** | **131** | **83** | 12 → 25 |
| Chromium, handed | 17 | 17 | 17 | 17 | 17 | 17 | 17 | 32 → 38 |
| Firefox, handed | **183** | 18 | 50 | 18 | 18 | 34 | 18 | 27 → 10 |
| WebKit, handed | **91** | 47 | **126** | 25 | **203** | **65** | **56** | 21 → 33 |

And the first series, before the card and the graph frame were cured (two
runs, no second pass):

| | neighbors | landing neighbors | UMAP | landing UMAP | Leiden | landing Leiden |
| --- | --- | --- | --- | --- | --- | --- |
| Chromium, shared | 17 | **350** | 17 | 17 | 17 | 17 |
| Firefox, shared | 25 | 9 | 25 | 8 | 9 | 9 |
| WebKit, shared | **110** | **73** | **69** | 17 | **75** | 22 |
| Chromium, handed | 17 | **250** | 17 | 17 | 17 | 17 |
| Firefox, handed | **150** | 9 | 18 | 26 | 9 | 9 |
| WebKit, handed | **81** | **113** | **140** | 23 | **88** | 25 |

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
| The registered `--notification-stack-block-size` on its reader | 55 | 18 to 19 ms, the idle frame |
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

### Tried and reverted

| What | Why it went |
| --- | --- |
| Slicing the edge buffers' upload and release across frames | The buffers were not the cost: nothing over 1 MB was uploaded or freed in the long frame |
| Smaller pieces between a gang's members over ports | 1 MB: 83 ms frames; 64 KB: 282 ms |
| Blaming the dataset card's redraw, the queue's 200 ms tick, the reader's messages, the viewer, the cards' blur, their slide or their compositing layers for WebKit's 70 ms pieces | Each ruled out with a run (the table above) |
| Allocating the chain's shared buffer as the cause of WebKit's piece at a run's start | Allocating the 158 MB buffer takes 3 ms |
| The frame watch counting the thread as held from a gap of two heartbeats (16 ms) | Under the port mesh in Firefox at a machine load of 36 the thread answers every 17 to 25 ms for as long as the mesh runs (it is free, and slow to wake on a machine eight workers and a busy parent process hold), so each answer took its lateness off the frame: a frame of 150 ms counted 64 ms, one of 267 ms 92 ms |
| Held from the budget less a display frame (34 ms) | It let a hold of the page's own slip through: a 52 ms frame in WebKit with the thread held 37 ms of it counted 51.6 ms. Half the budget lies between the two |
| The frame watch on callbacks alone | Counted 48 ms in Firefox where no frame was over 50 ms by its timestamp |
| Handing a registered property down by `inherit`: the three lengths published on `<body>`, with `body > *` and three readers one level further in taking them by `--name: inherit` | Chromium and Firefox follow every write. WebKit computes the reader's own value of the property rightly (`getComputedStyle` reads 200px) and resolves the reader's `var()` from the initial value all the same (a width of `calc(1000px - var(--x))` stays 1000 px, also after the element is restyled for another reason; a child in the page, one added later, a fixed one in a layer of its own, one in a dialog, a grandchild, a pseudo-element, a root token taken through `<body>`). In the product the notification cards did not move in beside the agents' panel and the sidebar's width did not follow its drag in WebKit (five specs failed there and passed in Chromium) |

### Known limits and open items

- **WebKit is over the bar during runs, on both transports**, on the
  deployed page as on the sources (the first table: 61 to 107 ms on shared
  memory, 53 to 198 ms on handed-over buffers). What is left has two parts.
  One is the page's thread not running for 40 to 80 ms with nothing of the
  page in it: once in a run that reads a kept result back, twice as the
  first search on handed-over buffers takes its eight arenas. Script, WebGL,
  requests, worker starts, module loads and the reads themselves are ruled
  out; it needs Safari's own timeline, and the frame rule rightly does not
  lower the gang for it. The other is a wait with the thread free in the
  first search on 8 workers (57 to 107 ms; 84 on the sources), which the
  rule answers: the next UMAP runs on 4 or 5 workers and takes 42 to 46 s
  where it takes about 28 on 8. Not measured in Safari itself.
- **WebKit on handed-over buffers was not run on a quiet machine**: in both
  runs the load rose to 37 to 66 during the run, so the 198 ms frame in a
  Leiden is not attributed.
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
  {doc}`21_decisions_decoders_and_codecs`) and a web host's ranges
  (`stores/http.js`, by the link's rule; {doc}`22_decisions_link_model_and_request_planning`)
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
- **The suite's headless Chromium draws WebGL on the CPU**, so a frame time
  of a page that redraws every cell is the software renderer's in every
  other spec; only `compute-never-blocking.spec` asks for the GPU. On a
  machine without a GPU the page's own compositor can be starved by a gang
  (the 2.3 s frame above), and the rule answers with 1 worker.
- **When edges are shown, replacing the graph changes the picture** and
  costs one real frame of every cell.
- **Outside Compute:** right after the cells open on this dataset the
  spatial tree's upload is one frame of 350 to 700 ms in the suite's
  Chromium (127 draw calls, 59 `texSubImage3D` of 2.1 MB each).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The frame rule and what it counts | `app/worker-pool/frame-watch.js`; `rendering/viewer.js` (`getDrawnFrameWork`); `app/main.js` (`setPageDrawingProbe`) | `kernel-run-contract` (a frame the page waited for, whole and in part; one its own work held; a thread that answers late all the while; the two clocks parting both ways; one behind its own drawing; a viewer that is gone) |
| The notification stack's property | `app/notification-center.js` (`STACK_SIZE_READER`), `assets/css/layouts/_responsive.css` | browser `mobile-layout.spec` |
| A script-set custom property does not inherit; the published lengths | `app/ui/core/published-lengths.js`, `app/agent/dock.js`, `app/ui/modules/select-bar-placement.js`, `assets/css/base/_global.css` | `runtime-custom-properties-contract` (the names scripts set against the names registered; the listed exceptions; the module's readers against the rules that read a published length; a property nothing reads) |
| The viewer's own invalidation | `rendering/viewer.js` (`SELF_INVALIDATING_VIEWER_METHODS`), `rendering/highlight-renderer.js` (`clearKnnEdges`), `app/ui/modules/connectivity-controls.js` | browser `idle-frame-scheduling.spec` |
| The handed-over transport through the page | `numerics/engine/gang.js`, `member.js`, `app/worker-pool/task-types.js` (`KERNEL_PASS`) | `numerics-engine-contract`, `kernel-run-contract` |
| A kept copy's reads | `formats/zarr/stores/mapped.js` (`BYTES_IN_FLIGHT`), `formats/zarr/stores/common.js` (`createLimiter`) | `zarr-folder-reads` |
| A person's actions during a run | | browser `compute-never-blocking.spec` (the hardware path: `scripts/lib/browser-launch.mjs` `browserLaunchOptions`, `requireHardwareRenderer`; the deployed page: `tests/browser/helpers/origins.mjs` `DEPLOYED_APP_ORIGIN`, driven through `window._cellucidActions`) |
| Frames against the bar, at scale | | browser `compute-scale.spec` (the deployed page, a window with a file system: `persistentStorage` in `tests/browser/helpers/test.mjs`; the memory model's report through `window._cellucidMemory()`) |
| A worker started from one file on a deployed page; the handed gang ended at each chain's close | `workers/worker-script.js`; `app/worker-pool/worker-pool.js` (a gang's workers ended and started again at its release) | browser `compute-scale.spec` |

## Related pages

- {doc}`17_extension_point_add_analysis_mode` ("Add a Compute method")
- {doc}`20_read_path_architecture` (the reader, the mounted view)
- {doc}`23_decisions_partial_reading` (the catalog of kept data)
- {doc}`24_decisions_graph_edges_at_scale` (the one check of a graph)
- {doc}`27_decisions_memory_model` (what is counted; the history's share)
- {doc}`29_action_layer_domains_and_history` and
  {doc}`33_decisions_actions_domains_and_history` (actions, domains, the
  history)
- {doc}`37_decisions_analysis` (the analyses' results)
- {doc}`39_decisions_cross_origin_isolation` (when memory is shared)
- {doc}`../h_analysis/14_compute_methods` and
  {doc}`../h_analysis/15_compute_method_reference` (the user guide)
