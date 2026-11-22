# Decision record: Compute

This page answers: **"Why is Compute (calculating new data in the browser:
quality control, gene selection, principal components, neighbors,
embeddings, clusters, and what follows them) built the way it is:
where the numbers are computed, where a result is kept, how it becomes data
every other part of the app reads, and how a computation is an action in the
history?"** It records the decisions with their dates, what was measured in
each engine, what was tried and dropped, and what is still open. Update this
page in the same change as the code it describes.

## At a glance

**Audience**
- Developers adding a method or a kernel program, or changing the worker
  pool, the matrix pass, the computed store, the reader's mounted view,
  opening a file with no embedding, how a long
  computation is dispatched, queued, priced and recorded, the Compute rows of
  the Analysis panel, or how a computed result travels in a session file, a
  saved AnnData and the Python and R packages.

**Time**
- About three hours whole; each part can be read alone, and each has the
  same six sections.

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

Seven methods exist. Prepare's four take a count matrix to a latent space:
`qc-metrics`, `qc-flags`, `highly-variable-genes` (gene selection) and `pca`;
they read the expression matrix as a **pass**, in blocks while their programs
run. Then `neighbors`, `umap` and `leiden`. A file with no embedding opens to
an empty view, from which the first embedding is computed. The rest of the
page is what they stand on.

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
| {ref}`compute-record-pass` | the matrix pass: reading the expression matrix for a computation, its block form, its sums, its price |
| {ref}`compute-record-prepare` | QC metrics, QC flags, gene selection and PCA: what each computes, its references and its validation |
| {ref}`compute-record-no-embedding` | opening a file with no embedding: the empty view, the scene with no positions, sessions on the cells' names |
| {ref}`compute-record-prepare-ui` | the median target, the Prepare row and its form, diagnostics, and the agents' tools and data guard |

### What the measurements were taken on

Unless a table says otherwise: an Apple M1 Pro laptop (8 performance and 2
efficiency cores, 16 GB), macOS, on 2026-11-15 (the methods of the first
wave) and 2026-11-16 to 20 (Prepare, the matrix pass, no embedding, and the
price, memory and frames of a Prepare run); the
browsers are Playwright's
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

"The PBMC" is 10x Genomics' "10k PBMCs from a Healthy Donor (v3 chemistry)"
filtered matrix (11,769 cells × 33,538 genes, 24,825,783 entries, a 10x `.h5`
stored by cells with every row's genes unsorted), the sample `pbmc10k`.
"Pancreas" is the sample of 3,696 cells × 3,753 genes. "Suo's matrix" is the
561,947-cell dataset's 5,103 genes, stored by genes (43,691,461 entries).

(compute-record-budgets)=
### The budgets, and what was measured against them

The scale bar is that dataset at full size, in three engines, on a page that
shares memory with its workers and on one that does not. They are budgets of
this machine, held by `compute-scale.spec` (which no hosted runner runs, and
which runs only in the set of tests run alone,
{doc}`38_decisions_testing_and_hosted_runners`), not limits of the product. Seconds; Chromium / Firefox / WebKit.

The first wave's rows were set from prototypes of each kernel measured on
2026-11-12, at about 1.6 times the prototype's time, to hold the noise of a
busy machine and a cold page:

| Step | Shared memory, budget | Handed-over buffers, budget |
| --- | --- | --- |
| Neighbors, `n_neighbors` 15 | 6 / 8 / 6 | 8 / 14 / 14 |
| UMAP in 2 dimensions, 300 epochs | 55 / 65 / 40 | 85 / 110 / 60 |
| Leiden, resolution 1, 2 iterations | 20 / 13 / 12 | 20 / 13 / 12 |
| The chain: neighbors, UMAP, Leiden | 75 / 85 / 55 | 115 / 135 / 85 |
| The model's count for a step's computations | 3 GiB | 5 GiB |
| The page's longest frame during any run | 50 ms | 50 ms |
| The price said before a run | the run's time and memory within a factor of 2 | the same |

The Prepare rows are set from the time a person waits for the step, from Run
to the result landed, storing included: 1.6 times the median of runs alone in
a fresh browser (`compute-scale.spec` "Prepare from its matrix", Suo's matrix
read from a host on this machine that holds it in memory), rounded up to the
second, in each engine and on each transport, on the code of the wave's end.
Each run waited for no other heavy job and for a one-minute load under 8 (at
most 600 s), and started at a load of 5.8 to 8.0 (one WebKit handed run at
16.8, inside the others' spread but for its gene selection; the median is
unmoved). That load is another project's, which keeps this machine at 6 to 13
at rest; the earlier rows were measured at a load under 4, which can no longer
be had, so every row is set again by the one rule. Three runs an engine and
transport (WebKit shared four), interleaved across engines. The harness rows of
{ref}`compute-record-prepare` and {ref}`compute-record-engine` leave out
storing and landing, so they set no budget.

| Step (seconds) | Chromium shared | Firefox shared | WebKit shared | Chromium handed | Firefox handed | WebKit handed |
| --- | --- | --- | --- | --- | --- | --- |
| QC metrics | **5** (2.86) | **8** (4.48) | **9** (5.08) | **5** (2.88) | **8** (4.40) | **8** (4.96) |
| QC flags per sample | **1** (0.16) | **1** (0.19) | **1** (0.21) | **1** (0.17) | **1** (0.22) | **1** (0.20) |
| Gene selection, deviance (4,000 genes) | **9** (5.14) | **15** (9.07) | **18** (10.80) | **9** (5.32) | **15** (8.87) | **17** (10.35) |
| Gene selection, `seurat_v3` (a second key) | **5** (2.56) | **9** (5.17) | **9** (5.11) | **5** (2.56) | **9** (5.18) | **9** (5.16) |
| PCA, 50 components of the deviance's genes | **47** (29.33) | **59** (36.72) | **45** (27.50) | **46** (28.43) | **542** (338.58) † | **283** (176.31) † |
| **Prepare's chain (the five)** | **65** (40.37) | **90** (56.09) | **80** (49.42) | **64** (39.39) | **572** (357.05) † | **314** (196.13) † |
| Neighbors on its scores at 50 columns | none (10.73) | none (10.66) | none (9.89) | none (14.29) | none (14.38) | none (15.89) |

The budget in bold, the median in brackets. † Through Playwright these rows are
mostly the driver's: Firefox and WebKit report no device memory, so the page
plans from 8 GiB (an allowance of 4 GiB), handed PCA's plan does not hold the
matrix (4.4 GB) and reads it on all 23 traversals (122,689 requests), and each
request costs more the more the page has made (Juggler's response storage in
Firefox, the Web Inspector's record of every request in WebKit;
{ref}`compute-record-frames`, What is the engines' and the driver's). A person's
Firefox and Safari have no driver attached. Ranges (s): Chromium shared chain
39.55–40.87, handed 39.24–45.93; Firefox shared PCA 32.81–37.29, chain
50.39–56.91; Firefox handed PCA 334.12–343.41; WebKit shared PCA 26.85–28.20,
chain 48.40–50.27; WebKit handed PCA 175.31–190.34.

The results are the same bytes in all three engines and on both transports
(every run compared its records with every other engine's and transport's of
the same build): recall at 50 dimensions 0.99757, first percentile 0.92857, in
every run; PCA stores 113,432,894 bytes in every run. The first price in a fresh
browser over the time, every step: Chromium 0.73 to 1.58; Firefox 0.74 to 1.37
but handed PCA, 0.32 to 0.33 (the driver's time, which no price counts); WebKit
0.59 to 1.56. Counted memory: PCA 0.94 GiB shared (1.05 in WebKit), 4.41 GiB
handed in Chromium, 3.88 in Firefox and WebKit (the plan that re-reads). Almost
every step is 3 to 10 % slower than at a load under 4 a day earlier, alike in
every engine and transport (the shared chain: Chromium 37.53 → 40.37 s, Firefox
50.09 → 56.09, WebKit 45.70 → 49.42): the machine's load, not a rate. One step
moved by itself: Chromium handed PCA, 31.13 → 28.43 s, the fold's groups
({ref}`compute-record-engine`). Every earlier budget also held in every run.
Which rows are red by design, and why, is in {ref}`compute-record-frames`.

**Memory** is the memory model's count for a step's computations: its gang's
arenas, the streams its members hold, the pieces under way between them, and
the reads of its pass and its inputs in the reader's worker. On handed-over buffers,
Chromium also says what each worker holds of array buffers, and what the
gang's workers hold is held to what the model counts for the gang. The
browser's resident memory is recorded beside it and held to no bar: macOS
keeps resident the pages a process gave back until it needs memory, so the
resident peak follows the rest of the machine (Suo's handed Prepare, the same
code: 5.45 to 5.66 GiB on a quiet machine, 3.86 to 4.59 under other sessions'
pressure). Owner, 2026-11-19: "Free baseline, then count." What a Prepare
run holds, and why the count is the bar: {ref}`compute-record-engine`.

What the product measured against the first wave's rows is in
{ref}`compute-record-run` (times, memory, the price) and
{ref}`compute-record-frames` (frames). In short, on 2026-11-15 and 16: the chain's budgets held in the latest run of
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
(its numbers), and one line in `METHODS` (`methods/index.js`). Seven exist,
in two families: Prepare's `qc-metrics` (scanpy's `pp.calculate_qc_metrics`),
`qc-flags` (Single-cell Best Practices' outlier rule),
`highly-variable-genes` (`pp.highly_variable_genes`, five flavours) and `pca`
(`pp.pca`), {ref}`compute-record-prepare`; and `neighbors`
(`pp.neighbors`), `umap` (`tl.umap`) and `leiden` (`tl.leiden`). Everything
else that knows a method reads the declaration:

| What | Derived by |
| --- | --- |
| The action `compute.<id>`, its parameters, its description, its result | `app/actions/definitions/compute.js`, from the options (`optionParamSchema`), from `does`, `writes` and `inputs[].makes` (`methodSentence`), from `summary` |
| The agent tool, the Python method (`viewer.compute_<id>`), the R function (`cellucid_compute_<id>`), the action reference ({doc}`30_action_reference`) | the generators that exist, from the action catalog |
| The form of its row, and the (i) tips | `renderOptionsForm` from the options; `methodTips()`, which the UI's tip registry imports from the methods (a downward import: the methods' words have one home, and no compute module but Compute's own rows reaches `info-tips.js`) |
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
is computed (`app/compute/keys.js` `decideKeys`), one rule for two forms of a
name. A **named** method (scanpy's `key_added`: neighbors, UMAP, Leiden, PCA)
takes the name given, else its usual one (`leiden`, `leiden_r0.5`, `X_umap`,
`X_umap_3d`, `neighbors`, `X_pca`), with scanpy's own keys for each output. A
**set** method (scanpy's fixed keys: QC metrics, QC flags, gene selection)
writes scanpy's keys, and a name given is a suffix every key takes
(`total_counts_raw`). `keysAt(method, {params, number})` is the one place keys
follow from a name. A key the dataset holds is never replaced: the usual name
takes the first number free over the method's whole superset of keys (every
output any recipe can write), so a result's keys move as one set (QC on a file
that stores `total_counts` writes `total_counts_2`, `n_genes_by_counts_2`, …
together, whichever families run), and a given name is refused with the one
that is free. Names are compared as a file system compares them (Unicode NFC,
letter case folded: `write/names.js` `sameFolder`), so a computed `Means` beside
a stored `means` takes `_2`. A computed element never takes a name Cellucid or
anndata writes for itself (`data/anndata/reserved-names.js`,
`write/names.js` `computedKeyRefusal`: `cellucid_original_position`,
`cellucid_prefix_counts`, the copy's `cellucid_highlight__` and
`cellucid_gene_set__` column starts, `uns['cellucid']`, a frame's index). A
modality's element of a slot a modality has its own of is that modality's:
another modality's key does not hold it, but the global column a MuData stores
for it (`obs['rna:total_counts']`) does, because the page presents both under
one name (`element-slots.js` `presentedRef`, `modalityKey`: the one rule the page,
the mounted view, the MuData view, replay and the names rule read).
`takenKeys({stored, computed})` is the one maker of the keys in use. Among
computed keys the option *When the key exists* decides: Replace (the default),
or Keep both; a result whose key a newer one holds leaves whole.

Each element a method writes names its **structure** (`STRUCTURES`): its slot
(`data/anndata/element-slots.js`: where an element is, its form and its axis),
anndata's encoding of it, what a cell outside the result's cells holds (a
missing category, a row of NaN, a masked value, no edge), what a gene the method
did not use holds (`unused`), what landing does with it, and the structure it is
written with (`with`: PCA's loadings and record only with its scores). Fourteen
exist: `obs.labels`, `obs.numbers`, `obs.counts`, `obs.flags`, `var.numbers`,
`var.selection`, `var.flags`, `obsm.embedding`, `obsm.latent`, `varm.loadings`,
`obsp.connectivities`, `obsp.distances`, `uns.record`, `uns.decomposition`
({ref}`compute-record-mounted`).

The methods of a run share one chain of kernel programs
(`app/compute/chain.js` `runChain`): a method after the one it needs reads
that one's arrays where they lie.

Every method has four options of its own kind (`SHARED_OPTIONS`): `cells`
(every open cell, the visible ones, a highlight page, or categories of a
field), `key_added`, `if_exists` and `show`.

**What a declaration can say** (`define-method.js`):

- **Option kinds of the data**: `expression` (a matrix as Data mapping names it,
  `X`, `raw`, `layer:<name>`, or null for the counts), `labeling` (a categorical
  obs key, or null for what its `automatic` says: `none` or `sample`), `genes` (a
  boolean column of the gene axis read, or null for the newest gene selection)
  and `result` (a computed result as `slot/key`, `<modality>:slot/key` for a
  modality's own element). Each has one validation, one `describeValue` case, one
  action-parameter case, words in the reference and a refusal by the context.
- **A choice the data rules out** stays a choice: `unusable(context, record)` on
  a fixed choice, refused with `<label>: <reason>`, drawn disabled with its
  reason, listed in the reference as "when the data allows it". **Automatic is a
  real choice** (`auto`) that the kernel's `resolve` turns into the choice it
  takes and writes into the recipe; the drift test fails a recipe that keeps
  `auto`.
- **Inputs of every kind** (`INPUT_KINDS`: latent, graph, labeling, genes,
  families, expression, result), each with its slot, option kind and words; a
  `result` input names the method whose result it reads (`of`) and the roles read;
  `makes` is allowed on latent, graph, genes and result inputs
  ({ref}`compute-record-mounted` has how each is found).
- **Outputs by the parameters**: `when(params)` with its clause `writtenWhen`;
  `each: '<flags option>'`, written once a value as the instance role
  `<role>.<value>`. `method.superset` is every output any recipe writes;
  `outputsOf(method, params, {varAxis})` is one recipe's, in the slot of its gene
  axis (`raw.var`, `raw.varm` for a run on `raw.X`).
- **Summary lists** (`numbers`, with `length(params)`, a function of the recipe)
  and numbers answered only for some recipes; `compute.result`'s summary is one
  type a key across every method.
- **Diagnostics** name plots: `{id, title, plot, reads: {summary, elements,
  inputs, ranked?}, axes?, when?}`, a plot reading the result alone and only what
  it declares; a plot of points declares its `axes`
  ({ref}`compute-record-prepare-ui`); `notes(summary)` are its sentences. An
  output may declare `cellTotals` (each cell's total of the matrix read), which a
  median target is taken from.
- **References**: `scanpy` may be null or an `experimental.` function;
  `reference(params)` says what a method stands for where that is not one scanpy
  function (`{package, function}`, or a paper `{paper, words, call}`), and
  `referenceWords` writes it in the method's sentence, the recipe and the
  reference page.
- **Kernel parts**: `widths(resolved, shape)` for an output that is an array of
  rows; `marked(resolved, shape)` for a method that writes a gene selection (the
  most genes it marks, which a price reads instead of the values);
  `chain(resolved, shape, fed)` told which inputs the run makes and their widths;
  `reads`, outputs read into the page once the steps ran; `ended(made)`, values
  read that the method cannot compute from, which refuse the run; `examples`,
  the shapes the comparison and the determinism spec run.
- **The drift test walks a parameter grid** (`parameterGrid(method)`): each of a
  method's own options moved alone to each value its declaration names, each
  point resolved as a run resolves it. Over the grid every output written is in
  the superset and every superset output is written somewhere, an output with
  `when` is written by one recipe and not another, no recipe keeps `auto`, and
  the scanpy line calls what the recipe stands for. The same checks run on a
  method that uses every part (`tests/helpers/compute-example-method.mjs`) and on a
  broken copy of it.

**What a step says is said of the recipe that ran.** A Compute step's label
(`describe`), its scanpy line (`code`: the Computed details' *In scanpy* block
and `compute.result`'s `scanpy`), what it stands for (`reference`) and what it
cites (`cite`) all read one set of params, `define-method.js`
`resolvedParams(method, asked, recipe)`: the recipe's params (every Automatic
choice as it was taken, the total the values were normalized to) over the
options asked, over the method's defaults. Before a run (a declined
confirmation, a pending agent action, an outcome of null) the same function
gives the options asked, and an Automatic choice is said as one. A step's
outcome holds what it needs to be said again from its record alone: `resolved`,
the recipe's choices, numbers and lists (scalars and lists only, so the action's
result schema stays closed: `definitions/compute.js` `resolvedSchema`), kept by
the history beside `arrays`; `methods/index.js` `recipeOutcome(method, asked,
recipe)` is the one place the run and the golden generator take `resolved` and
`cite` from. The step's pseudocode line (`compute_pca()`) stays the options
asked: it is the call that replays the step, and a replay resolves Automatic the
same way on the same data. Gene selection's and PCA's labels name the values
they read ("Selected 4,000 genes by seurat dispersion of values normalized to
10,000 · log1p", "Computed PCA of values normalized to 2,471.5 · log1p", "… of
Pearson residuals", "… of the values as stored"); QC flags' label says its
mitochondrial outliers wherever the recipe flags them. A cite entry is `{text,
doi, when?}`, `when(params)` saying the recipes it applies to:
`define-method.js` `citesOf(method, params)` picks a recipe's, `methods/index.js`
`citeText` joins them with "; " (the outcome's `cite`, the methods text, the
pseudocode's `# Cite:`, the report) and `citeLines` gives them a line each. Gene
selection's flavour rows carry their papers (deviance Townes; Pearson residuals
Lause; seurat_v3 Stuart and Cleveland's loess; seurat Satija; cell_ranger Zheng),
PCA cites Lause et al. only for Pearson residuals, and neighbors cites Dong et
al. (NN-descent) only where the search is not exact.

**A kernel refuses by code.** A kernel throws `KernelRefusal(code, facts)`
(`kernels/refusal.js`, a `RangeError`, so the reference's `recipeAt` still reads
it as "this recipe is refused"); a method words each code in `refusals`, and the
plan (`resolve.js`) refuses the run with `refusalSentence(method, refusal)`. The
plan refuses a scope of no cells before any kernel is asked.
`kept-code-fingerprints-contract` holds that no module of a method's kept-code
closure holds a phrase of three words or more of any of its refusals, so
rewording a refusal remakes nothing kept.

**A kernel gives examples** (`examples`: small runs of the whole method, each
`{name, params, run(rng) → {shape, inputs}}`, `inputs` by role, drawn from
`numerics/rng.js` `makeStream(1)` and the numerics' example helpers):
seventeen over the seven methods. `tests/helpers/kernel-examples.mjs` turns an
example into a run's entry (`exampleEntry`), runs it through the page's engine
path (`runOnChain`: `runChain`, `openChain` on the pool, the fills, the outputs
read before the chain closes, `elements`, `summary`) and says it as digests
(`recordOf`); it imports only the app's modules, so Node and a page run the same
code. `compute-kernel-examples` (in `npm test`) holds every example to one record
in one thread with its units reversed and its matrix in blocks of 97 entries and
by genes, and on the page's pool on 2 and 3 workers on both transports;
`compute-determinism.spec` runs them in every engine (its `methods` section,
beside `runs` and the analyses' statistics) and `scripts/compare-determinism.mjs`
holds the engines to one result in each section. A method added without examples
fails by name; an example's edit moves the kernel's kept-code fingerprint, as a
program's does. The inline mirror refuses what the engine refuses: `computeInline`
refuses a handed array longer than its planned input (neighbors with `n_pcs` 5 of
9 columns, handed the whole latent, had run inline on 54,000 values read as
10,800 cells of 5 columns).

`tests/compute-methods-contract.test.mjs` walks `METHODS` and fails with one
sentence for each thing a method lacks: a kept kind that covers its kernel
and no words, its options' labels and help, its tips, its action as the
options derive it, a recipe it can say in words, a result of each structure
it writes in the golden history, its scanpy line, a validation test, a price
that never falls with the cells, its section of the reference and of the
guide, its data-guard class, and a row of the first-class matrix for each
structure; `compute-diagnostics-contract` names a diagnostic with no builder.
Adding a method is {ref}`adding-a-compute-method`.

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
| 2026-11-17 | A select, segmented or flags option keeps fixed choices; the data only says which it rules out (`unusable`) | A choice list made from the context loses the tool's enum, the reference's list and the drift test's grid: an agent could not name a flavour, and a flavour nobody checks could pass | Choices made from the data (apart from a select of the dataset's fields or pages) |
| 2026-11-17 | A family of an `each` output is expanded in its choices' order, whatever order the values were given in | One set of values is one list of outputs and one recipe | The order given |
| 2026-11-17 | Numbering is over the superset of keys | A set of keys moves as one whichever flavour or family runs; a QC run without `mt` on a file storing `pct_counts_mt` lands under the same number as one with it | Numbering the keys one recipe writes |
| 2026-11-17 | A name that does not move with its number is refused at definition (two probe bases must give two keys for every role); a key that would number for ever throws, naming the method, the output and the key | Numbering a stored key must always end; the guard catches what the probe cannot (a base that ignores numbers, a reserved usual key) | A loop with a cap |
| 2026-11-17 | Names are folded where the keys in use are built (`takenKeys`), not at the mount; reserved names are compared folded too | The mount keeps its exact "never takes a stored key" check, so a session restored onto a file whose keys differ only in letter case still shows its elements; each reserved name is a folder of the group it is written in, so `uns['Cellucid']` would be one folder with `uns['cellucid']` on macOS, Windows and a folding ZIP reader | Folding at the mount; reserved names compared exactly |
| 2026-11-17 | The reserved names live in a leaf with no imports (`data/anndata/reserved-names.js`), read by every module that writes or reads one | The `computed` code fingerprint covers the names rule; importing them from the reader's layout would pull its code into the closure, and before, four modules restated them | Constants in `priority-layout.js`; copies |
| 2026-11-17 | `_index` is reserved in every frame slot, whatever the frame's index is called | anndata refuses a column of that name when it writes a frame | Reserving the frame's own index name only |
| 2026-11-17 | A pushed embedding or graph follows the names rule of every computed key | Before, a push compared keys exactly and only against the mapping's candidates | A second rule for pushes |
| 2026-11-17 | `code(params)` gets the asked params with the recipe's over them; a paper reference names the call its code makes | A recipe holds no `cells` or `key_added`, and the resolved flavour is the one that ran; the drift test finds the call in the scanpy line as it finds `sc.<f>(` | The asked params alone |
| 2026-11-17 | `compute.result` has no version; `compute.remove` is version 2 (a result named by a modality's element or raw's gene axis) | A read records no step; a removal's parameter widened | A version for a read |
| 2026-11-17 | A method's title reads as it does inside a sentence ("gene selection") | The status line, the action's title and the guide put it in a sentence ("Needs gene selection") | Capitalised titles |
| 2026-11-17 | A computed result that a newer run takes a key of leaves whole, whatever its method: `decideKeys` names the results it displaces (`replaces`), and `withResult` drops each one with every element it presents; Undo brings it back whole | A result's keys are one set: a partial result left beside the new one would be wrong data under the dataset's names (a seurat_v3 `variances_norm` beside a deviance selection, a modularity of clusters that are gone), whichever method wrote it | A per-element replacement (the first build, which left two flavours' columns mixed); a same-method `leaves` list beside `replaces` (it needs the computed index to answer a result's method and still leaves another method's partial set) |
| 2026-11-18 | Every Compute method's kernel gives examples of whole runs, run in Node on the page's engine path and in every engine | A method added later without one fails by name, and its examples reach Node and every engine with no other edit; one runner for Node and the page means only where the arrays come from differs between the witness and a person's run | Examples only of programs; a runner of the test's own |
| 2026-11-18 | What a step says (its label, scanpy line, what it stands for and cites) is said of the recipe that ran, through one function (`resolvedParams`); the outcome carries `resolved` | `describe(params, outcome)` is the action layer's one interface for every action, and a step said again (for an agent under the data guard) needs nothing the step does not hold. The methods text never said the number every value was scaled to when Expression values was left at its default, and an Automatic choice was said as asked | The recorder passing the recipe; a label without the numbers |
| 2026-11-18 | A cite is of the recipes its `when` says | A gene selection cited every flavour's paper; PCA cited Pearson residuals' paper for log1p values | One citation a method |
| 2026-11-18 | A kernel refuses by a code, worded by its method; the plan refuses an empty scope | A refusal's words in the kernel's closure made every kept result again when reworded; the kernels kept their own copies of the zero-cell refusal | Words in the kernel; wrapping `kernel.resolve` (it made `method.kernel` another object than the kernel's export) |

### Measurements that justify it

Node 26.11.1, M1 Pro, 2026-11-15.

- **The agents' tools after wave 1.** Compute's fourteen tools take 18,633
  characters, 8.80 % over the other 189 tools (230,267 in all);
  {ref}`compute-record-prepare-ui` has the table. The registry's vocabulary
  alone (before any Prepare method) took them from 11,016 to 11,327 characters
  (`compute_result` +246 for `top`, `component` and the longer `result` pattern;
  `compute_remove` +31; `compute_price` +34). The figures below are wave 0's.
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
| A `{field, categories}` branch of `compute.price`'s option value | The cells have their own parameter, and the branch cost 300 characters a turn |
| `unusable` as a string on a choice | A string cannot depend on the data |
| Folding inside `decideKeys` from lists | `resolve.js` passes predicates; `takenKeys` folds the lists into them once |

### Known limits and open items

- **scanpy's Leiden was not run as a reference**: igraph and leidenalg are
  GPL and not in the test environment. Its `uns` record is taken from its
  documentation; the clusters are held to modularity (above, and
  {ref}`compute-record-numerics`).
- **Only the `umap` weighting of a neighbor graph and Euclidean distance**
  exist; scanpy's `gauss` weights and its other metrics do not.
- **A notebook pushes an embedding of 2 or 3 dimensions and a graph**, not a
  latent space: `obsm.latent` exists (PCA writes it), but no push action writes
  it ({ref}`compute-record-pool`).
- **A float parameter whose value is whole** (`resolution: 1`, `mt_percent: 8`)
  is written into a saved record as an int64 by the web copy and both packages,
  where scanpy writes `resolution` as a float: the dtype follows the value, not
  the option's kind. A typed scalar in the recipe's record would fix it in the
  three repositories.
- `geneAxisSlot` names a `var` column for a step left to Automatic on the mapped
  matrix's axis; a `mapping.set` step that changes `expression` and names
  `highly_variable` together names the column on the axis the mapping had before
  the step.
- **The kernels and their programs are in the page's bundles as well as the
  workers'**: the action catalog and the data guard read the methods.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a method is, and every method | `app/compute/methods/define-method.js` (`resolvedParams`, `citesOf`), `methods/index.js` (`recipeOutcome`, `citeText`, `citeLines`, `refusalSentence`), `methods/<id>.js`, `methods/shared.js`; `app/compute/kernels/refusal.js` (`KernelRefusal`) | `compute-methods-contract` (the parameter grid; `tests/helpers/compute-example-method.mjs`; what a step says is said of the recipe that ran; every recipe cites something, a cite with `when` is of some recipes and not all), `compute-registry-contract`, `kept-code-fingerprints-contract` (no refusal's words in a kept-code closure) |
| A kernel's examples | `app/compute/kernels/<id>.js` (`examples`), `tests/helpers/kernel-examples.mjs` | `compute-kernel-examples`, browser `compute-determinism.spec` with `scripts/compare-determinism.mjs` |
| A method's numbers | `app/compute/kernels/<id>.js` | `compute-validation-neighbors`, `compute-validation-umap`, `compute-validation-leiden` (against `tests/fixtures/compute/scanpy-records.json`, written by `scripts/generate-compute-fixtures.py`) |
| Structures, names, recipes, the chain | `app/compute/structures.js`, `keys.js`, `recipe.js`, `describe.js`, `chain.js`; `data/anndata/element-slots.js`, `reserved-names.js`, `write/names.js` | `compute-registry-contract`; `shared-files-contract` (the packages' copies of `computed-structures.json`) |
| The actions | `app/actions/definitions/compute.js`, `app/actions/schema.js` (`x-array`, `x-doc`) | `compute-methods-contract`, `action-reads-contract`, browser `action-catalog-coverage.spec` |
| The option kinds `cells`, `latent`, `graph`, `expression`, `labeling`, `genes`, `result` | `app/analysis/options/option-schema.js`, `render-options-form.js`; `utils/field-roles.js` | `analysis-options-schema-contract`, `field-roles` |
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

- **The elementary functions** are `numerics/det-math.js`: `exp`, `log`,
  `log1p`, `expm1`, `log2`, `log10`, `pow` and `cbrt` ported statement for
  statement from FreeBSD's msun, with exactly rounded operations only (no
  fused multiply-add); `exponentOf` (⌊log2 |x|⌋ read from the bits, subnormals
  included) and `powerOfTwo` (2^k exactly for every integer k); and
  `tablePow`, a table-driven power to float32 accuracy for a hot loop; and
  `expOfNonPositive`, `exp`'s bits for an argument at or below 0 at close to
  `Math.exp`'s cost (any other argument is answered by `exp` itself), for a hot
  loop such as the density plot's Gaussian kernel. det-math's `exp` costs about
  three times `Math.exp` in a loop because it reads the high word of a double it
  has just written; `expOfNonPositive` compares `x` with the doubles whose high
  words `exp` tests, takes the power of two from `TWO_POW`, and folds `exp`'s
  one-step reduction into the general one ({doc}`37_decisions_analysis` has the
  density plot's bound). The kernels, the app's statistics and its numeric
  decisions take every elementary function from here (below, "det-math
  everywhere").
- **The special functions** behind every p-value, once each, on det-math
  (`special.js`): `gammaLn` (Lanczos g = 7, nine terms; below ½ by Γ(z) =
  Γ(z + 1)/z, so no sine), the regularized incomplete gamma (`gammaQ`: series
  below x = a + 1, Lentz's continued fraction above) and beta
  (`betaRegularized`, with the exact complement, limma's signature and R
  `pbeta`'s tolerance), the tails of the normal, Student's t, χ² (with the
  Wilson–Hilferty `cbrt` approximation where the incomplete gamma does not
  converge) and F, and the polygamma functions with limma's `logmdigamma` and
  `trigammaInverse`. The copies in `app/analysis/operations/math-utils.js` and
  `stats/limma.js` are gone; every caller imports `special.js`.
- **Order statistics** once, for the kernels and the analyses
  (`order-stats.js`): the median selected in place (`medianInPlace`, Hoare's
  selection; the even case as numpy and R average), the median absolute
  deviation unscaled (`madOf`, scipy's `median_abs_deviation`) and scaled
  (`scaledMadOf`, each deviation divided by `Φ⁻¹(3/4)` before the median, as
  statsmodels does), numpy's linear quantile and percentile (`quantileLinear`,
  `percentileLinear`: R's type 7 with numpy's `_lerp`), and the order of keys
  from largest to smallest with NaN last and ties to the smaller position
  (`rankDescending`). The analyses' order statistics (signature scores,
  limma's `fitFDist` and spline knots, TMM's quartiles, pseudobulk's prior
  variance) read them; limma's `rMedian` and `rQuantile7` are gone.
- **Local regression** as netlib's dloess fits it with the direct surface
  (`loess.js` `loessFit`): one predictor, `q = min(n, ⌊n·span⌋)` neighbours,
  tricube weights, the least-squares solution through the Householder QR and
  the 3 × 3 SVD's pseudo-inverse, over any range of the points with the same
  bits (so a phase cuts the distinct x into units). Where dloess stops,
  Cellucid fits: fewer than `p + 1` neighbours widens the window, and every
  neighbour at x0 gives the mean of `y` there. It is the fit of Seurat v3's
  gene selection; dloess's AT&T notice is in the module's header. The fit and
  the QR it solves with work in the design, η and work their caller hands them
  (`loessFit`'s last arrays, the points at an offset of its arrays, its span
  and degree as numbers; `householderQr`'s one work), which `hvg-pass` lays in
  its scratch (`loessWork`), so a fit makes nothing: each point made its own QR
  arrays before, 6,916 arrays for 1,998 points, about 1.5 GB a seurat_v3 run on
  Suo, held by each worker until its collector came to them.
- **The expression transform's arithmetic** (`expression-values.js`): each
  cell's factor (`cellFactor`: `fround(sum / total)`, 0 for a total of 0, NaN
  for none) and a value in the transform (`transformValue`, and
  `transformRowsInto` / `transformEntriesInto` over arrays the caller owns,
  allocating nothing). `data/expression-transform.js` keeps the setting, its
  words and records and calls these; a kernel that writes the transform in
  line is held to `transformValue` over every count from 0 to 2^24.
- **A small symmetric eigen solver** (`linalg/sym-eigen.js`
  `symmetricEigen`): Householder tridiagonalisation and implicit QL with
  Wilkinson's shift (Wilkinson and Reinsch's `tred2`/`tql2`, as EISPACK
  publishes them; the statements follow JAMA's public-domain port), at most 30
  QL steps an eigenvalue, pairs ordered by falling value with ties by column,
  a vector's largest component made positive. It serves UMAP's start and
  PCA's Rayleigh–Ritz step, each working in one work it is handed
  (`symmetricEigen(matrix, n, work)` in `symmetricEigenWorkLength(n)` values:
  the matrix at its start, which the caller may build there, the reduction's
  transpose, the diagonals, the values at `symmetricEigenValuesAt(n)` and the
  order). The columns are ordered by insertion in
  the work, in the order the comparator sort gave (falling value, equal values
  by column); for a matrix with a value that is not finite, the comparator's
  order was each engine's own sort, and the new one is the same in every
  engine.
- **A thin QR decomposition** (`linalg/householder-qr.js` `householderQr`) by
  Householder reflections in column order, each norm by a scaled `hypot`
  (`r·√(1 + (s/r)²)`, `+ − × ÷` and `Math.sqrt` only, which every engine
  rounds the same way; `Math.hypot` is the engine's to choose), each sum in
  ascending row; a column zero below its diagonal keeps the identity as its
  reflector, and a matrix wider than tall is decomposed too. PCA's basis and
  the local regression use it, in one work their caller hands
  (`householderQrWorkLength` values, `Q` and `R` left at `householderQrQAt`
  and `householderQrRAt`): each reflector lies over its column of the working
  copy (it differs from the column only in its first entry, and no later step
  reads that column), and `Q` is formed row-major where it is answered, a
  reflector's products with every column it reflects summed at once in
  ascending row. Each column's sum and each entry's update are the operations
  they were, in the same order, so the bits are the same (65 matrices: random,
  a zero column, rank-deficient, integer, ±1, wider than tall, PCA's 4,000 ×
  60, fresh and in a reused work); the work is `2·rows·cols + min(rows, cols) +
  cols² + cols` values, 3.87 MB at Suo's PCA instead of 7.74 MB, and a
  decomposition at 4,000 × 60 takes 47 ms instead of 61 (Node, under load).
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
  handed over apart from its rows and counted once in its strength. Its labels
  are ordered by a counting sort by size over the clusters in the order of their
  first vertices, in scratch its iterations already hold: O(vertices +
  clusters), where a comparator sort made two arrays a resolution.
- **No program makes an array in a phase** ({ref}`compute-record-engine`): what
  made them went to declared scratch. Gene selection: `hvg-pass` `finish` a
  gene's sums over every slot (`geneSums`), `census` each slot's next place
  (`slotNext`), `order` its keys (`fitKey`; the genes sorted in place in their
  own output rows); `hvg-select` each batch's edges, bins and moments
  (`binOfGene`, `binEdges`, `binSize`, `binCentre`, `binSpread`, `binTotal`; the
  most edges a batch has is in the shape) and the combination's flags, keys,
  places and order. UMAP's start: the ranges' sums and the covariance, built in
  the eigen work's matrix (`sums`, `eigen`). QC: a row's sums of its largest
  values (`rowTopSum`), each group's next place (`next`). The neighbour search's
  recall merge has no scratch, so it walks the recalls in ascending order
  without a copy: each distinct value in turn with the cells that hold it, its
  share of the mean added once a cell (a recall is a share of a cell's `k` true
  neighbours, so there are at most `k + 1` values). No arithmetic changed order,
  and every order chosen is a total one, so every example of every program under
  every cut gives the digest it gave before, and 153 more runs against inputs
  the examples do not reach (Leiden on graphs of up to 3,000 vertices with many
  clusters of equal size, UMAP's start from 1 to 40 dimensions, the search's
  whole recall sample) gave the same bytes. `hvg-select` now refuses a number of
  bins that is not a whole number in its shape.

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
| 2026-11-15 | The expression transform's `log1p` is det-math's | The transform's float32 values did not change (0 of 76,777,216 outputs differ from `Math`'s in each engine), so it could move with nothing a person sees changing | Two logarithms for one transform |
| 2026-11-17 | The app's statistics and its numeric decisions use det-math (owner, 2026-11-16, "det-math everywhere"): the analyses (fold changes, density curves, TMM and log-CPM, Fisher, CLR and logit, the volcano's −log10, the composition order), the reader's decisions (the "not log1p" probe, the dictionary read, the read estimate and request count, the cost choice of a cell order, the eviction class, the spatial grid), the formats' exponents, colour generation, number formatting and ticks, the legend slider, the agents' vector-field numbers, the session varint and the timing fit. This replaces the decision of 2026-11-15 that the analyses' statistics stay on `Math` | Of 18,211 values the analyses answer on the scanpy and R fixtures, 942 to 962 differed in their bits between Chromium (or WebKit) and Firefox before, 9 between Chromium and WebKit; after, 0 between any two of Node, Chromium, Firefox and WebKit, and no printed value changed (Measurements) | `Math`'s functions, which each engine computes its own way |
| 2026-11-17 | What stays on `Math`, each for a reason: rendering (the GPU's own functions draw the pixels), camera and view geometry, the figure export's drawing and the colour-vision tables (quantised to 8 bits), a plot's label angle and the dot plot's dot size, gestures, tooling, `palettes.js`' generated colours (8-bit colours), and the three modules that mirror Plotly's own code operation for operation (`point-layout.js`, `plotly-box-statistics.js`, `plotly-violin-density.js`) | Nothing computed there is data; what is drawn must match the screen, and the Plotly mirrors are held bit for bit to what Plotly draws, which computes with `Math` | A `sin`/`cos`/`atan2`/`hypot` port; moving the mirrors and losing their identity with Plotly |
| 2026-11-17 | det-math gains `log2`, `log10`, `pow` and `cbrt` as msun's ports, and `exponentOf` and `powerOfTwo` of its own | Every function of the module then has one witness (the C) and one accuracy claim (msun's). `Math.floor(Math.log2(x))` is wrong where an engine's `log2` rounds up to an integer just below a power of two, and an integer bit length loses the exponent of a fraction: the bits give ⌊log2 \|x\|⌋ exactly | New code of our own for the logarithms; a logarithm for an exponent |
| 2026-11-17 | An integer power of two stays `2 ** k`; a decade of the ticks stays ``Number(`1e${k}`)``; an integer power of ten elsewhere is `pow(10, e)` for 0 ≤ e ≤ 22 and `1 / pow(10, −e)` below | `2 ** k` is exact in every engine (no difference on 1,048,576 exponents in four engines); a decimal literal is parsed correctly rounded; msun's `pow(10, k)` is one ulp off at 29 positive and 35 negative k | `powerOfTwo` everywhere; `pow(10, k)` for every decade |
| 2026-11-17 | One incomplete beta and one t p-value, with limma's signature and R's tolerance | Two copies had two tolerances (100 steps and 1e-10; 100,000 steps and exact); the looser made Welch p-values a few 1e-10 off | Keep both |
| 2026-11-17 | No normal approximation of a t tail above 400,000 degrees of freedom | R 4.5.3's `pt` gives the incomplete beta's value there; the approximation is off by 2.7e-6 relative at t = 20 and a million degrees of freedom, where the continued fraction is within 3e-13 | R's former rule, which limma's code followed |
| 2026-11-17 | From a shape of 12 the fronts e^−x x^a/Γ(a) and x^a y^b/B(a, b) take their log-gammas through Stirling's form and its remainder, and the larger of x and its complement takes its logarithm as `log1p` of minus the smaller | The difference of two Lanczos log-gammas near a ln a kept an absolute error near a ln a · 2^−52 (the incomplete gamma at a = 1e5 was 1.4e-10 off, a t p-value at 400,000 degrees of freedom 1.5e-9); now 4e-13 and 1.3e-11 | Lanczos log-gammas subtracted; x as given |
| 2026-11-17 | The vector field's heading compares \|y\| with \|x\| · tan(π/8) | An eighth of a turn needs no angle, so no `atan2` port; held against the nearest compass direction at 30,000 angles and lengths | An `atan2` port |
| 2026-11-17 | The small eigen problem is solved by `tred2`/`tql2`, not cyclic Jacobi | 8 to 12 times faster at the Rayleigh–Ritz sizes (300 to 540 rows) and as accurate or more on twelve constructed spectra; the one pair where Jacobi's vector is closer lies three orders of magnitude inside the bound both solvers meet and is one no result relies on (Measurements) | Cyclic Jacobi |
| 2026-11-17 | numpy's interpolation for the one linear quantile; a quantile takes a probability and a percentile is the quantile at q / 100 | R writes type 7 as `(1 − h)·a + h·b`, numpy as `_lerp`; they can differ in the last bit, and the Prepare methods follow scanpy. limma's knots are a probability, and a percent would add a rounding R does not make | Two quantiles; a percentile-only function |
| 2026-11-17 | The local regression's window is found by a bisection on signed differences; `Qᵀη` from the explicit `Q` | Squared distances are not monotone once the window's far end passes x0 among tied values (a draft chose a window without x0); a fourth column for `η` cost a fourth norm and reflector (25 % of the fit) | Squares compared; `η` as a column of the QR |
| 2026-11-17 | The transform's arithmetic is one module of two functions (rows from a position, values at their own positions) in `numerics/` | A kernel and the page then compute a value by one statement; a whole gene, a gene's entries and a cell subset's block are those two loops | The arithmetic in `data/` where no kernel may import it; three functions writing one loop twice |
| 2026-11-17 | Reference fixtures also come from SciPy (the special functions), scikit-misc (dloess's direct surface), statsmodels and pandas, all in one pinned reference environment that holds no GPL package | Each reference is the permissive implementation of what a function stands for; one environment keeps every generator's versions in step ({ref}`compute-record-prepare`) | A fixture written by GPL code |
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
| 2026-11-15 | One Leiden resolution runs on one worker | A resolution is one worker's work from its first move to its last: more workers than resolutions would wait. (Its 205 MiB of scratch at the 561,947-cell graph is counted, since 2026-11-19, only on a worker that runs a resolution.) | A gang planned and priced for work one member does |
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

**The six functions det-math gained** (2026-11-17, load 5 to 8): 0 of 8,000,000
inputs a function differ from msun for each of `exp`, `log`, `log1p`, `expm1`,
`log2`, `log10`, `pow` and `cbrt` (the C built on the host without fused
operations). Against the truth computed in integers (6,000 draws a function over
the app's ranges): worst `log2` 0.649 ulp, `log10` 0.645, `cbrt` 0.657, `pow`
0.775. `log2(2^k) = k` exactly for every k from −1074 to 1023, `log10(10^k) = k`
for k = 0…22, `cbrt(k³) = k`, `pow` exact for an integer power of an integer when
the double holds it. msun's `pow(10, k)` is within one ulp but not always
correctly rounded above 10^22: 29 of the 286 exponents 23…308 and 35 of the 323
negative ones (among them k = −5, −11, −17, −20, −21) are one ulp off. Cost a
call, det-math / `Math`, ns (the median of 7 runs of 2^20 calls; load 5.0 to
7.9):

| Function | Chromium | Firefox | WebKit | Node |
| --- | --- | --- | --- | --- |
| `log2` | 26.6 / 11.0 | 34.3 / 6.7 | 11.4 / 8.6 | 11.9 / 16.0 |
| `log10` | 10.8 / 11.0 | 38.2 / 10.5 | 11.4 / 8.6 | 20.8 / 22.4 |
| `cbrt` | 39.4 / 15.4 | 47.7 / 5.7 | 36.2 / 8.6 | 40.9 / 16.0 |
| `pow` | 94.9 / 33.3 | 141.1 / 19.1 | 104.9 / 15.3 | 95.8 / 34.0 |
| `exponentOf` (against `⌊log2 \|x\|⌋`) | 8.3 / 10.9 | 7.6 / 7.6 | 3.8 / 6.7 | 3.1 / 15.4 |
| `powerOfTwo` (against `2 ** k`) | 16.0 / 23.9 | 6.7 / 18.1 | 5.7 / 23.8 | 17.1 / 23.9 |

Of the same 2^20 inputs, the engine's `Math` answered otherwise than msun in
Chromium for `log2` 1,108, `log10` 514, `cbrt` 87,577, `pow` 96,234; in WebKit
1,130, 525, 125,876 and 96,404; in Firefox 0 for every one-argument function and
96,234 for `pow`. det-math's outputs have one digest in all four. None of the
call sites is a loop over the matrix's entries (`pow` is per gene, per tick, per
colour or once a plot).

**det-math everywhere: the analyses' values before and after** (18,211 values
of the analyses' entry points on the scanpy fixture, the composition cases, the
seven limma cases and drawn inputs of the Detailed view's tests and the density
curves; load 18.6–19.7 before, 6.6–6.8 after):

| Run | Values whose bits differ | Differ printed to 6 figures | Differ printed as a p-value |
| --- | --- | --- | --- |
| Before, Chromium against Firefox | 942 | 0 | 0 |
| Before, Chromium against WebKit | 9 | 0 | 0 |
| After, any two of Node, Chromium, Firefox, WebKit | 0 | 0 | 0 |
| Before against after, Chromium / WebKit | 5,660 | 0 | 0 |
| Before against after, Firefox / Node | 5,430 / 5,461 | 0 | 0 |

The largest relative change is 9.8e-11 (a p-value the 100-step incomplete beta
had left short); most values change through the special functions, which is why
Firefox, whose `Math` already equals msun, changes as much as the others. The
special functions are within 1e-12 relative of SciPy 1.16.3 for shapes up to
1,000 (1,800 rows); near the turning point the continued fraction keeps about
shape · 2^−52 (1.3e-11 at 400,000 degrees of freedom, 3e-9 at 1e8, against R
4.5.3). A t p-value costs 446 → 974 ns at 2–100 degrees of freedom and 187 → 312
ns at 1e4–2e6 (Node, load 20): a marker run of 1.5 million p-values costs about
0.2 to 0.8 s more CPU, spread over the analysis workers.

**The eigen solver** (twelve constructed matrices, `Q·diag(λ)·Qᵀ` built with
`+ − × ÷` and `sqrt` only so every engine starts from the same bits: n = 50,
300, 420, 540; a power-law spectrum, a numerically rank-deficient one falling to
1e-14 of the first value, the top 50 values in close pairs; Node and the three
engines, load 7–11). `tql2` gives a prototype's bits exactly; residual
`‖AV − VΛ‖/‖A‖` 1.2e-15 to 7.0e-15 against Jacobi's 2.0e-15 to 1.5e-13; top-50
eigenvalues 1.1e-17 to 1.2e-14 against 1.8e-15 to 1.8e-13 relative to the
largest; top-50 vectors equal or better in eleven cases of twelve (the twelfth,
the rank-deficient spectrum at 540 rows, pair 47 at 1.7e-10 of the largest value
with a gap of 1.4e-11: 2.0e-13 against 9.5e-15, both three orders inside the
perturbation bound of 1.3e-10). Speed: 0.38–0.44 s against 4.2–4.6 s at 540 rows
in Node (WebKit 0.31–0.33 s, Firefox 0.47–0.50, Chromium 0.41–0.45); at most 6
QL steps an eigenvalue. Both solvers give the same bits in four engines. UMAP's
start changed in its last bits (still within 2e-5 of umap-learn's reference
start), so every kept UMAP result was made again once.

**The local regression** (30,000 points, 28,803 distinct x, span 0.3, degree 2;
Node, load 8–12): 23.9 s on one thread (828 µs a distinct x), 12.4 s on 2
workers, 6.2 on 4, 3.9 on 8, every count the same bytes; scikit-misc's direct
surface (Fortran, one thread) 9.3 s, its interpolated surface (scanpy's default)
0.01 s. Against scikit-misc's direct fit: worst relative difference 1.4e-11 at
that size, 6.4e-13 on the committed reference. A prototype QR that forms no `Q`
and takes the norm as a plain sum of squares ran the fit in 10.0 s.

**The transform written in line**: every count 0 … 2^24 against 372 distinct
factors (64 totals in a geometric grid, two targets and their float32
neighbours), both in-line forms against `transformValue`: 12,482,249,448
comparisons, 0 differences (153.8 s on 2 threads, load 4.6–7.0). The old and the
new transform over 200,000 cells, dense, as entries, as rows and as a block: 0
values differ.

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
| QL rotations on two columns of the reduction's matrix | They run on the rows of its transpose instead, in memory order: the same arithmetic, about 7 % faster at 540 rows |
| The first cross-engine test matrices of the eigen solver, made with `Math.log`, `Math.cos` and `**` | Their bits differ between engines, so the digests compared different inputs |
| `η` as a fourth column of the local regression's QR | 25 % slower than three columns and a product with `Q` |
| A QR without `Q` private to the local regression | 2.4 times faster, but a second Householder implementation; the speed belongs in `householder-qr.js` (Known limits) |
| R's normal approximation of a t tail above 400,000 degrees of freedom | R itself no longer takes it, and it is the worse of the two above t ≈ 3 |
| A switch between the continued fraction and the approximation by an error model | Two methods and a boundary for an error no printed value shows |
| The transform's agreement case over 4,096 totals in the core tests | 5.6 s of the core run for what a script shows over every count; 256 totals in the core run |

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
- **`pow` is "nearly rounded"**, as msun states: within one ulp, not correctly
  rounded (the powers of ten above). `exponentOf` and `powerOfTwo` are not
  msun's and have no C witness; they are held to the bits and to exact powers
  of two.
- **The continued fraction's error at a large shape near the turning point**
  grows with the shape (above); TOMS 708's BGRAT would remove it for t
  p-values at millions of degrees of freedom.
- **`⌊log10 x⌋` by `Math.floor(log10(x))`** (ticks, `tickFigures`, the
  eviction class) is the same in every engine now, but a value just under a
  power of ten whose logarithm rounds up takes the next decade, as it did.
- **The local regression's direct fit is O(n²·span)**: about 4 s on eight
  workers at 30,000 non-constant genes, 24 s on one. A `householderQr` with a
  plain-sum norm (scaled by a power of two only when a column's largest entry
  is outside 2^±400, which is exact) and an entry that returns `R` and `Qᵀb`
  without forming `Q` would bring it to about 1.7 s and 10 s, and speed PCA's
  block QR the same way.
- The local regression's bits follow the order of tied points (the caller
  fixes it: gene selection sorts by x, ties by gene index); values agree within
  1e-13 whatever the order.
- Kept data this made again: {ref}`compute-record-store`, Known limits.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The elementary functions | `numerics/det-math.js` | `numerics-det-math` (reference vectors from `scripts/generate-det-math-reference.mjs`; truth in integers, `tests/helpers/exact-functions.mjs`) |
| The eigen solver, the QR decomposition | `numerics/linalg/sym-eigen.js`, `householder-qr.js` | `numerics-linalg` |
| The special functions | `numerics/special.js` | `numerics-special` (SciPy reference from `scripts/generate-special-reference.py`; R's own values written in the test) |
| Order statistics | `numerics/order-stats.js` | `numerics-order-stats` |
| The local regression | `numerics/loess.js` | `numerics-loess` (`tests/fixtures/numerics/loess-reference.json`, from `scripts/generate-loess-reference.py`) |
| The expression transform's arithmetic | `numerics/expression-values.js`; `data/expression-transform.js` (the setting) | `expression-transform` (and `scripts/measure-transform-inline.mjs` over every count) |
| The graph's weights | `numerics/programs/fuzzy-graph.js`, `graph-input.js` | `numerics-graph` (fixture `tests/fixtures/numerics/graph-reference.json`, from `scripts/generate-numerics-fixtures.py`) |
| The layout | `numerics/programs/umap-layout.js` | `numerics-umap` (`tests/helpers/layout-quality.mjs`) |
| Leiden | `numerics/programs/leiden.js` | `numerics-leiden` (`tests/helpers/cluster-quality.mjs`) |
| Every program, every executor | `numerics/programs/index.js` (`loadProgram`, `loadPrograms`) | `numerics-programs` (each example under the cut that leads each way it is read, and the program's first cut held resident), `numerics-programs-sweep` (every other cut); browser `compute-determinism.spec` with `node scripts/compare-determinism.mjs` |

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
`tests/helpers/neighbors-twin.mjs` is the same kernels in JavaScript, summing
in the kernels' SIMD lane order: the oracle the binaries are compared with
bit for bit, which lives with the tests and is never a run-time path.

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
| The kernels and their twin | `scripts/wasm-numerics/neighbors.c`, `tests/helpers/neighbors-twin.mjs`, `assets/wasm/numerics.wasm`, `numerics64.wasm` | `numerics-neighbors` (the 64-bit module against the 32-bit one, the modules against a rebuild), `numerics-programs` (the binaries against the twin) |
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
WebAssembly memory), which the gang's first member makes and posts to each
other member over a port of its own that the page makes and hands both ends
of (`gang.js`, `holders`; `member.js` `homeOf`); members take units from a
shared counter and meet at a barrier after each phase call (`control.js`).
On any other page (a notebook frame can never be isolated) each member makes
and holds an arena of its own on buffers handed over: after a call each
member sends the bytes of the ranges it wrote round the gang once, in pieces
of at most 1 MiB (`handoff.js` `PASSED_PIECE_BYTES`), each in a buffer of
exactly its length, and an output's ranges go to the first member only. What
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
working set, {doc}`27_decisions_memory_model`). After a chain whose steps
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
`estimated`; never measured, the rate the program states, divided among the
workers, `estimated`. A program's stated rate of a phase is the nanoseconds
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
one whose idle workers ended) is the run's to make: all of it, what the
pool's latest start took, or 4.5 ms a worker before any
(`STATED_WORKER_START_MS`, measured from the bundle, where a worker is one
file). A start under way (the pool's own, or a gang's, whose workers a
chain's close ends to give its arena back and starts again in their place)
counts for what is left of it when the chain opens: what such a start took
last, less the time since this one began, less what the run spends before it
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
step `['gather', name]`, which posts each member's parts to it for a
scattered call (`numerics/program.js` `EXCHANGES`, the one exchange). Nothing
makes the parts visible to every member. On shared memory a gather costs
nothing (every call ends at a barrier).

Blocks reach the gang by one protocol on both transports. The filler (the
reader worker, or `fillStream` from blocks a thread holds) posts each block in
pieces of 1 MiB of whole elements, then its head (`openStreamWriter` →
`target.deliver`), and the page passes each on as it passes a member's message
(transferred, held by nothing):

- **Shared memory.** The first member copies the pieces into the block's slot
  and stores that the block is ready (`control.js` `readyBlock`), which the
  other members wait for in timed waits that look at a stop and at lending. The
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
comes first: what is under way is then at most the stream's slots. A pass reads one block ahead (`READ_AHEAD` = 2, `numerics/engine/handoff.js`;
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
hold every block of one traversal (`numerics/program.js` `isResident`). The
filler then writes the first traversal only, a call of a later traversal reads
the block its first traversal left in the same slot (`heldBlockOf`), and each
executor writes the slot head's traversal word before the call's units run.
Handed over, a member keeps its share of every block of a resident stream and
the first member posts no release. The decision is the page's plan
(`kernel-run.js` `planFor` → `residentPlan`): the workers are chosen as before,
then each stream a step reads on more than one traversal is given a whole
traversal of slots if the chain, every copy of the stream counted where it is
held (the one copy in the shared arena; every member's shares handed over,
`chain.js` `streamBytes`), still fits the room (the memory model's allowance
less the rest of the working set) **on the same workers and in the same memory
kind**; the stream that saves the most re-read blocks is tried first. The room
is the one bound (the owner's "only when it fits"). The price says which way the
run goes (`residentBytes`, already in `peakBytes`; each step's `reads`). Nothing
of a held stream reaches the computed store.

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
union over the phases that read the stream (`streamSharesOf`). The filler cuts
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
member makes a slot's head with that slot's first block.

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
  that owns it, which stay with their writer, and is 0 for a phase whose units
  write scattered elements (said of the phase, `writes: 'scattered'`) and for
  one that overwrites its block.

Which members can run a unit of a phase is known before the run
(`numerics/engine/scratch.js`): on shared memory a call of `U` units is taken by
the first `min(U, members)` members, so a one-unit phase (a decomposition, an
eigen problem) runs on member 0 in every call; on handed-over buffers a
scattered call runs on member 0, a call that overwrites its block on every
member, a weighed phase anywhere, any other phase on the same members in every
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
the plan counts two calls of the phase that sends the most, and every buffer
the work states a gather of, once. A run of exchanges of owned state names a
buffer once (`startPlan` refuses a second). The pieces a member is fed (`feedBytesOf`): of each input fed over a
port, as many pieces as the receiver lets be under way, and handed over as much
again in the pieces member 0 sends on down the gang. The arrays a member holds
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
  a stream's block answer at once unless the worker is lent (`control.js`
  `arrive`, `awaitBlock`), and their views of the partials are made once a
  phase; a call's scratch views are taken without a closure each call;
  `numerics/program.js` `unitReadOf` checks a unit's read without copying it.
- On handed-over buffers what the units of a call write is gathered in two lists
  the member keeps for its run (`layout.js` `unitWritesInto`, `RangeList`,
  `WrittenRanges`), which join their ranges in place and, full, send what they
  hold on before the call is through (`Mesh` `sendRing`, `sendKeep`), so a list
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
  and each program's own (PCA's `runFirst`, fuzzy-graph's `rangeFirst`,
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
  `recall`, neighbor-exact's `search`, fuzzy-graph's `inCount` and `inFill`,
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
  hvg-pass's census sorts each slot's run in place; seurat_v3's order is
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
(`member.js` `foldHanded`, `Mesh` `tileOf`; `numerics/program.js` `foldTileOf` answers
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
| 2026-11-15 | A chain on handed-over buffers is closed by ending its workers (on both transports since 2026-11-18, below) | It is the one sure way to give their arenas back; it costs 60 to 240 ms | A release message that leaves the memory to each worker's collector |
| 2026-11-15 | A held worker is never replaced or retired; a cancelled task on one comes back at the next checkpoint | On a page that shares no memory it holds its part of the run | The pool's idle rule applied to a member |
| 2026-11-15 | The worker count follows the page's frames, by the frame budget over the longest wait for a frame | Frames grew about as the workers did (Firefox on handed-over buffers over ports: 142 to 175 ms at 6 workers, 92 at 5, 108 to 117 at 4, 33 to 43 at 2 or 3). Lowering by one worker a chain from the pool's size did nothing while the search's own cap of 6 was under it, and needed four chains to settle | A worker count by engine name; one worker fewer a chain |
| 2026-11-15 | A raise that the next chain takes back doubles the wait before the next raise | A machine that holds only so many workers is asked for one more ever more rarely | A probe every other chain for ever |
| 2026-11-15 | Rates are stated by a program until a machine has run it, for each transport (`rates: {shared, handed}`, `numerics/program.js` `TRANSPORTS`; one code path reads them, `kernel-run.js` `stepTime`), as the middle of the three engines (what a stated rate is: the row of 2026-11-19 below) | A first run needs a price. The first build stated one number a phase, the slowest engine's shared-memory figure: it priced a first UMAP step on shared memory at 2.1 to 2.7 times its time (70.7 s said, 26.4 to 33.3 s taken in Chromium and WebKit) and neighbors on handed-over buffers at about half. A single UMAP price within a factor of 2 of every record would have to lie between 41.8 and 52.8 s, with no margin at either end, so each transport has its own. Restated from 32 records, every first price is 0.59 to 1.44 of the time taken ({ref}`compute-record-run`). The machine's own rates replace them from its first run | No price before the first run; one number for both transports; the slowest engine's shared figure for both |
| 2026-11-15 | Measured rates are kept by worker count | The frame rule changes the workers between runs, and a phase does not scale linearly on every transport. Kept as worker-time and divided by the next count, a UMAP after a run that lowered the gang from 8 to 3 was priced at 8/3 of what was measured (176.5 s said in Firefox, 115.5 s in WebKit, against steps of 83.6 s and 55.6 s on 8 workers). A count that never ran now says it is an estimate | One rate a phase as worker-time; a scaling curve stated in code (a number of one machine and transport) |
| 2026-11-15 | On handed-over buffers a gang's bytes go through the page, in every engine | Firefox routes a message between two workers of one page through its parent process, on the thread that also sends the page its frame ticks: over ports six workers exchanging 5.6 GB took 2,733 to 2,882 ms with frames of 100 to 116 ms; passed on by the page 788 to 856 ms with frames of 18 to 36 ms. Chromium and WebKit are equal or faster by the page ({ref}`compute-record-frames`). One path for all engines | Ports between members; a path by engine; a hub worker with the members as its children (the pool's workers are the page's) |
| 2026-11-15 | No measurement of the page's memory is taken while a computation's shared memory lives | The browser counts a shared buffer once in every thread that holds it: it reported 5 to 9 GB for searches that held 0.7 to 1.6 GB on 8 workers, and the excess would trim every cache | Sampling during a shared run |
| 2026-11-15 | No buffer size is assumed | The largest `ArrayBuffer` an engine grants has changed between builds ({doc}`27_decisions_memory_model`); the engine is asked, and an array it refuses is made in a WebAssembly memory, a 64-bit one past 2^32 bytes | A constant for an engine's largest buffer |
| 2026-11-15 | Nothing is refused for its size | A price names a `limit` (the memory the page may use; a 64-bit memory the browser lacks) and the run stays the person's to start; an allocation the engine refuses is the limit | A cap on cells |
| 2026-11-16 | A program may declare a streamed input, delivered in blocks during a phase into fixed slots; one protocol change, the same for both transports | A pass reads a matrix far larger than any arena would hold whole, and the engine already runs phases on both transports | A page-side pass driver; the matrix copied into the arena |
| 2026-11-16 | A stream call's partials are integer counters, checked at run time in every executor | A float merged once a block would depend on where the blocks are cut, and the cut follows memory | Float partials on stream calls |
| 2026-11-16 | The rule "every input and output at scope rows" is held by the comparison | Output lengths and bytes must be equal under every cut, orientation and slot count; a static check cannot see a row space | A static check |
| 2026-11-17 | On handed-over buffers every block goes to every member (replaced on 2026-11-18: each member its share, below); two slots of 2^21 entries (16 MiB) | No frame passed 50 ms in any delivery measured; the relay of the blocks costs 3 to 9 % of a traversal with work. A third slot was faster in no engine; 64 MiB slots were 2 to 3 times slower everywhere, and 4 MiB slots quadruple the calls for at most 30 ms | A relay by owner; three slots; 4 or 64 MiB |
| 2026-11-17 | The slot count is the run's, not the program's | It changes no float, the comparison varies it, and a resident stream is then a choice of the plan | A `slots` field in a program |
| 2026-11-17 | Handed-over runs by cells keep every member (no cap at 2) | With PCA's real kernels two members is the slowest choice in every engine (1.9 times six members in Chromium); the exchange of per-row state is 2 to 23 % of a run, not a quarter of a step as a stand-in had suggested | A lowering `workers` hook for cell-major programs |
| 2026-11-17 | No core budget during a pass: the gang keeps its size (cores − 2) and the decoders theirs | Over six (engine, source) cells of a PCA prototype, every worker and every decoder had the smallest worst case against each cell's best (+17 %), the rule's default of 6 workers and 2 decoders the largest (+80 %, Firefox on the 10x `.h5`); oversubscribing cost no frames in Chromium and Firefox (17 to 25 ms longest) | `W + D ≤ cores − 2`; a decode lease |
| 2026-11-17 | A stream read on more than one traversal is held resident only when it fits: the room the plan has on the same workers and memory kind holds one traversal (owner, 2026-11-17: "only when it fits") | Re-reading is 40 to 75 % of PCA's time on most sources and engines; holding the selected entries costs about 8 bytes an entry for the run's length | A stream always held; a threshold constant; trading workers for residency |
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
| 2026-11-21 | A unit is awaited only when it lent its worker; a full range list is sent on before the call is through | A promise is made only every `LEND_EVERY_MS` at most, so a member answers its messages as before, in the same bytes. A call's units may write more ranges apart than any bound the plan knows (PCA's `foldP` writes one range a row of `T`), so a list that could grow would hold what no plan counts | A list that grows with the call's ranges |
| 2026-11-21 | The scale spec reads the footprint once it has settled, and keeps the reading at once beside it | WebKit's allocator reuses a freed arena's pages and returns them about half a second later: four workers holding a 1 GiB buffer ended, then a worker that wrote a new 1 GiB buffer at once, left the footprint at 1.05 GiB, not 2.1; Web Locks held by the workers are granted 1 to 3 ms after `terminate()`, before the memory goes | Waiting for the workers' Web Locks before the chain's memory is let go |
| 2026-11-21 | A fold's tile is its message and nothing else, and only the last member posts at a fold call's end | A handed PCA on Suo passes about 54,000 messages through the page, 43,000 of them fold tiles of 1.4 KiB, and a member that holds its arena keeps each one it receives. In Node a middle member allocated 3.75 KB a tile before, about 2.5 KB after, against 1.1 KB that receiving and posting such a message costs a thread that does nothing else. The finished tiles reach the last member only after every member before it, so they prove every member is through: the others' empty partials to each peer ((members − 1)² messages a call) went. Same bytes | Batching a fold alone's tiles (it would wait a batch at each of its seven hops and lose the pipeline the fold is built on) |
| 2026-11-21 | A fold's unit makes nothing; fold calls over tiles apart flow on, their tiles passed in `4 × (members − 1)` groups a hop; a call that sends nothing is two messages a peer, merged by member 0 | In WebKit (macOS `heap`, the system allocator) two thirds of a handed PCA's growth was two arrays a run of `genes`' unit, which runs once a tile (about two million runs): 91 to 99 bytes a run in JavaScriptCore's shell, 1.8 after; V8 removes such arrays, so no count in Node shows them. The rest was messages: 21,975 a PCA before, 14,373 after (8 members, by genes, 50,000 × 1,000), the same 646 MB passed in the same time. A group of B tiles makes the last member start (members − 1) × B tiles late, which a call alone pays and flowing on hides; `2 × (members − 1)` groups would make a stream's blocks free half a call later. Member 0 knows every member is through a call only once it has collected it, which with flow-on comes after it starts the next block, so the last member frees the blocks. Member 0's merge is byte for byte the one every member made | Groups without flow-on (every group size slower; a whole call as one message three times slower); `2 × (members − 1)` groups |
| 2026-11-21 | Every range a unit reads is two numbers; what a phase declares (`writes`, `reads`, `tile`) is told to a sink the executor keeps for the run and answers nothing | A unit may write several ranges of several buffers, so ranges answered as numbers would take a function a buffer and an index; a sink takes one call a range and checks it as it is told, and the read and the tile tell theirs to the same kind of kept object, so every declaration has one form. JavaScriptCore's interpreter counted 79 of 92 phases and 86 of 92 declarations making more than 8 bytes a unit run, most of it one destructured range (96 bytes) | Ranges answered as arrays; declarations answered as numbers through a function a buffer |
| 2026-11-21 | A long unit runs in steps (`AGAIN`, `c.step`), and a generator unit is refused when its program is defined | A generator is the language's suspension and makes an object each time it is resumed (about 33,000 a neighbor search on Suo, each held by a member that collects nothing); a step keeps the checkpoint where it was, and a unit that must remember more than `c.step` says (leiden) keeps it in its scratch, which no other unit uses before it is through | Generator units |
| 2026-11-21 | The solvers' works are flat, and the sorts the programs take are one allocation-free introsort in `order-stats.js` | One scratch buffer a solver, with offsets computed from the problem's size, keeps a program's declaration as it was (`qr`, `eigen`, `loessWork`) and makes no view. The introsort's order is a total one, so its answer is the engine's sort's and the comparator's (checked on random data with NaN, −0, +0 and ties) and the same in every engine | A view a part of the work; a comparator sort over a view |
| 2026-11-21 | The CI check of "a unit makes nothing" is the sweep's watch (`madeWhile`), in Node; no JavaScriptCore check | No engine's CI runner both keeps and counts such allocations: V8 removes them when it optimizes and boxes doubles when it does not; JavaScriptCore's interpreter counts them, but only in a debug log with no stable format, with one-time counts of 100 to 300 KB, and on macOS alone. The watch fails on the programs as they were and passes now; an object literal or a closure no script sees made, and the rule, the review and the survey hold those | A JavaScriptCore check in CI |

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
  ("30 runs: one result in chromium, firefox, webkit"). Since 2026-11-18 it is
  three tests, each writing one section of the engine's record (`runs`: every
  program's examples; `methods`: every kernel example run whole, one worker and
  eight, both transports, workers from the sources and from the bundle;
  `analyses`: the analyses' statistics on fixed inputs, 18,211 values in 12
  areas), so a failure in one hides none of the others and no test passes the
  90-second bound (one test of all three took 1.5 minutes in Firefox): "65
  runs, 17 methods, 12 analyses: one result in chromium, firefox, webkit"
  (Chromium 37.9 s, Firefox 1.4 min, WebKit 40.3 s for the three).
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
declarations made once) on gangs of 1 and 3 over both transports, after three
warm runs, and holds what the members' heaps allocate (V8's
`total_allocated_bytes`, the members' clock stopped) to 128 bytes a unit:
before the change 276 to 439 bytes a unit on shared memory and 1,648 to 1,674
handed over, after it 3 to 43. `toy-units` is one of the compared toys, so a
member that sends its lists on early is compared byte for byte with one thread,
on 1 to 8 workers over both transports.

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
fuzzy-graph's `inFill` ran away), and the slope is taken between 2 and 2 + X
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
the fuzzy graph inline on 150,000 cells (18.9–19.1 s and 1.36–1.38 s before and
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
| Measuring JavaScriptCore's allocations in its shell for a contract | Its heap-size functions do not count small allocations; the Node contract counts V8's, with the clock stopped (Node's `performance.now()` allocates each answer) and after three warm runs (V8 boxes the numbers of code it has not optimized yet) |
| A WebAssembly memory as the arena, to leave WebKit's allocator | WebKit holds it too (2.25 GB of 2.8 after the first round) |
| A test holding a member's allocation a tile against Node's cost of a message | The margin between before and after (2.6 KB and 1.3 KB above that cost) is too narrow for a bar that is not fitted; the message-count contract holds the change |
| A fold call's tiles in groups without flow-on | Every group size slower (Node, 8 members, by-genes PCA 50,000 × 1,000), the whole call as one message three times slower |
| The survey's slope from no extra run | It counts the VM's one-time keep on a code path's first extra run (100 to 300 KB) as a unit's |
| Sorting a range by filling the rest of the array with +Infinity and sorting the whole | One implementation for every range is simpler, and the whole array still goes to the engine's sort |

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
  counted (one per unit, small). The count of fed pieces assumes the members
  keep up with the pieces member 0 sends down the gang; nothing holds those
  pieces back.
- **The memory model counts each member's whole arena.** A member on
  handed-over buffers never touches the other members' parts of owned state
  (Ỹ: 7/8 of 259 MiB at Suo) nor the outputs (member 0 holds them), so the
  browser's resident memory is below the count by up to that. A gather of all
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

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a program is, and its checks | `numerics/program.js`, `numerics/rng.js` | `numerics-engine-contract` (toy programs: a malformed program refused by name, the write guard, the reversed order, a stop, a unit that throws, both transports, progress, the random numbers) |
| The executors, the layout, the chain, the handoff | `numerics/engine/inline.js`, `member.js`, `gang.js`, `control.js`, `layout.js`, `chain.js`, `handoff.js` | `numerics-engine-contract` (a chain's layout, an array over a port within the receiver's credit, messages passed while a run lasts and to nobody once it is over or while its workers end), `numerics-programs` |
| The pool and its gangs | `app/worker-pool/worker-pool.js`, `pool-worker.js`, `task-types.js`; `app/analysis/operations/worker-tasks.js` | `kernel-run-contract` (runs, chains, prices, stops and tasks during a gang, on real threads, on both transports), `worker-pool-dispatch-pacing`, `worker-idle-retirement-contract` |
| Prices, chains, rates by worker count | `app/worker-pool/kernel-run.js`; `utils/machine.js` (`kernelNs`) | `kernel-run-contract`; browser `compute-scale.spec` |
| The frame rule | `app/worker-pool/frame-watch.js`; `utils/machine.js` (`gangWorkers`) | `kernel-run-contract` |
| Memory: the `'compute'` part, the hold on the browser's measurement, 64-bit memories | `data/memory-budget.js` (`holdMeasuredSamples`), `utils/large-arrays.js` (`makeMemory`, `wideMemoryAvailable`) | `memory-budget-contract`, `large-arrays-contract` |
| One result in every engine | `scripts/compare-determinism.mjs` | browser `compute-determinism.spec` |
| Streams, owned state, residency | `numerics/program.js` (`checkedStreams`, `isResident`, `heldBlockOf`, `overwrites`, `Fold`), `numerics/engine/control.js`, `member.js`, `handoff.js` (`openStreamWriter`, `fillStream`, `READ_AHEAD`), `share.js` (`unitRunsOf`, `cutShare`, `shareHeldBytes`); `app/worker-pool/kernel-run.js` (`residentPlan`) | `numerics-engine-contract` (a stream's order, its integer counters, its slots and writer, a stop while waiting for a block, a fill that fails, a plan that ends early, owned state read too early on handed-over buffers, a resident stream, a block overwritten in place, a fold summed in unit order on every executor, a plan that keeps an answer past its next call), `numerics-programs` (every cut, row unit, slot count, gang and transport, resident and read again), `kernel-run-contract` |
| What a phase uses and what a gang holds | `numerics/program.js` (`scratch`, `sends`, `writes: 'scattered'`), `numerics/engine/scratch.js` (`scratchHeldBytes`), `chain.js` (`meshBytesOf`, `streamBytes`, `feedBytesOf`, `callBytesOf`), `inline.js` (`CallBuffers`) | `numerics-held-memory-contract` (what each member holds, measured, against its plan; nothing a member made kept past its run), `numerics-programs-sweep` (no phase makes an array), `numerics-programs` (no executor makes one a call; `tests/helpers/arrays-made.mjs`) |
| The handed gang's lending and collect | `numerics/engine/member.js` (`LEND_EVERY_MS`, `Mesh.collect`) | `numerics-gang-scheduling-contract` (member threads on a virtual clock: a unit past the lending interval yields; a collect whose parts have all come; a fold call whose tiles outlast the lending interval lends its worker after each tile, `toy-fold-lends`) |
| The gang's garbage; a fold's messages; a call that sends nothing | `numerics/engine/member.js` (`runUnit`, `foldHanded`, `foldWaitsFor`, `FOLD_GROUPS_A_MEMBER`, `groupTilesOf`, `Mesh` `sendRing`, `sendKeep`, `tileOf`, `answer`), `control.js` (`arrive`, `awaitBlock`), `layout.js` (`unitWritesInto`, `RangeList`, `WrittenRanges`, `FoldTiles`), `numerics/program.js` (`unitReadOf`, `foldTileOf`), `numerics/pass/grain.js` (`rowUnitFirst`, `rowUnitEnd`), `numerics/pass/stream.js` (`geneUnitFirst`, `geneUnitEnd`) | `numerics-held-memory-contract` (a member makes nothing for each unit it runs: `toy-units`), `numerics-engine-contract` (a fold call passes its tiles down the gang and its finished tiles round it, and no other message: `node-gang.mjs` `takePassedKinds`), browser `compute-scale.spec` (`settledFootprint`) |
| A unit makes nothing: ranges as numbers, declarations told to sinks, long units in steps, solvers and sorts in their caller's arrays | `numerics/program.js` (`UnitRead`, `FoldTile`, `AGAIN`, `unitStep`, `unitReadOf`, `foldTileOf`), `numerics/engine/layout.js` (`WrittenRanges`), `member.js` (`stepUnit`), `inline.js` (`runInline`), `numerics/pass/grain.js`, `numerics/pass/stream.js`, `numerics/linalg/householder-qr.js`, `sym-eigen.js`, `numerics/loess.js` (`loessFit`), `numerics/order-stats.js` (`sortInPlace`, `orderByKey`) | `numerics-programs-sweep` (every unit, declaration and helper of every program and toy under every cut, watched by `tests/helpers/arrays-made.mjs` `madeWhile`), `numerics-engine-contract` (a stepped unit; a generator unit and an answered iterator refused), `numerics-order-stats` |
| What a worker loads | `app/worker-pool/pool-worker.js`, `numerics/programs/index.js` (`loadProgram`, `loadPrograms`) | `kernel-run-contract`, browser `compute-determinism.spec` |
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
element from arrays in hand or handed over by a kernel run (as they arrive
over a port from the gang's first member, a piece at a time, on both
transports);
`computedFinish` writes the record last. `put` writes an element at its
`elementPath` (`raw/var/<key>` for raw's genes, `mod/<name>/…` for a
modality's) in its slot's form, and `read(id, element)` finds it by the same
path and reads it by the same form (`slotOf(slot).form`); the store's round-trip
contract holds an element of every slot of `ELEMENT_SLOTS` (it compares the
slots it writes with the table, so a slot added there must be added to it), each
read back as it was given and stored again with the same digest. A second tab
that asks for a result being written waits and is answered the first one's
record. Reading goes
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

A record's **cost** (`cost.ms`, what the room weighs a result by when it must
remove one) is what making the result again would cost: for a method that reads
the expression matrix, its price in the run's own chain with nothing the kept
parts hold now, from the rates the run just measured (`made.remakeMs`), so a
PCA that read its file's kept parts is weighed by the download a remake needs
once they are gone ({ref}`compute-record-pass`); for every other method, what
the run took. A record's arrays keep the dtype they were made in when read back
(no 64-bit integer array can be an element; the read converts none).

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
| every piece is copied into a buffer of the worker's own before it is written (since 2026-11-18 a piece arrives over a port in an ordinary buffer of its own on both transports, and is written as it is: the reader never holds a computation's arena) | a synchronous access handle accepts a view of shared memory in every engine, but WebKit writes from one at 197 MB/s against 4.4 GB/s from an ordinary buffer (Measurements); one path for every engine and both transports | writing straight from the arena region where an engine is fast at it (two paths) |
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
| (2026-11-17) A result's cost is the price of making it again with nothing kept, for a method that reads the matrix | A run that read its file's kept parts was fast because of them; once they are removed, making it again fetches the file. The room ranks a large intermediate by what it costs to have it back | The run's wall time for every method |
| (2026-11-20) the store reads an element by the path and the form it was written by (`elementPath`, `slotOf(slot).form`), and its round trip covers every slot of the table | `read` built its own path from the slot's name (`raw.var/<key>`) and chose the form by a list of slot names, so a computed `raw.var` column was never found, and a share with values and Save AnnData both failed on a raw-mapped dataset with a computed gene selection; a `raw.varm` array was read as an array only by the fall-through | a list of slots in the reader |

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

**What a question of whether a result is kept costs** (a price asks it of
every result it plans, `computedRecord(id)`; 2026-11-18, Chromium 158 headless,
Suo opened from a loopback host in a fresh profile, the price of QC metrics
asked five times at once after the opening and five times 12 s later, three
profiles each; load 7 to 8; times are the reader worker's, from the request's
arrival to its answer):

| What | Time |
| --- | --- |
| The store's first question (it files the store: the catalog's database, the storage's root, the dataset's folder and the store's hold on it) | 3.0–5.3 ms, of which filing 2.4–4.5 ms |
| Every later question (one read of the catalog) | 0.3–4.1 ms, median 0.6–0.8 ms |

`computed-store-contract` holds what a question asks of the storage: one
catalog transaction (one read of the path, two when the result is kept), and on
the store's first question only, also the storage's root, the dataset's folder
(two directories) and one lock request, never again.

**The price that waited 0.5 to 1.8 s after an opening is not the store.** A
price on Suo in headless Chromium took 0.5 to 1.8 s once or twice soon after
the opening, against 10 to 20 ms for every other. The worker answered the
store's question in 2 to 5 ms, and its reply waited 0.7 to 1.2 s to be read by
the page, whose main thread was blocked: headless Chromium draws WebGL with
SwiftShader and composites the page in software, so each frame that shows the
WebGL canvas reads it back in the main thread's commit
(`LayerTreeHost::DoUpdateLayers` › `GLES2::ReadPixels` ›
`CommandBufferHelper::Finish`) and waits for the GPU process. A frame of Suo's
561,947 points took 640 to 703 ms there, and the viewer draws twice after an
opening is idle. Any reply that arrives meanwhile is read after the frame (in
one run the reply that waited was the matrix facts', not the store's).

| The same page, Suo, three fresh profiles each | The five prices asked at once after the opening: those over 100 ms | The page's main thread blocked (stretches over 60 ms) |
| --- | --- | --- |
| Headless Chromium as every spec runs (SwiftShader, software compositing) | 517 and 1,105 ms; 1,799 ms; 717 ms | 474 and 1,095 ms; 89 and 1,691 ms; 671 and 1,529 ms |
| The same with `--use-angle=metal` (the Mac's GPU) | none (the slowest 38, 42, 67 ms) | none |

The five asked 12 s later took 10 to 30 ms in both. A person whose browser
draws on a GPU never sees the stall; a browser that draws in software (a
virtual machine, a hosted runner, a computer without GPU acceleration) blocks
the page this way at every redraw of a large dataset.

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
- **A store's first question files it** (the catalog's database, the storage's
  root, the dataset's folder and the store's hold on it, 2 to 5 ms): a price on
  a dataset makes its results' folder before anything is computed. The folder
  is empty until a result is written; the store removes it when the dataset
  closes, and the idle collection removes an empty folder nobody holds.
- **Converted R objects and MatrixMarket folders kept in a browser are
  converted again once** after this change, and kept gene indexes rebuilt
  once: the element writer and the views their code stamps cover changed
  (the decoder record's module is in the gene index's fingerprint as well).
- **Kept data made again during wave 1, said once here.** Each change below
  moved a code fingerprint, so this browser removed what it kept under the old
  one and made it again from its recipe or its source the next time it was
  needed (there are no users; no migration):
  - converted stores and gene indexes: the canonical entry's
    one home and its key sort, the row rule, det-math's sweep of the reader and
    the formats, the names rule and the reserved names, the record array and
    data frame leaves of the element writer, the reader's radix orders;
  - stores converted from R objects and MatrixMarket folders: their
    transcoders' refusals removed;
  - computed results (`computed`): the slot table joining the layout's closure,
    the names rule, the element writer's leaves, the one rule of a modality's
    element on the cells;
  - UMAP results (`compute:umap`): its kernel's `widths`, the eigen solver, the
    latent copy step; neighbors results (`compute:neighbors`): the latent copy
    step; QC metrics, gene selection and PCA (and `matrix-totals`' chains): the
    gene-run rule of the pass programs; QC flags: its flag column's type.

  Later in the wave the same happened once more for each of these:
  - converted stores: scater's reducedDim names read through the shared table
    (`sce.js` is in the `store` closure), the matrix pass's lookups and the
    exports narrowed to what is imported;
  - gene indexes: the matrix pass's lookups, the reader's shared work,
    the exports narrowed;
  - computed results (`computed`): the arena held by the gang's workers alone,
    the exports narrowed;
  - every `compute:` kind: det-math's code under the analyses, each kernel's
    `examples` (a program's or a kernel's examples are part of the source its
    fingerprint reads), the kernels' coded refusals; QC metrics, gene selection
    and PCA: the pass programs' one block form, the flavour table (gene
    selection and every kernel that imports `counts.js`), the programs'
    declarations of their scratch, sends and reads, the arrays no phase makes;
    PCA: its values made in place, its QR and eigen work in scratch, the fold;
    QC flags: one map of its metrics to QC metrics' roles.

  And once more before the wave's end:
  - converted stores and gene indexes: the reader's work nobody waits for and a
    kept index written in pieces, a local file's rate from every decoder, one
    function for an element's group, the reader's intake counted where it is
    spent, and the members and exports only Node contract tests reached
    deleted;
  - computed results (`computed`): one function for an element's group, the
    exports deleted;
  - QC metrics, gene selection and PCA: their work stated over the genes that
    hold an entry, and the fold's units reading their ranges as numbers.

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
`obsm` array, a computed graph an `obsp` graph, a computed gene column a
`var` column (a `raw.var` one for a run on `raw.X`), a modality's computed
element a child of that modality: every reader method, the data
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

#### Slots, modalities and raw's gene axis

**Where an element may be is one table** (`data/anndata/element-slots.js`,
layer L2, pure and import-free): `obs`, `var`, `raw.var`, `obsm`, `varm`,
`raw.varm`, `obsp`, `uns`, each with its path (`raw/var`), the form an element
takes there (`column`, `array`, `sparse`, `value`), the axis its rows are on
(`cells`, `genes`, none) and whether a modality of a dataset of several holds
its own element of it (every slot but `obsp`); beside it `slotOf`, `perCell`,
`elementGroupPath({slot, modality})` (the group an element is in: `obs`,
`raw/var`, `mod/<m>/obsm`), `elementPath` (that group and the key), whose
modality spelling `matrixPath` shares, `slotOnGeneAxis`, and the three
spellings of an expression matrix (an option's value `X`, `raw`,
`layer:<name>`; a recipe's reference `{slot, key, modality}`; its store path).
The kept layout, the reader's mount, the copy, the structures and the history
model read it; the mount table is the slot table itself. One path function
places an element for all four that place one: the computed store writes and
reads by `elementPath`, and the mount (`reader/mounted.js`), the stored keys of
a slot (`reader/compute-reads.js` `storedKeys`) and the copy's gene frame
(`write/changes.js`) call `elementGroupPath`, so the store's round trip covers
the mount's paths and one change of the layout reaches all four
(`element-slots-contract` checks group + key = path for every slot, with and
without a modality). A structure's form and
axis are its slot's; the document the packages read
(`computed-structures.json`, schema 2) writes them beside each structure, so
neither package keeps a slot list. The rules a structure keeps are checked at
import (`checkStructure`): it is named by its slot; `(axis === 'cells') ===
(outside !== null)`; `unused` (what a gene the method did not use holds: `zero`
or `nan`) only on the genes; `with` names a latent of the cells.

**A modality's per-cell element** (`obs`, `obsm`; `uns` too) is mounted below
the modality's group, on the modality's own rows (`mod/<m>/obs/<key>`), and is
presented on the cells as the MuData view presents a stored modality column or
array: `obs['<m>:<key>']`, `obsm['<m>:<key>']`, missing where the modality did
not measure a cell. The presented node is made by the MuData view's own placing
functions (`views/modalities.js` `placedObsColumn`, `placedNumbers`), so a
computed modality column has the encoding, the values and the reads a stored
one has. A placement on a modality's rows needs each row's cell's original
position (`views/mounted.js` `modalityRowsOriginals`; a row no cell reaches is
outside every scope); these are read with the mount that first needs them, kept
while a mounted element of the modality is (`computed maps`), and made from the
stored ones for the open cells of a subsample. A modality that measured every
cell in file order gives null rows, so nothing is gathered. **Raw's gene axis**:
`raw.var` and `raw.varm` elements are mounted at `raw/var/<key>` and
`raw/varm/<key>`. **Refused at the mount, before anything changes**: an element
of a slot a modality holds no own of (`obsp`), a modality the dataset lacks, a
gene-axis element without its modality in a dataset of several, a key the file
stores where the element is or where the cells are shown it, a reserved name, a
gene-axis element whose first extent is not its frame's gene count, a modality's
element computed on a cell the modality did not measure. A mount's `added`,
`removed`, `replaced` name a modality's per-cell element by its presented name,
so the adapter's field list and the page follow it with no rule of their own.

**A var column read whole.** `AnnDataReader.readVarColumn(axis, column)`
(worker, client, and `BaseAnnDataAdapter.readVarColumn(slot, key, {modality})`,
slot `var` or `raw.var`) reads one column of numbers or true/false values whole,
one value a gene, in the form a computed column of the genes takes
(`ElementSpec`'s `column`: numbers as stored, 64-bit integers as their nearest
doubles; flags a byte a gene; anndata's nullable integers and booleans with
their mask); a column of text or categories is refused. A diagnostic builder
draws a stored gene selection from it exactly as it draws a computed one, and
the mounted view presents a computed column in the var frame, so the same read
answers a computed twin as its stored twin. It lives in `reader/names.js`, not
in `dataframe.js`: `dataframe.js` is in the gene index's kept-code fingerprint
(through `values.js`' importers), so a helper there would empty every browser's
kept gene indexes at each change of it. It is read once when a plot asks for
it; no opening reads it.

**The page follows by page keys.** Every element is named twice, once a side:
`elementKey` (where it is: `rna:obs/total_counts`) for the store, the mount
table and the copy; `pageKey` (`obs/rna:total_counts` for a modality's per-cell
element, every other element as itself, from `element-slots.js` `presentedRef`)
for the `computed` value's index and every page-side lookup. A recipe names a
per-cell input by the key the page presents, with no modality, so a stored
modality latent and a computed one give one recipe input and one id.
`computed-data.js` follows the mount by page keys; gene-axis columns leave with
their slot and modality; when no embedding is left at all the mapping returned
enables none instead of refusing ({ref}`compute-record-no-embedding`). A gene
selection lands as the mapping's highly variable genes when the mapping names
none on the gene axis it reads (or when asked to show), and the gene loader
reads the list again when another selection is put under the mapped key
(`DataState.highlyVariableGenesChanged`).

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
| `fillGraph(key, {scope, targets})` | a neighbor graph in rows (`indptr`, `indices`, `data`, and the cells' own entries apart), always through the check the drawn edges pass |
| `readUns(path, {modality})` | an `uns` record with its arrays |
| `fillObsValues(key, {scope, as, target})` | an obs column at the scope's cells: a labeling's codes (`as: 'codes'`, with its categories) or values (`f32`, `f64` with missing values NaN and counted, or `i32` for whole numbers no cell lacks; a value past int32's range refused, never wrapped); with no scope, every cell of the file |
| `fillVarFlags`, `varFlagCount` | a boolean gene column's flags, and how many it marks (a byte a gene) |
| `fillGeneFamilies` | the gene families of each gene of an axis, matched on the stored names (the axis's index, or the text column the mapping names) |
| `modalityCells`, `storedKeys` | the cells a modality measured; the keys a group stores |
| `matrixPassFacts`, `matrixPassMajors`, `fillPassOrder`, `streamMatrix`, `streamFree` | the matrix pass ({ref}`compute-record-pass`) |

Each array goes to the computation over a port it crosses in pieces, to the
gang's first member, on both transports: neither the page nor the reader ever
holds a computation's arena ({ref}`compute-record-engine`). Everything is read
from the store as stored, at the file rows of the scope's cells, so a result
does not depend on which cells are open or in what order the file holds them.
**A computed element is read on the rows its result was computed on**
(`compute-reads.js` `elementRows`, used by `fillObsValues`, `fillObsmRows` and
the graph reads): when the result's scope holds every cell of the read's scope,
the reader asks the mount for the element's own result (`reader/mounted.js`
`_ownRows`) and reads it on the result's rows (its own scope: every row in
order, nothing looked up; a scope of fewer of its cells: a gather that ascends,
`rowsAmong`), with the result's gather options (`views/mounted.js`
`RESULT_GATHER`: whole pages of a local file, no decoded chunk kept). Anything
else (a stored element, a scope reaching outside the result's cells) is read on
the store's rows as the dataset presents it, which fills a cell outside a
result's scope with what such a cell holds. Before, on a priority-ordered file
a computation's read of a computed column at its own scope read the file's
presentation (a gather of 561,947 single-row runs at Suo) and scattered every
row back: two permutations that compose to the identity, 500 of QC flags' 760
ms on the reader. A placement's lookups are counted when they are made
(`views/mounted.js` `placementOf` takes `onHeld`, the reader passes
`_noteMapsHeld`), so the runs and orders a placement's rows make reach
`computed maps` at once, not at the next mount. Scattered rows (a handed-over
member's input, a reader's target) are placed a value at a time at every row
width (`numerics/engine/handoff.js` `placeRows`, the one placement of a piece
whose rows arrive out of order): a view and a copy a row cost more than the row
of a column holds.
There is **one check of a graph with two finishers**
(`data/connectivity-edges.js`): the drawn edges' strengths and a
computation's symmetric rows are built from the same checked upper triangle
(bounds, ascending partners, no duplicate coordinate, finite non-negative
weights, exact symmetry of topology and weight; a duplicate or an asymmetry
is refused with the reason, never summed or symmetrised). While a fill runs
what it holds is counted in the working set by the one rule of what a fill
holds (`compute read <n>`, below; `compute read <n> graph`: the check's
triangle and the row merge). Every obs read goes through one pair of helpers,
`scopeRead` (an array's rows at a scope's cells, a slab at a time in the
store's order, with what reading it holds; `eachScopeRow`, `runHolding`,
`consecutiveFrom`) and `handScopeRows` (a piece at a time into the
computation's array on either transport: the scope rows of a piece are named
in an array given with the piece, and only where its rows are not in the
scope's order; a piece of consecutive scope rows carries its offset and
nothing else).

**One rule of what a fill holds** (`data/anndata/reader/fill-held.js`
`fillHeldBytes`). A computation's input fill (a latent space's rows, an obs
column's codes or values, a var column's flags, a gene axis's families, a graph
in rows, a pass's order) holds, while it runs:

- what it holds whole: the scope's rows and the lookups made of them
  (`CellRows`), a nullable column's mask (a byte a scope cell), a column read
  whole before it is handed over (a gene axis's flags, its families' bits), and
  for a graph its lines' row pointers and the entries its reads under way asked
  for, each at its decoded size (an index as stored, and as the `i32` a wider
  one is made; a weight as it is decoded; a dense graph's reads keep none);
- the slabs of the element it reads in the store's order: the slab handed out
  and the next one coming, each `SLAB_BYTES` of decoded values (a row at
  least), the two never more than the element holds whole; the slab handed out
  a second time as numbers where the element stores 64-bit integers; and where
  the scope's rows are gathered from among the element's others, the rows
  gathered as well (a slab of them, or all of them where the gather reads them
  row by row and hands them out whole: `views/cell-subset.js` `handsOutWhole`);
- the pieces under way to the computation: the receiver's window and the one
  being made, each whole rows of about `HANDOFF_PIECE_BYTES`, with a `u32`
  scope row for each of its rows where they are not in the scope's order, never
  more than the array whole;
- for a matrix pass, the blocks posted to the gang that have not landed in its
  slots ({ref}`compute-record-pass`).

Every fill counts its working-set part by that rule (`compute-reads.js`, and
`reader/matrix-pass.js` `fillPassOrder`), from the parts it measured: its rows
as their lookups are made (less the scope's cells the reader already holds for
a mounted element and counts there, `heldBeside`), the element's stored rows,
columns and dtype, and whether its pieces name their rows. `fillPartsMost`
gives each part at its most for a fill whose size alone is known,
`scopeRowsMostBytes` the scope's shared rows at their most, `passRowsMostBytes`
a modality's pass rows of its own, and `passHeldBytes` what a matrix pass holds
by the same parts; the price prices every fill by them
({ref}`compute-record-run`). A graph's shape (`graphShape`) says in
`checkBytes` what a fill of it holds at its peak: the fill's rows, pointers,
read-ahead and slabs, and the check.

**The reads of one scope under way share its rows** (`compute-reads.js`
`holdRows`, `scopeRows`, `elementRows`). A run asks for every input of a step
at once, and each fill, the step's pass and its pass order all read at the
scope's rows (`CellRows`: 12 bytes a cell on a file in another order, 24 for a
share). The first read makes them; the other reads of the scope under way
meanwhile hold the same, which are counted once, under a part of their own
(`compute read scope rows <n>`), and let go with the last holder. Each read
waits with its own signal, and the making stops when no read waits for it. The
key is the reader's generation and the scope (the store's rows), or the
result's own scope and the read's (rows among a computed result's cells). A
`CellRows` in another order makes its rows ascending as a `CellRows` of its
own, whose lookups (its runs, made by a gather) are told to the parent's
`onHeld` (`views/cell-subset.js`), so the count of a share's rows is what they
hold.

**Every kind of input is found by one shape** (`app/compute/resolve.js`
`madeOrStored`): found and read where it is; found, made by a computation and out
of date, so made again as it was asked; not found, so made first with the
maker's defaults and the options passed on; then read where the run makes it, or
as any stored array once kept. For a gene selection and a result, what was
computed first (the newest computed selection on the axis read; the newest
mounted result of the method holding every element read), then the mapping's or
the file's own keys, then made; for a latent space and a graph, the mapping and
the file first, then made. A result input's maker runs with the newest result's
asked params (else its defaults), the options passed on, and every value an
instance role read names added to its flags, so a person's QC is never replaced
by defaults that drop what they asked. **The modality of a plan**
(`planModality`) is decided before its scope: the mapped modality for a method
that reads the expression matrix, else the modality of the result it reads;
`scopeOf` intersects the run's cells with the cells the modality measured. The
fills are one a kind (`run.js`), and what each answers (a labeling's categories,
the cells with no value) reaches the kernel as `made.filled`. A labeling's
categories are counted before a run is sized, always. The keys rule runs over
what the file stores (`storedKeys` of every group the method can write in, asked
once an opening).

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
| a matrix asked for as stored (`'rows'`) is handed over as it is, zeros and a cell's own entry included, through the same refusals of an entry (superseded on 2026-11-22: no method asked for it, so the read, `connectivity-edges.js` `rowsCsrInto` and the fixture's `distances` rows cases are gone, and a graph is always read through the one check; `obsp['distances']` stays in the fixtures, refused by it) | scanpy's `obsp['distances']` is not symmetric, and a method that reads it must read what scanpy would | symmetrising what is not symmetric |
| a latent row carries its scope row over a port where the file's order is not the scope's | the reader never holds the array | assembling the array in the reader first |
| a weight too small for a float32 stays an edge (the smallest float32 above zero); one past float32's range is refused | an edge must not vanish in a narrowing, and an infinity must not be handed to a kernel | rounding to zero; handing over an infinity |
| a call that handed a port over is not sent again by the not-made handler | the port went with the first sending; the caller has the result made and asks again with a new handoff. A fill into shared memory is sent again like any read | cloning a port |
| (2026-11-17) The slot table is a leaf in `data/anndata/`, not in `app/compute/` | The kept layout, the reader's mount and the copy (all in `data/`) need it, and `data/` cannot import `app/` | The table in `structures.js` |
| (2026-11-17) Form and axis are the slot's; the packages key their writers by `(form, axis)` | Said once in source and written beside each structure in the generated document; keyed by `(encoding, outside)` an obs float column collides with an obsm array | Writers keyed by encoding; a slot list in each package |
| (2026-11-17) A structure joins the table with the first method that writes it | The copy contract and both packages' structure tests hold that the golden history has an element of every structure, so each writer runs on real values | Structures no method writes |
| (2026-11-17) A modality's computed per-cell element is placed by the MuData view's own functions; its rows are read with the mount, the open ones derived | One implementation: a computed modality column is read, typed and copied as a stored one; nodes are made synchronously where reached | Placing a scope directly on the cells (an `<i4` column where the stored twin shows `nullable-integer`); reading rows on first access |
| (2026-11-17) A modality element's placement and a gene-axis element's extent are checked at the mount | A wrong element refuses the mount whole, before anything changes | Refusing on first read |
| (2026-11-17) Every element named twice, `elementKey` where it is and `pageKey` how the page finds it; one rule for a modality's per-cell element on the cells (`presentedRef`) | The store and the copy need the place; the page lists the presented name; four restatements of the rule had drifted | One name for both; a rule a module |
| (2026-11-17) Gene families are matched on the names as stored | scanpy matches `var_names` as stored, and a family is a pattern of the name either way; the recipe holds each pattern, so a changed pattern makes the result again | Cellucid's made-unique list |
| (2026-11-17) A totals field holds when it is a continuous obs field of the file for the mapped matrix; a stored gene selection is sized by reading it, a computed one not here by the most its recipe marks | A price never makes a result | Reading an obs column to price |
| (2026-11-17) An outcome's array omits `modality` for the dataset's own element | Every recorded outcome and reader keeps its shape | `modality: null` everywhere |
| (2026-11-17) The gene-axis route helper is a leaf of its own (`data/anndata/var-axes.js`) | `element-slots.js` is in the `store` and `computed` code closures; a helper there would empty kept stores and results at every later change | The helper in `element-slots.js` |
| (2026-11-18) A computation reads a computed element on its result's own rows wherever the result holds every cell of the read's scope | The read went the long way round: the file's presentation, then every row scattered back to the scope, two permutations that compose to the identity (500 of QC flags' 760 ms on Suo's reader) | The presentation for every read |
| (2026-11-18) A placement's lookups are counted as they are made (`onHeld`) | Rows first read through a placement reached the working set only at the next mount | Counting at the mount |
| (2026-11-18) Scattered rows are placed a value at a time at every width (`placeRows`), and a flag column is made in one loop (`anndata-value-kinds.js` `booleanFlags`) | A view and a copy a row took 22 ms a member to place the sample codes, down the gang one member after another; `Uint8Array.from` with a mapping function took 47 ms for a flag column | A row view a row; `Uint8Array.from(values, fn)` |
| (2026-11-21) A fill counts what it holds by one rule, `fill-held.js` `fillHeldBytes`, which the price reads too | Every obs and latent fill counted two whole slabs and three whole pieces (117,440,512 bytes) whatever it read, a graph's fill two whole slabs, a var flags or gene families fill a whole piece: a fill of Suo's sample field (int8 codes, 0.56 MB as stored, 2.2 MB as handed over) counted 124 MB, a bound above what it holds, which breaks "memory held is memory counted" | A count of each fill's own, beside the price's |
| (2026-11-21) A read's scope rows are named a piece at a time, in an array given with its piece, and only where the piece's rows are not in the scope's order | One `Uint32Array` a slab was four times the slab for a column of one byte a cell (a 32 MiB slab of int8 codes is 128 MiB of rows); a piece of consecutive scope rows needs none | Scope rows a slab |
| (2026-11-22) The fills of one scope under way at once share its rows, made by the first and leased, not cached: counted once in a part of their own and let go with the last holder | Each fill of a step, and its pass and pass order, made the scope's `CellRows` and their lookups, a copy a fill (12 bytes a cell on a priority-ordered file); a lookup made for a scope lives only while a read of it runs, so nothing outlives its work and a later run on the same scope makes them again | A cache of a scope's rows across runs; counting the shared rows in the first fill's part (the part would move to another fill when the first ends) |
| (2026-11-22) A graph's reads in flight are counted at their entries' decoded size | They were 8 bytes an entry whatever the dtypes, over for a narrow graph and under for a wide index made `i32` beside the stored one | A fixed size an entry |
| (2026-11-20) A slot's gene axis is said once (`element-slots.js` `geneAxisOfSlot`, `isGeneColumnSlot`, `geneSlotOfMatrix`, read from `RAW_GENE_SLOTS`), and the gene-column slot of the matrix a data mapping maps once (`param-names.js` `mappedGeneSlot`) | The inline `slot === 'raw.var' ? 'raw' : 'var'` answered `var` for any slot that was not `raw.var`, so `raw.varm` (and any gene-axis slot added later) read the wrong axis; `geneAxisSlot` and `computed-data.js` kept two copies of the mapped slot's rule | The rule inline at each site |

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

(The `'rows'` read is gone, Decisions; its rows are kept as measured.)
Each array's SHA-256 was taken by the receiving worker and compared with
scipy's reading of the same store: all 66 fills equal. `graphShape` took 12
to 39 ms. Merging the rows from the triangle costs about 0.5 to 0.7 s of the
1.3 to 1.5 s (Node, off any file read): most of it is the random reads a
transpose makes. The peak is the counted figure, not a measured one (the
browser processes' resident memory moved between −347 and +714 MB with
caches and collection). No constant was set from these: the piece size is
the engine's own, and the yields use the edge layer's existing step.

**A modality's per-cell element** (2026-11-17, Node, load 8.6–11.6). The
placement alone:

| Cells | Modality | Scope | Modality rows' originals | Placement | Held |
| --- | --- | --- | --- | --- | --- |
| 561,947 | every cell, file order | every cell | 0.8 ms | 0.4 ms | 0 (identity) |
| 561,947 | every cell | half | 0.8 ms | 6.5 ms (worst 9.8) | 5.6 MB |
| 561,947 | every other cell, priority order | every measured | 3.4 ms | 3.6 ms | 1.1 MB |
| 1,000,000 | every cell | half | 1.1 ms | 14.7 ms (worst 15.4) | 10 MB |
| 1,000,000 | every other cell, priority order | half | 5.4 ms | 9.7 ms | 5 MB |

The mount end to end on a MuData of two modalities (a result of two obs columns
and a 50-column obsm of the modality), through the reader worker's requests,
median of 5: 561,947 cells, a modality of every cell 12.0 ms (the first read of
the presented column and embedding 150 ms, nothing held), of every other cell
24.4 ms (171 ms, 4.5 MB held); 1,000,000 cells 14.4 ms and 35.6 ms (worst 58.5
ms; 8.0 MB held). It runs in the reader worker, so the page's frames never wait
on it.

**A computed column read on its result's rows** (2026-11-18, Chromium, alone
among heavy jobs; QC flags on Suo, from dispatch to landed; the reader worker's
sampled time from a trace):

| | Shared, first / again | Handed, first / again | Reader worker (shared, first) |
| --- | --- | --- | --- |
| Before (load 7.2) | 892 / 683 ms | 1,024 / 827 ms | 757 ms, 500 of it the gather's round trip |
| After (load 10.8 to 13.0) | 314 / 256 ms; 214 / 191 ms in a later run | 505 / 471 ms | 184 ms |

After the read, the largest reader items were the flag column's conversion (47
ms) and, handed over, each member's placement of the sample codes' scattered
rows (22 ms a member); both are fixed (Decisions).

**What a fill counts** (2026-11-21; the contract fixtures, 180 cells): own-order
`score` (float32, read as f32) 1,440 bytes, priority-ordered 4,320 (its rows
2,160, three `u32` a cell, and the pieces naming their rows 720); `cluster`
codes 900 / 3,780; `n_genes` (nullable Int64, read as f64) 4,500 / 7,380;
`X_pca[:, 1:4]` (float64, read as f32) 6,480 / 9,360. Before the rule, each of
them counted 117,440,512 bytes plus its rows. With the scope's rows shared
(2026-11-22), three fills and a pass order of one scope under way at once hold
one part of scope rows, every cell and a share alike; a share's rows count the
1,252 bytes they hold, where the ascending rows' lookups left the count at
840.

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
| `modality: null` on every outcome array | It changed the recorded shape of every earlier step and of the history's kept outcomes |
| The gene-axis route helper in `element-slots.js` | It moved the `store` and `computed` fingerprints; it is a leaf of its own |
| Wave 1's nine structures in the slot table before their methods | They would have left the copy contract and both packages' structure tests red until the golden held them |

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
- **What a fill holds that its rule does not count.** The store's own decode
  of a chunk (the chunk a slab's rows lie in, decoded whole) is the store's and
  the decode pool's: the rule counts the decoded values a slab holds. A
  gathered read in waves holds each wave's fragments (two numbers a fragment,
  `cell-subset.js`): the rule counts the values gathered, not their runs. A
  categorical's categories, read as text before its codes, are the fill's
  answer and are not counted.
- **Fills of one scope that do not overlap in time make its rows each**: the
  rows are leased while a read of the scope runs, not kept (Decisions).
- **The check holds the triangle** while it runs: 4 bytes a stored entry
  (6 while lines in another order are placed), 114 MB at the 561,947-cell
  graph, about 1.2 GB at 125 million edges.
- **A computed graph asked for on its own scope** is read through its
  placed node and checked like any graph: correct, one check more than
  needed.
- **Not measured:** the reads above this size; a slow link (the store was
  on loopback); the mounted view's figures in a browser (they are Node's).
- Kept data this made again: {ref}`compute-record-store`, Known limits.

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
| The slots, a modality's rows, the names on the cells | `data/anndata/element-slots.js`, `data/anndata/var-axes.js`, `views/mounted.js` (`modalityRowsOriginals`), `views/modalities.js` | `mounted-elements-contract`, `mounted-placement-contract`, `compute-registry-contract` |
| Inputs, fills, the plan's modality and scope | `app/compute/resolve.js` (`madeOrStored`, `planModality`, `scopeOf`), `app/compute/run.js`, `app/compute/candidates.js`, `app/compute/computed-value.js` (`pageKey`) | `compute-run-contract`, `compute-reads-contract` |
| The page following a mount | `app/compute/computed-data.js` (`applyMounted`, `leavingOf`, `mappingWithout`), `app/actions/param-names.js` (`mappedGeneSlot`) | `computed-domain-contract`, browser `compute-first-class.spec` |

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
  owner `holds` a named array (`arraysNamed`, resolved in the state the step
  found: `parts.js` `arraysOfStep`). A definition may also say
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
- **What wave 1 added to the actions.** `compute.result` takes `top` and
  `component` and answers each element's `modality` and `axis`, a selection's
  `genes` in rank order (or a component's genes by absolute loading), and the
  diagnostics' `tables`; a result whose values are not here answers `genes:
  null` (reading never computes). `compute.remove` is version 2: a result is
  named by a modality's element (`rna:var/highly_variable`) or raw's gene axis
  (`raw.var/…`). `compute.price` takes any option's value but the cells and
  answers the matrix facts ({ref}`compute-record-prepare-ui`).
  `expression.transform.set` is version 3 (`target`), `mapping.set` version 2
  (`embeddings.enabled` may be empty) and its `highly_variable` an `x-array:
  'var'` name, `analysis.open` version 3 (its row names follow the families
  that have a method, so Prepare's first method added a row). `x-array` names
  `raw.var` and `raw.varm`; an `x-array: 'var'` parameter names a column of the
  gene axis the step reads (`geneAxisSlot`: `raw.var` for a step on `raw.X`).
- **A step's outcome** names a modality's array with its modality (`{slot,
  key, modality}`), the dataset's own without one, and a replay pairs a
  modality's arrays by slot and modality as a later step names them; it names
  the obs fields its groupings read (`labelings`), an Automatic one as it
  resolved, which the data guard reads once the run ended. `shown: true` is
  answered when the view in focus shows an embedding the result wrote after its
  landing (the first embedding computed on a file with none).
- **What a step reads of `views`** is that the view it acted in is there
  (`views.js` `viewShownRead`), not the view's entry: what a view shows (its
  embedding, centroids, name) decides none of the cells a step takes, which the
  per-view filters and hidden cells decide. A step of `compute.*` reads only the
  `target` part of `expression` ({ref}`compute-record-prepare-ui`).

### Decisions and why

The rows are in {doc}`33_decisions_actions_domains_and_history`. The ones a
reader of this page needs, in short (2026-11-15 unless the row says 2026-11-17):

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
| (2026-11-17) The part of `views` a step read is that the view it acted in is there, not that view's entry | A computed UMAP that became the view (Show when done) marked the gene selection, PCA and neighbors computed on the visible cells out of date ("Views changed"), and the UMAP "input changed" | Comparing the view's whole entry |
| (2026-11-17) A step of `compute.*` reads the `target` part of `expression`, recorded only when the plan's values normalise | Turning normalize or log1p on or off changes no Prepare result; another target does | The whole expression value as an input of every Compute step |
| (2026-11-17) An outcome's arrays omit `modality` for the dataset's own element | Every recorded outcome and reader keeps its shape | `modality: null` everywhere |
| (2026-11-17) `analysis.open` is at version 3; versions 1 and 2 upgrade unchanged | Its row names follow the families that have a method | A new action a family |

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
| What a step's parameters name | `app/actions/param-names.js` (`geneAxisSlot`, `geneAxisModality`, `mappedGeneSlot`; the slot of a gene axis and the axis of a slot: `data/anndata/element-slots.js` `slotOnGeneAxis`, `geneAxisOfSlot`, `geneSlotOfMatrix`), `app/actions/schema.js` (`x-array`), `app/history/replay.js` | `computed-domain-contract` (a walk of the catalog over every action with an array-naming parameter), `analysis-options-schema-contract` |
| A delete's re-apply | `app/history/delete-restore.js`, `app/history/history.js` (`reapplyMs`) | `history-v2-restore`, `compute-history-contract` |
| What a step reads of the views and of the expression values | `app/state/domains/views.js` (`viewShownRead`), `app/state/domains/expression.js` | `history-stale-per-input` |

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

#### What a step read, and when it is out of date

A history step is out of date when a part of an input it read differs at the
head. Each domain's owner says which part a step read (`partRead(of)`) and gives
that part of a value (`part(value, which, names)`); the owner contract's facts
are a step's parameters, the arrays it names (`of.arrays`), any domain as the
step found it (`found(domain)`: as the step read it, else as it was before it
changed it) and the genes its parameters name (`genes`, from the parameter
schema by `namesMapped`).

- **What a step names is resolved in the state it found**, by one rule for the
  recording and for every comparison after it (`app/history/parts.js`
  `arraysOfStep(definition, params, {reads, before}, shapeOf)`): each domain as
  the step read it (an input; for an action that prepares, as its plan read
  it), else as it was before the step changed it. Recording (`history.js`
  `withNamedArrays`) passes the inputs it is about to record and the values it
  captured of the domains the action changes, so what the record says a step
  read and what a comparison reads of it are the same arrays by construction. A
  run kept to the highly variable genes names the column the data mapping it
  read marks them with (`var/highly_variable_2`), so it goes out of date when
  another selection is computed under that key. A domain a step neither read nor
  changed is at hand to neither: an action whose names resolve in a domain
  declares it among its inputs (every catalog action that does reads or changes
  the mapping).
- **A computation says everything it read, in one place** (`resolve.js`
  `planInto`): the state domains (`reads`), each role of the data mapping it
  followed (`followed`), and the computed arrays it read. The mapping is compared
  by those roles alone (`state/domains/mapping.js` `mappingPartRead`), so every
  read of the mapping says its roles:

  | Read | Roles |
  | --- | --- |
  | the matrix, named or Automatic (which matrix is the mapped one, its modality, whether the mapping marks it log1p) | `expression`, `modality`, `log1p` |
  | a latent space or graph left to Automatic, a graph's latent space found by the mapping | `latent`, `knn` |
  | a gene selection left to Automatic with none computed | `highlyVariable`, `expression`, `modality` |
  | gene families, by the mapped gene names | `geneNames`, `expression`, `modality` |
  | a result read made first on the mapped modality | `modality` |
  | the cells the view in focus shows | `params.js` `visibleCellsFollow` (below) |

  A plan that followed no role read none of the mapping. Before, a run on a named
  matrix followed nothing and was compared by the whole mapping (an embedding
  turned on marked it out of date), while a run left to Automatic followed
  `expression` alone and missed its modality, its log1p and the gene names its
  families were matched by.
- **The visible cells are read by one rule** (`definitions/params.js`
  `visibleCellsFollow`), for every action that takes them and for a
  computation's plan, from the same values (the plan reads the view in focus's
  filters as the `filters` domain captures them, `captureViewFilters`, in the
  same ordered stage the step's reading is taken in). It answers the mapping's
  roles (`latent` while an outlier filter of the view in focus is on; `modality`,
  `geneNames`, `expression`, `log1p` while a gene's range filter is on), the
  latent array (`arraysOfVisibleCells`: the mapped latent space while an outlier
  filter measures cells in it), the fields the view's filters hide cells by, and
  the domains read: always the open cells, the filters, the cells hidden by hand
  and the views; the data mapping while a role is followed, the expression values
  while a gene's range hides cells, the fields and labels while a filter names a
  field. `tookVisibleCells(found)` tells a step that took them,
  `visibleCellsFound(found)` reads the rule from the state the step found. A step
  that made a result reads, beside its recipe's inputs and its own keys, what is
  under the keys of the arrays it names (`computed-value.js`
  `computedPartRead`). The actions on the visible cells name what they read the
  same way: an analysis run on them (`analysis.js` `arraysOfSettings`, through
  `marker-options.js` `readsVisibleCells`, the one rule `form-based-analysis.js`
  asks too), a highlight of categories or of a range, Show or hide every
  category.
- **What an analysis run follows of the mapping**: its genes' roles (modality,
  gene names, matrix, log1p, highly variable genes) and, when its options read
  the visible cells, what those follow by the one rule, taken as the run starts.
  It declared `latent` always before, so a latent space mapped since made every
  run out of date whatever its cells.
- **What a step records it took.** An action whose steps take only some of what
  it declares says which (`reading(params, before)`, a key of the catalog, from
  its parameters and the state it found), and the history records those alone,
  as a prepared action's plan narrows its reads; it is checked to be among the
  declared inputs. The analyses say it from their settings (`readsVisibleCells`):
  the view's filters, its cells hidden by hand and the view itself only for
  options on "Visible cells"; never for opening an analysis, choosing its pages,
  or Quick and Detailed. The answer is the step's record, so the history's tools,
  the session and the packages see what it read.
- **A part a step reads through its cells is what decides them**, never a name,
  a color or an order:
  - *Fields and labels* (`field-overlays`): a step reads the fields its
    parameters or settings name (`of.arrays`, resolved by the name it found them
    under) and, for a step that took the visible cells, each field and gene a
    filter of the view hides cells by; of each it compares whether it is deleted
    (and for good) and, for a user field, its kind and values (codes, values, or
    the field a copy reads), never its name, its categories' labels, its palette
    or the labels it was made with. Renaming a field or a category, shown or
    hidden, leaves every result up to date; changing a filtered user field's
    values, merging or deleting a category in it, or deleting a filtered field
    (whose filter then hides nothing: the `filters` value itself does not change)
    makes it out of date.
  - *Filters*: the entry of the view the step acted in, each category it hides
    or keeps named by what no rename changes, in the names of the value's own
    state (`filtersPart`): a category of a file's field by its own label (a
    rename's original), one of a user field by its place among the field's
    categories (its code). The owner says `named: true`; `parts.same` hands it the
    `field-overlays` value beside each value, and provenance looks for the cause
    among the steps that changed either domain.
  - *Highlight pages*: the cells of the pages (each page by id, its groups
    switched on by id, their cells), never names, colors, labels, order or the
    page shown.
  - *Expression values*: a computation reads the target, and the whole value
    where a gene's range filter decides the visible cells it took (a switch
    turned moves the cells the range keeps). A highlight of the visible cells
    reads them only where a gene's values decide what it took.
  - *The data mapping*: a step that says nothing it followed and took the
    visible cells (a highlight of them) follows what those follow and what a gene
    it names is read through.
  - *The open cells* (`cells`): a computation reads `open` alone (its values are
    its source's), as does a highlight of the visible cells that no gene's values
    decide; how many cells genes were read for decides only the genes' values as
    shown.

#### What a session file says is out of date

A session file carries the history's own reading of what is out of date, so
Python and R read it rather than compare values themselves.

- **The manifest's `stale`** (the history model's `Session.stale`, model
  version 4): every step stale at its tracker's head in the file, tracker by
  tracker in the file's order, then in path order. Each is a `StaleStep`
  `{tracker, step, cause, inputs}`, and each input a `StaleInput` `{input,
  cause, during, reason}`: the input that changed (a state domain, or `history`
  for the branch a kept view shows), the step since which it is not what the
  step read, whether it changed while the step's result was computed (its cause
  before the step), and the sentence `history.stale` says. The step's `cause`
  is the earliest of its inputs' causes. The file holds the key only when a step
  is stale (`history-file.js` `staleOf`, as `computed`), so a file of a history
  no comparison makes stale, and every starting view the datasets publish, is
  byte for byte as before.
- **One rule, one home.** `app/history/provenance.js` `staleSteps(tracker,
  headId, options)` turns `staleOnPath` into those records; `stalenessOptions`
  says once what staleness asks of a history (captures, prepares, the owners'
  parts, a kept view's branch), and the history's own actions use it. A writer
  is given the reading and never computes its own. A Save or a Share
  (`share-scope.js` `writeSharedHistory`) asks `history.staleAt(tracker, head)`
  at the head the file shows of each tracker (a tracker cut to some branches may
  show another head than the history) and writes `sharedStale(shared,
  staleAt)`; a state shared alone holds none. It is read on the history's own
  trackers and pool: a share stores some values under other hashes (results left
  out, times mapped), which name the same parts, and only the history holds the
  parts' cache. A library export (a saved state of this browser written as a
  session chunk, with no history in memory) reads it by the same rule over the
  saved state's values and the page's state owners (`staleOfRecords`). A
  starting view holds one root and no step: none. `writeHistoryFile` takes
  `stale` with no default, so no writer says "nothing is stale" by omission.
- **Checked whole, in three languages.** `validateSession` (`checkStale`),
  Python's `_history_rules._check_stale` and R's `.history_check_stale` refuse a
  stale list that does not hold on the file's steps: a tracker it does not hold,
  trackers or steps out of order or twice, a step off the path to its head or no
  longer applied, no input, inputs out of order or twice, an input the step did
  not read, a cause off the path or the step itself, `during` that disagrees with
  where the cause is, `history` with a cause, a step cause that is not the
  earliest; and each reader refuses a `stale` key present and empty (a file of
  no stale step leaves it out). The web reader leaves unchecked
  an entry naming a domain this version lacks (another version's reading) and
  derives staleness itself.
- **The packages read it.** Python's `tracker.stale()` answers `[{"step",
  "cause", "inputs", "reasons"}]`, `step.stale` `{"cause", "inputs", "reasons"}`
  or `None`, the step table's `stale` column follows it, and `session.stale`
  holds the records; R's `cellucid_stale()` answers `list(step, cause, inputs,
  reasons)` each, `cellucid_steps()$stale` follows it, and `session$stale` holds
  the records. `inputs` can name `history`, which is no domain.

**A delete applies again only what needs it** (`app/history/delete-restore.js`).
A step's inputs are the ones it recorded (what its action's `reading` or its plan
took) and the catalog's `context`, never every declared input. Each is compared
by the part its owner names (`parts.js` `partIn`): in the names of each state for
a `named` owner (the filters' categories), and with the part's user-field ids put
into each state's canonical form (`history.js` `canonicalIds`).

**Steps of another version on import** (`app/session/app-stamp.js`
`foreignActions(stamps, catalog)`). For a step it answers the sentence when this
catalogue cannot replay it as recorded (a type it lacks; a version newer than its
own; the version it is at, which the file did not stamp or stamped with another
parameters shape), else null. An import (`importTrackers`' `stamps`) keeps those
steps in memory by tracker and step id (its Recently deleted too), counts them in
its notice ("2 steps: Recorded with another version (0.9.8): shown, not
replayable."), and restores their values; a replay of the file
(`readReplayPlan`'s `stamps`) or of the imported tracker, and a delete's
re-apply, keep each one flagged with the sentence and never dispatch it.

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
- **A step's names are resolved as it found the state, once for the record and
  every comparison** (2026-11-20). Recording resolved them in everything shown,
  a comparison in the step's `before` alone (the domains it changed): a Marker
  genes run changes the analyses and reads the mapping, so at a comparison the
  mapping was not at hand, the run named the grouping column and not
  `var/highly_variable_2`, and another selection under that key left it up to
  date. One function for both (`arraysOfStep`) makes them the same arrays.
- **A computation's plan records what it read, the visible cells included, and
  its roles as it reads them** (2026-11-20). `positionsOf('visible')` recorded
  the filters, the hidden cells and the views only, so a run on the visible cells
  stayed up to date when another latent space was computed under the mapped key
  with an outlier filter on. The roles are decided as the plan reads them, not
  declared statically: a run on the visible cells with no outlier filter is not
  marked out of date by a latent space mapped later; and `followed` names every
  role read, not only the inputs left to Automatic.
- **Every part a step reads through its cells is what decides them**
  (2026-11-21). With the visible cells' reads declared whole, a computation on
  them read `field-overlays`, whose owner gave no part, and the history compared
  it whole: "Renamed 0 to type1 in leiden" made workflow 1's gene selection, PCA,
  graph, UMAP and Leiden out of date, against provenance's own rule that a rename
  makes no result less current. The owner gains `partRead`/`part`, and the
  visible cells' plan reads `field-overlays`, `expression` and `mapping` only
  while the filters make them decide; the second alone could not serve the
  actions that are not prepared (a highlight, an analysis), whose reads are
  declared. A deleted field keeps its filter in the `filters` value and the
  visibility pass skips it, so deletion is part of what a field decides. A
  category a filter hides, renamed, changes `filters` and `field-overlays` in
  one step and moves no cell: compared in the names of their own state, the
  filters do not see the label, and a filter whose labels come back to the same
  text after renames and other hides names other categories, which only the
  names tell. A user field's categories are renamed in place, so they are named
  by their place, the code its cells hold. Weighed against naming the filtered
  fields as stored arrays by the name shown (a filter can name a deleted field,
  whose name a live field may then carry) and against a gate on "found the
  filters" alone (`filter.outlier` changes the filters and reads its own field).
- **A step records the inputs it took** (2026-11-21). An analysis declared
  `RESULT_INPUTS` for every step, so one on every cell was out of date after a
  category was hidden; `reading(params, before)` narrows a step's record to what
  it took, as a prepared action's plan does.

- **The app writes its reading of what is out of date; Python and R take it**
  (2026-11-21). The part a step read of a value is told by the web app's state
  owners (the field a filter hides cells by, the categories it hides by their
  identity, the pages' cells, the roles a computation followed). Python and R
  compared whole values, so a notebook reported a Marker genes run out of date
  after a merge that makes a column of its own, which the app shows up to
  date, and a highlight stale from a rename, which the app reads stale only
  from the later step that changed its cells. Porting the owners' parts to
  two languages would make three homes of the rule and could not work on a
  session shared as its steps only, which holds no values to compare; a field on
  the model's `Tracker` or `Step` would make every autosaved record carry
  derived state that a move makes wrong. The reading is taken at the head the
  file shows, on the history's own values, and each input carries the app's
  sentence, as a step carries its label, so the words have one home.
- **A delete reads the record** (2026-11-21). The record holds what `reading`
  took and what a plan read, the one thing every later comparison asks. A delete
  that re-applied every declared input ran a Marker genes run on every cell again
  for a filter it never read; one that compared canonical values (user fields
  renamed `user_1`, …) by a part naming a user field by its real id found no
  field on either side, so deleting a step that changed the values of a column a
  filter hides cells by left a highlight of the visible cells showing the old
  cells. Calling `reading` again at the delete would need the state the step
  found, which the record already names.
- **Steps a file recorded with another version are known for the page's life**
  (2026-11-21). Only the file's stamps tell an equal version with another
  parameters shape apart, so the import keeps the steps by id in memory and
  writes nothing into their records: a sentence in each step's `reason` would be
  wrong once this browser runs the version that wrote the file, and the stamps
  in the import's link would be a model change in three languages for a case
  only two builds of one version can make.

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
- **An analysis's result line says Out of date without saying that other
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
- **An analysis reads every highlight page** (by their cells): the pages it
  compares are named by id inside each UI's settings record, which no shared rule
  reads, so one page's cells changed marks an analysis of other pages out of
  date.
- **The steps a file recorded with an action this catalogue cannot replay are
  known while the page that imported it is open.** After a reload, a type the
  catalogue lacks and a newer version are still caught by the catalogue
  (`replayableParams`), and an equal version with another parameters shape (only
  two builds of one version can make one: the action-versions contract holds
  every shape change to a new version) is refused by the dispatcher's parameter
  check when dispatched. A line in the State panel's step details would need the
  panel to ask the history.
- **A library export reads staleness with the page's state owners**
  (`getStateDomains()`): it runs from the page, where they are installed at
  start. The golden generator and the test helpers make the page's owners over no
  page (`tests/helpers/owners-without-page.mjs`): settings and layout read the
  page's document when made and name no part, so they are compared whole, as on
  the page.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The value | `app/compute/computed-value.js` | `computed-domain-contract` |
| The page's computed data | `app/compute/computed-data.js` | `computed-domain-contract` (a move, a re-read, a load over a real computation, a result the file holds), browser `computed-domain.spec` (on `compute.neighbors`, `compute.leiden`, `compute.umap`, `compute.remove`) |
| The owner; the mapping by roles | `app/state/domains/computed.js`, `app/state/domains/mapping.js` (`MAPPING_ROLES`, `partRead`, `part`), `app/actions/domains.js` (`DERIVED_DOMAINS`) | `computed-domain-contract`, browser `state-domains-roundtrip.spec` |
| Fields entering and leaving the lists | `app/state/managers/field/dataset-fields.js` (`adoptObsFields`) | `computed-domain-contract`, browser `compute-first-class.spec` |
| References | `app/compute/refs.js`, `app/history/dataset-history.js`, `app/history/autosave.js` | `computed-domain-contract`, browser `compute-long-day.spec` |
| The session fingerprint | `app/session/session-context.js` (`verifySessionFingerprint`) | `computed-travel-contract`, browser `computed-session.spec` |
| What a session file says is out of date | `app/history/provenance.js` (`staleSteps`, `stalenessOptions`, `staleOfRecords`), `app/history/history.js` (`staleAt`), `app/history/model.js` (`StaleStep`, `StaleInput`, `checkStale`), `app/session/history-file.js` (`staleOf`), `app/session/share-scope.js` (`writeSharedHistory`, `sharedStale`), `app/library/library-file.js`; cellucid-python `history.py`, `_history_rules.py`; cellucid-r `R/history.R`, `R/history-rules.R` | `history-model-contract` (every refusal of `checkStale`), `computed-domain-contract` (the saved session's reading after renames and after a filtered column's values change), `session-history-file`; Python `test_sessions.py`, `test_history_model.py`; R `test-sessions.R`, `test-history-model.R` |
| A delete's re-apply; steps of another version | `app/history/delete-restore.js`, `app/history/parts.js` (`partIn`), `app/history/history.js` (`canonicalIds`, `importTrackers`), `app/session/app-stamp.js` (`foreignActions`) | `computed-domain-contract` (a delete applies again only the steps whose part it changed), `session-history-file` (`foreignActions` a step), `history-replay-other-dataset` (a step of another shape flagged by a replay, counted on import, flagged by a delete's re-apply, never dispatched) |
| An analysis's option that names a column; a run's `names` and `followed` | `app/analysis/options/option-schema.js`, `*-options.js`, `app/actions/definitions/analysis.js`, `app/analysis/actions.js` | `analysis-options-schema-contract`, `computed-domain-contract` |
| An analysis result is the groups it ran on | `app/analysis/shared/analysis-result-session.js`, `app/analysis/genes-panel/genes-panel-controller.js` (`markerGroupId`) | `analysis-session-results-contract`, browser `compute-first-class.spec` (`markers-kept`, `composition-kept`) |
| The analyses' part of a run; what Quick and Detailed follow; settings kept over a data change | `app/state/domains/analysis.js` (`analysisPartMade`, `analysisPart`), `app/analysis/options/analysis-modes.js` (`follows`, `computed`), `app/analysis/shared/analysis-result-codec.js` (`writeOutResultRefs`), `app/analysis/ui/base-analysis-ui.js`, `app/analysis/ui/analysis-ui-manager.js` (`_dropUnselectablePages`) | `analysis-session-options-roundtrip`, `analysis-session-results-contract`, `computed-domain-contract`, `analysis-options-schema-contract`; browser `compute-first-class.spec`, `actions-settings-layout-analysis.spec` |
| A carried view settles what it put back | `app/session/view-carry.js` | `computed-domain-contract` |
| What a step read; the parts that decide its cells | `app/history/parts.js` (`arraysOfStep`, `foundBy`), `app/history/history.js` (`withNamedArrays`, `reading`), `app/actions/definitions/params.js` (`visibleCellsFollow`, `arraysOfVisibleCells`, `tookVisibleCells`, `visibleCellsFound`), `app/compute/resolve.js` (`planInto`), `app/compute/computed-value.js` (`computedPartRead`), `app/state/domains/` (the owners' `partRead`, `part`; `filtersPart`) | `computed-domain-contract` (a run kept to the highly variable genes; a run on the visible cells and a highlight of them; a computation on categories of a computed column; a latent space mapped with the outlier filter on and off), `compute-history-contract`, browser `compute-workflow-counts.spec` (a rename makes no result out of date), `compute-first-class.spec` |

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
  (`fillMs`, fitted to the fills of that kind the page measured, `noteFill`;
  `run.js` times them the same way, from the first asked to the last
  answered). A fill's kind (`fillKindOf`) is its input's kind, its part for the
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
  (`STATED_LANDING`, `noteLanded`), and for a result asked to be shown a time an
  element it shows (an embedding the view in focus takes, a column it is colored
  by; each is loaded and drawn): what this page's shown landings took beyond
  their mount, an element shown. Which elements a shown landing shows is one
  rule, `landing.js` `showsElement`, which the landing and the price both read.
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
  inside it, the wait for the pool's workers to start, its steps on the chain
  (their fills among them), storing and landing; and what of it came before the
  chain opened. Its size does not depend on the method or the data (7 to 40 ms on
  this machine, Measurements), so the price adds the median of the latest
  actions this page measured (`noteAction`; the median, because an action that
  waited for another on its state, or for a gesture to settle, says nothing of
  the next), or before any, as this machine measured (`STATED_ACTION`: 25 ms, 12
  ms of it before the chain opens), once for each plan that computes.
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
though not mounted) costs nothing and says `reuse`. A run that may not
finish here is priced all the same, with why (`limit`) and the number of
cells it would fit at (`smaller`).

**Memory at the peak** (`peakBytes`): the engine's peak (the chain's arenas,
{ref}`compute-record-engine`) plus, of every step of the plans that compute, the
most that step's fills hold together (`price.js` `fillsHeldOf`,
`fillsPeakBytes`). A step's fills run at the same time: the engine asks for
every input of a step at once (`kernel-run.js` `Chain.run`), and the reader
worker serves them interleaved, so they are summed, not maxed. Each fill is
priced by the rule it counts by (`fill-held.js` `fillHeldBytes`,
{ref}`compute-record-mounted`), its parts at the most a fill of its size can hold
(`fillPartsMost`), from what the plan knows: the scope's cells and whether they
are every cell of the dataset (the plan's scope carries the dataset's cells,
`datasetCells`), the array handed over (the engine's price says each step's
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
some cells is a gather of their rows and their lookups, which reading every
cell is not, so a share of fewer cells can hold more of the reader than every
cell: the one exception to "a share never costs more than a larger share".
Within a share (the smaller run a limit offers, which says its peak with its
fills too), it holds.

**A chain cut where a selection is made.** A pass cannot be cut before its
genes are known, so a run's chain stops before a plan whose pass reads a gene
selection an earlier plan of the run makes (`run.js` `chainSplit`); that plan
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
| 2026-11-20 | A price counts a start of the pool's workers under way for what is left of it when the run opens its chain, and what a method's action spends of its own | QC flags' first price on the PBMC was either 65 to 80 ms or 33 to 37 ms for runs of 51 to 81 ms, by the moment it was asked: within about 40 ms of QC landing it counted the gang's restart whole (the pool's whole start, 38 to 45 ms) though 0 to 2 ms of it was left, and the run reached its chain 10 to 25 ms later, after the restart had ended. With no restart under way the price was 15 to 40 ms short: no term counted the action's stages (its plans, its claim, its step's record; 18 to 38 ms on that run), and the engine's estimate was not the missing part (the gang's start of a step, 1 to 4 ms, is under the step's fills) | A wider bar for small steps; refitting a stated rate to the probe; a fixed per-step constant in the engine (the time is the action's, spent outside the chain, and the same for every method) |
| 2026-11-20 | Storing is priced a time an element and a time a byte, and a shown landing a time an element shown | A step priced from one earlier step's store and landing (QC flags from QC metrics) carried that step's mix: the store's per-result part (6 ms) and per-byte rate took QC's twenty elements' round trips as bytes, pricing QC flags' store of three elements at 16.5 ms for 4 ms; and QC's landing shown in the workflow walk (14 columns each loaded and colored by: 201 ms) priced QC flags' at 49 ms for 28, while a landing not shown (QC's, 20 to 31 ms) priced it at 5 to 8 ms for 9 to 23. Measured across the Prepare steps: 1.5 ms an element and 1.5 ms a MB stored, no fixed part; a landing 8 ms and 0.8 ms an element, and 12.6 ms an element shown | A per-result store time (the data has none); one landing rate for shown and unshown results (a factor of 8 apart an element) |
| 2026-11-20 | Which elements a shown landing shows is one rule, `landing.js` `showsElement`, which the landing and the price both read | `price.js` restated the landing's branches that push to what is shown | A rule in each |
| 2026-11-20 | The pool's start before any is measured is 4.5 ms a worker | Measured from the bundle (a worker one file), eight workers started in 27 to 48 ms, median 35.6 ms, in 20 first starts at a load of 1.4 to 5.7; the stated 25 ms a worker (200 ms for eight) was a start from the sources, tens of module files a worker | The stated start alone (it moved QC metrics' first price further under its run while the read term was short) |
| 2026-11-20 | A plan that reads an expression matrix waits for the catalog's completion under way, which the state settles on every path; whether a matrix holds counts is `null` until the catalog has read it | Before, the catalog said `counts: false` until it completed, and a run left to Automatic resolved on counts not known: on a file with a counts layer and a normalised `X`, such a run read `X` where one a moment later read the layer. The completion also says whether the values refute the log1p record, which a gene selection on stored values reads back (`log_base`), so the wait is for every matrix a plan reads; the state owns it because the run, the form and the price ask the same state | Waiting only when a candidate's counts were not known (a resize lists its catalog unread again, so the condition held almost always, and it missed the log1p refutation); a run that retries a failed completion (the adapter keeps no failed completion, and the next completion asks it) |
| 2026-11-21 | The price's peak adds, beside the chain's arenas, the step whose fills hold the most together, each fill by the rule it counts by | The price was the arena plus the larger of one pass's reader bytes and a graph's check bytes, and no other fill was in it, while the fills of a step run at once beside the arena: one WebKit shared Prepare run of eighteen said "flags: priced 105,720,944 bytes at its peak, the memory model counted 229,904,820" (a fill of the sample field beside the arena). A step's fills overlap each other as well as the arena (QC flags reads up to seven columns at once), so they are summed: the largest single fill would leave the price under the count whenever two are caught together | The largest fill that overlaps the arena; a reader round trip at price time |
| 2026-11-21 | A plan's input says whether it is read on its result's own rows (`ownRows`) | A result column read on its own rows looks up no row and its pieces carry none; without it the price would assume each of QC flags' six metric fills builds the scope's rows of a priority-ordered file (6.7 MB each on Suo), over twice the arena the step is measured against | Every fill priced as if it looked up its rows |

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
from the bundle (`STATED_WORKER_START_MS`, Decisions).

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
- **Show when done sees only what the history records**: while recording is
  paused, or a domain's recording is off, nothing holds a result back.
- **A camera glide is stopped** when a run asked with Show when done ends
  its work (the gesture is settled before the landing is judged).
- **A replay of steps from another history shows a step that was held back
  when it was recorded**: the replay finds no record here and shows what the
  step asked.
- **`downloadBytes` counts the arrays a run is handed as stored**, also when
  the browser already holds them (the status line reads `fetchBytes` instead).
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
| The price | `app/compute/price.js` (`besideMs`, `fillKindOf`, `STATED_FILLS`, `STATED_STORE`, `STATED_LANDING`, `actionMs`, `STATED_ACTION`, `noteAction`), `app/compute/landing.js` (`showsElement`), `app/compute/run.js` (`ActionTime`), `app/worker-pool/worker-pool.js` (`startWaitMs`), `numerics/program.js` (`workOf`, `exchangesOf`, `workWithinOf`) | `compute-run-contract` (measured rates, the run's own plan, a share never above a larger one, a matrix whose first values fail once, a held stream never priced above reading it again), `compute-methods-contract` (every phase and exchange a plan makes stated with a rate on each transport), browser `compute-scale.spec` and `compute-workflow-counts.spec` (each step within twice its price; alone) |
| The landing, the rows | `app/compute/landing.js`, `app/compute/results.js` | `compute-history-contract` (Show when done on a real history: nothing between, a person's step, an agent's step, another view in focus, a gesture ended by a settler, a theme change, undo then redo, a second run queued, an agent's call, a run's own chain, a replay elsewhere and in the same history, a delete's re-apply), browser `compute-first-class.spec`, `compute-rows.spec` (a result held back, its card and its row's Show) |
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
like any other, recorded and restored with it. Three families have a method
today: Prepare (QC metrics, QC flags, gene selection, PCA), Neighbors and
embeddings (neighbors, UMAP) and Clustering (Leiden); `analysis.open` is at
version 3, its enumeration following them.

- **A family row** (`ui/family-row.js`) is written once and filled from the
  registry: a Method select (hidden for a family of one), the method's
  options through `renderOptionsForm`, one status line with its (i), Run,
  and Cancel beside Run while a run of the family is under way. The form is
  a draft; Run dispatches `compute.<id>` with every option. A method's
  further options stand open under "More options".
- **The status line** is one line that never wraps, at any sidebar width,
  because it holds only words of a known length (`priceLine`): what is made
  first (one step needed is named, "Needs PCA"; one made again, or two or
  more, are counted, "Updates 1 step first", "Needs 2 steps first"; where
  Automatic passed over a stored latent space, the choice alone, "Needs PCA or
  a latent space"), a download only when the passes fetch over the network
  ("Reads 1.4 GB"), or the cells, and the time in its largest unit, rounded up
  under a minute (`lineTime`: "about 2 s", "about 12 min", "about 1.3 h"; the
  exact time behind the (i); a time not known yet is left off the line and
  said behind the (i)); "Cannot run as set" for a form Run would refuse; "May
  not fit in this browser" for a limit; "Could not price this run" for a price
  that failed without a refusal (a read that does not come back), with its
  sentence behind the (i), nothing of the earlier price kept and Run still
  offered; "<Method> failed" after a failure; while a run is under way its
  title, percent and full countdown ("~3 min 10 s", which fits and moves each
  second), or "Queued, 2nd · <method>". The whole percents passed are taken from
  the product rounded to 12 significant figures (`Math.floor(0.29 × 100)` is
  28). `tests/browser/compute-status-line.spec.mjs` lays out every line
  `priceLine` and `queueLine` can say, with the longest words of each branch,
  in a copy of a row's line at 280 px; the widest price line is "Needs gene
  selection · about 60 min", 191 of 192 px in Chromium.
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
  differences from scanpy; for a Prepare result first its diagnostics,
  {ref}`compute-record-prepare-ui`). A result with more than one show-action
  has one "Use ▾" menu (`openMenu`, keyboard as every menu), so the line holds
  three buttons. A value longer than 16 characters stands on a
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
- **A mount answers only while it stands.** The Analysis panel takes a
  renderer's row down and draws it anew when what its rows computed from is
  gone (another gene list: `resetForDatasetReload`), and what the gone drawing
  started still answers afterwards: a run's dispatch ends when its result
  lands, minutes later; a read of gene names or a category count returns; a
  price returns. Each of those does nothing once its mount is gone
  (`whileMounted` in `ui/family-row.js`; the Computed list's draws check
  `alive`), and a refusal of a run whose row is gone is said where every
  control's refusal is (the notification). The method the row is set to and
  each method's options (the drafts) live with the row, not the mount; a
  mount's form writes the options of the method it was drawn for only
  (`formOf`), and a price says something only for the form it was asked for,
  on its success path and on its failure path alike. A change of the highly
  variable genes alone takes no row down ({doc}`37_decisions_analysis`).
- **The Computed list draws a row anew only when its own facts change**
  (`rowDrawnFrom`: its id, name, state, cells, keys, stale reasons and what
  was computed from it); another row keeps its node and its open details. A
  diagnostic's draws go one at a time (`diagnosticDraws`): a newer pick stops
  the read under way (superseded) and closing the details stops the last
  (closed), through the signal `compute.diagnostic` takes to the reader and the
  analysis worker.
- **The arrays, matrices, labelings, gene columns and results a method can
  read, and the automatic choice of each**, are said once
  (`app/compute/candidates.js`) for the form's selects and for the run's
  resolver; every option kind has its control
  ({ref}`compute-record-prepare-ui`).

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
| 2026-11-17 | A result with more than one show-action has one "Use ▾" menu | A Prepare result can be a latent space, highly variable genes and colours at once; three buttons on a line is what fits the narrowest sidebar | A button a show-action |
| 2026-11-17 | The first-class matrix's Prepare rows have a fixture of their own (`compute-counts-first-class.h5ad`, the counts fixture with scanpy's stored twin of each Prepare structure), and the spec has a test a fixture | A Compute run on it numbers its keys as on a person's file that already holds QC and PCA | Adding counts to the latent-space fixture |
| 2026-11-17 | The control walk holds the reads a run owns (they name its `owner`), of every kind | It held a run by the reads of a latent space and a graph only, so a Prepare run (the matrix stream, gene families) ran past it; holding by read name would also hold a price's or a plot's reads | Holding by the kind of read |
| 2026-11-18 | A failed price without a refusal is a state of the line ("Could not price this run"), and nothing of the earlier price stays | The line kept the previous price's text, steps, Automatic's resolution and Normalized to after a price failed | Keeping the last price |
| 2026-11-19 | Every status line fits the 192 px a row's line has at 280 px, held by laying out every line the price and the queue can say | The line's rule (words of a known length) was never checked against the room it has: 106 lines ran past it, among them "Needs gene selection and PCA · about 1.8 s" (227 px), "Updates neighbors first · about 59.9 s" (196), "Needs 3 steps first · time not known yet" (207) | A line that names two steps beside a time; a compact remaining time on a run's line (it held the line still for a minute) |
| 2026-11-19 | A stored latent space of no recognized name is offered where Automatic plans PCA, as "Needs PCA or a latent space", the key behind the (i) | Neighbors' Automatic planned gene selection and PCA over a latent space the file already stores (`obsm['X_custom']`), and nothing read the plan's `passedOver`; it also held every obsm array usable by shape, so a file holding only `X_umap` would have been offered its UMAP | "Needs gene selection and PCA, or pick X_custom" (a key as long as its author made it, beside a time, runs past the line) |
| 2026-11-19 | Every callback a row's mount starts (a run's end, a read, a price) does nothing once the mount is gone; a form writes the drafts of the method it was drawn for only | Landing a gene selection took the Prepare row down and drew a new one; the gone mount's Run handler then priced again with the row's method of the moment (PCA, chosen in the new drawing) and stored its destroyed gene-selection form's options as PCA's draft, so every later PCA price and run was refused ("PCA: compute.pca options have no option "flavor"."). It failed 8 of 13 alone walks of the PBMC sample | A wait or a retry around the race in the walk; a guard on one callback |
| 2026-11-19 | A refusal of a run whose row is gone is said as any control's refusal (a notification) | The row that would say it is gone, and the one drawn after it did not run anything | Saying nothing |
| 2026-11-19 | The Computed list draws a row anew only when its own facts change (`rowDrawnFrom`) | Every change of any row released every open panel and drew it again: a QC result's plot of every cell was drawn again at each landing and staling of a chain | A list drawn whole on any change |
| 2026-11-19 | A diagnostic's draws go one at a time: a newer pick stops the read under way, closing the details the last | A superseded or closed draw went on reading whole columns (about 4.5 MB and 100 ms a column at Suo), uncounted | The draw left to finish and its result dropped |

### Measurements that justify it

**The rows' states** are walked by `compute-rows.spec` on a 300-cell file
and held, at the sidebar's narrowest (280 px) and widest (560 px) widths, in
three engines, to: no one-line part wider than its box or on two lines, no
row of controls on two rows or running out of its row, nothing outside the
sidebar (`tests/browser/helpers/walk.mjs` `lookAt`, the one walk helper of
the browser specs, which takes its pictures before it asserts, so a state
that breaks the rule leaves its picture; a look changes no state while the
history reads one: it starts once every change asked is recorded and waits
again once its own are put back, and it moves the pointer off the page first).
The family row's
states: priced, "Needs neighbors", refused, running with percent, queued,
cancelled, failed; the Computed list's: empty, ready, queue, out of date,
input changed, not made, pushed, details; a result held back by Show when
done (its row with Show first, and the card, whose Show is pressed from the
keyboard and described by the card's words), and a lasso drawn and not let
go while a result asked with Show lands (the gesture stays under way, the
view and the mapped graph are unchanged, Show is offered). With
`CELLUCID_WALK_DIR` set the walk saves a picture of each state at both
widths in the light and the dark theme, in a folder per test
(`<engine>/<spec>-<line>-<title>/`); the late interface was looked at in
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
| `obs.numbers` | listed continuous, color, a visible range (the cells it shows are those a summary within the range counts, and its reset shows every cell), summarized by another field, a session, a saved AnnData |
| `obs.counts` | listed continuous, color, a session, a saved AnnData |
| `obs.flags` | listed, color, filter, a highlight page made from its flagged value, a session, a saved AnnData |
| `var.numbers` | mapping it as highly variable genes is refused for both twins alike; a session, a saved AnnData |
| `var.selection` | mapped as highly variable genes; Marker genes with "Only genes in: Highly variable" tests only the genes it marks, and the run goes out of date when another selection is computed under the key; its gene plot, the stored twin's drawn from the file's columns (`readVarColumn`); a session, a saved AnnData |
| `var.selection` on a raw-mapped file | a highly variable candidate of `raw.var`, and mapped; a session and a saved AnnData |
| `var.flags` | mapped as highly variable genes, a session, a saved AnnData |
| `obsm.latent` | mapped as the latent space; the latent outlier filter hides as many cells of each category in either space and shows them again; neighbors computed in it; its first two columns enabled from Data mapping and shown in a view, every cell placed; a session, a saved AnnData |
| `varm.loadings` | listed by its result; a session (the reopened dataset saved again holds it as it holds the stored one); a saved AnnData |
| `uns.decomposition` | read as a decomposition record; the variance plot drawn from it through `diagnosticOf` (for the computed twin, the plot the Computed details draw is that plot); listed by its result; a saved AnnData |

It compares answers in forms that do not depend on values (a stored
clustering and a computed one hold other clusters); the reader's contract
holds values against stored twins. The spec has three tests, one a fixture
(`FIRST_CLASS_FIXTURES`: the latent-space rows, the Prepare rows, a raw-mapped
row; `compute-counts-raw.h5ad` stores the `seurat` selection of its genes in
`raw.var['highly_variable']`, so the computed one there is
`highly_variable_2`), and the two Prepare-style tests share one runner
(`walkRows`). Every walk runs and must pass. There is no mark for a walk the
app cannot do yet: a mark hid every other failure behind the one it named (the
gene plot's walk had stopped finding its diagnostic once diagnostics declared
the genes they rank, and the mark kept that from being seen), so a walk that
cannot pass is a defect of the app, fixed at its cause. The diagnostic walks
draw through `diagnosticOf`, the entry the Computed details use, and find the
diagnostic that reads a selection by its declared `elements` and the genes it
ranks (`reads.ranked`), reading a table's flag column by the element's own key
(`highly_variable_2` for a computed twin). A session of recipes is
made before it is saved: the copy writes no recipe, so the `varm.loadings`
session walk saves the reopened dataset after Make, as a person would.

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
  its states and that it stays one line are. A run's phase says "Reading
  <key>" (`run.js`), a key on the one-line status; the status-line spec leaves
  that phase out until the phase says the input's kind instead. The compact
  remaining time says "~60 min" from 59 min 30 s to an hour.
- **No page of the app draws a stored gene selection's plot yet**: the read is
  there for the figure cards, and the first-class walk draws it through the
  diagnostics' own builder.
- **A row is still taken down and drawn anew when the gene list changes**
  (another matrix, gene names, modality or log1p): what it computed from is of
  the earlier list. A run under way then goes on; its result lands, and the row
  drawn anew shows the queue's line and prices from the drafts the row kept.
- **`analytics/tracker.js` and `analytics/schema.js` still list the
  analyses by hand**: an allowlist by design.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The accordion's rows, the renderer seam | `app/analysis/options/analysis-modes.js`, `analysis-rows.js`, `app/analysis/ui/analysis-types/factories.js`, `app/analysis/comparison-module.js` (`registerRowRenderer`, `setRowCount`), `app/analysis/actions.js` | `analysis-single-type-registry-contract`, `analysis-session-results-contract`, browser `analysis-accordion-rows.spec` |
| Compute's sections and what draws them | `app/compute/rows.js`, `app/compute/ui/install.js`, `family-row.js` (`whileMounted`, `formOf`, `lineTime`), `computed-list.js` (`rowDrawnFrom`, `diagnosticDraws`), `app/compute/candidates.js`; `assets/css/components/_analysis.css` | browser `compute-rows.spec` ("Prepare's steps run one after another from its row…": each landing leaves the row open and drawn as it was, each next method priced and run with its own options; "a row drawn anew while its run is under way…"; the failed price), `compute-status-line.spec` (every line at 280 px), `ui-reachability.spec`; `first-view-gene-names-contract` (the analyses reset when the genes change, and kept when only the highly variable genes do) |
| The form's controls for `cells`, `latent`, `graph` | `app/analysis/ui/components/render-options-form.js`, `option-schema.js` | `analysis-options-schema-contract`, browser `compute-rows.spec` |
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

What a session carries is found by the page's name for it (`pageKey`: a
modality's own latent space is `rna:X_pca`, the name the mapping uses), and a
mapping's highly variable genes are not asked of the dataset when a carried
result holds a column of that key on the gene axis and modality the saved
mapping reads. Share's What's inside names the intermediates by their methods'
titles, each once ("Intermediates | 2 (neighbors, PCA), computed again when
first needed"). A share without times leaves out an analysis result's
`computedAt` inside its encoded payload too. A dataset shown with no stored
embedding is bound to its cells by their obs names
({ref}`compute-record-no-embedding`).

**The history model** (`app/history/model.js`, version 3, copied to both
packages' reading models) took wave 1's shapes in one version: the element
slots of the slot table and `modality` on a `ComputedElement`; a gene-axis
element on every gene of its axis; the apply plan's `analysis-result` row and
`AppliedAnalysis {kind: 'markers', key, provenance: {cells, scope,
gene_sample}}`; a modality's element named `<modality>:slot/key`; `CellOrder`
with `embedding` and `dimension` both null (the names basis);
`ExpressionValues.target`. Unknown structures stop a package's plan before any
row ("update the package").

**The golden histories** (`scripts/generate-history-golden.mjs`, the dataset in
`scripts/history-golden-dataset.mjs`): 600 cells of three types with the counts
of 40 genes drawn by the counter-based generator (so every machine draws the
same integers), planted marker genes, mitochondrial and ribosomal genes and one
gene no cell expresses. A branch "Prepare" sets the median target and runs QC
metrics, QC flags, gene selection (with batches, so `var.flags` is written) and
PCA, each by the methods' kernels on the scope's counts, then Marker genes; the
Marker genes results are real version-2 envelopes made by the markers' own
statistics. Every structure of `STRUCTURES` is in the golden. The expected file
holds `apply.with` (the Prepare tip applied to an object holding a foreign
`X_pca`), `apply.analyses`, both cell-order bases and the names' hashes. A MuData
golden (`rna` and a 12-antibody `adt` measured on 500 cells) holds QC metrics
and PCA of `rna` and gene selection of `adt`. The golden's numbers are made by
the app's own code; the web's planner, Python's and R's are compared with the
rows the generator writes by rule.

**The copy** ("Save AnnData with this state…",
`app/history/exports/anndata-copy.js`). The plan has one row an element,
before every other row. The copy is written from the reader's presented
root, where a mounted result is an element beside the file's own, so each is
streamed from the computed store onto the file's rows by the code that reads
it. `uns['cellucid']['computed']` records each result written: `{id, method,
recipe, keys}`, as JSON text. A file opened later says by that record which
results it holds ({ref}`compute-record-domain`).

- **One row an element, named by `elementKey`** (`rna:obsm/X_pca`,
  `raw.var/highly_variable`), planned against what the file holds **in that
  slot of that modality** (or of raw's genes): `readCopyTarget` lists the keys
  of every slot of the slot table by modality, and the plan asks
  `keysOf({slot, modality})`. A modality's computed `obs`, `obsm` and `uns`
  elements are written into the modality from its mounted group; the global
  `<m>:<key>` columns are left out, as for a stored modality column.
- **Letter case folded.** A key the file holds that differs from a computed
  element's only in letter case or Unicode form (`x_pca` beside `X_pca`) is a
  `not-applied` row ("The object has obsm['x_pca'], which differs only in
  letter case from obsm['X_pca']; it is never replaced."): a file system takes
  the two for one folder.
- **The `with` rule.** An element whose structure is written only with a latent
  of its result (PCA's loadings and record) is `not-applied` when that latent
  is ("Written with obsm['X_pca'], which is not applied."); a not-applied row's
  element is left out of the copy.
- **`cells` on every axis**: an element on the cells or on the genes counts the
  cells its result was computed on; an `uns` record keeps null.
- **Marker genes as scanpy keeps them.** For each Marker genes result of the
  step's `analysis` value (the docked panel's, then each window's in order), one
  `analysis-result` row and one record, `uns['rank_genes_groups']`, the next
  `rank_genes_groups_2`, …, made by the one conversion
  `app/analysis/shared/rank-genes-groups.js` `rankGenesGroupsOf`: `params`
  (`groupby`, `reference`, `method`, `use_raw`, `layer` when it read one,
  `corr_method`); `names`, `scores` and `logfoldchanges` (`<f4`), `pvals` and
  `pvals_adj` (`<f8`) as record arrays (one field a tested group, one row a
  gene; a group's tested genes by score, then those it has no test for with NaN;
  text fixed-width `<U<n>`); `pts`, `pts_rest` as data frames. Gene names are
  the var index's. Statuses: `write`, `unchanged` (the record
  `uns['cellucid']['analyses']` lists the key and the file's record holds the
  same values: read back and compared), `replace`, `not-applied` (other values
  and no overwrite, a result a shared session left out, an envelope of another
  layout, a group no file can name, a gene named twice); a key the file holds
  that the record does not list is the file's own, and the result takes the next
  number. What it was computed on is never in scanpy's `params`: the row's
  `cells` and its note ("Computed on 350 of the 600 cells (the cells genes were
  read for)."), and `uns['cellucid']['analyses']` holds `{kind: 'markers', key,
  provenance: {cells, scope, gene_sample}}`, `scope` the digest of the open
  cells it was computed among.
- **Two leaves JSON has no form for**: `CopyChanges.uns` values take
  `{$records: {rows, fields}}` (a record array, `encoding-type: rec-array`,
  packed by `write/records.js`, the one packing loop, through the memory model)
  and `{$frame: {index, columns}}` (a data frame of numbers), checked whole
  before a byte is written.
- **A record's arrays keep their dtype end to end**: an array leaf of an `uns`
  record is written in the dtype of the part the session carries, in the store,
  the session, the copy and both packages (QC flags' threshold `cells` are
  float64 from the kernel on); a scalar leaf as JSON gives it (a whole number
  int64, any other number float64, a boolean bool).

**Python and R** (`anndata_session/_computed.py`, `R/session-computed.R`)
plan the same rows from the same value and `manifest.computed`, and write
each element by its structure from `computed-structures.json` (schema 2):
one writer for each pair of form and axis of a structure's slot. They compute
nothing. A row's status is `write`, `unchanged` (the object records the same
result id under that key), `replace` (an earlier apply's key, with
`overwrite`), or `not-applied` (the key is the object's own, or held in
another letter case; or an earlier apply's without `overwrite`; or only the
recipe is at hand; or written with a latent that is not applied; or a place the
object has not). Both plan and write every structure and the Marker genes
results row for row as the browser's copy does, held by the shared golden
history, a MuData golden and two small shared fixtures (the analysis result
codec's cases, a folded row):

- **Python** (`anndata_session/_computed.py`, one function `_place`; `_mudata.py`;
  `_rank_genes_groups.py`; `_analysis_codec.py`, a port of the web's analysis
  result codec): a modality's per-cell element is written on the modality's own
  rows in `mdata.mod[m]` through the MuData's `obsmap`; raw's gene axis in place
  (`adata.raw.var[key] = …`; anndata 0.12 accepts only an AnnData for
  `adata.raw =`), kept through `write_h5ad` and `write_zarr`; a record array as
  an `np.recarray`; the names basis of the cell order checked by MurmurHash3 of
  each name, vectorised by byte length, sharing one implementation of the lane
  sums with the embedding digest.
- **R** (`R/session-computed.R` `.computed_place`; `R/analysis-codec.R`;
  `R/rank-genes-groups.R`): an R object has one cell frame, so a cell column is a
  `meta.data`/`colData` column and a modality's is `<key>_<modality>` there
  (Seurat's `nCount_RNA` convention); a gene column is the feature metadata of
  the genes it is of (a Seurat assay, Assay and Assay5 alike; `rowData` of the
  main experiment or an altExp); a gene selection also sets the assay's
  `VariableFeatures()` when the assay holds none of its own or exactly what the
  replaced column marked; an embedding or latent is a Seurat reduction (lower
  case, `pca`) or a `reducedDim` under scater's names (`PCA`, `UMAP`, `TSNE`),
  `<name>_<modality>` for a modality other than the default; PCA's loadings are
  the reduction's `feature.loadings` or the reducedDim's `rotation` (the genes
  the method used, named by gene), its variance the reduction's `stdev` or
  `percentVar`; a record goes to `misc`/`metadata`; Marker genes' record arrays
  are data frames. An object with no place for an element (a SummarizedExperiment
  for an embedding; any R object for `raw.var`) is a row that says so.

**Gene-set columns follow the step's mapping.** A gene set an apply or a
browser copy writes is one boolean column, `cellucid_gene_set__<name>`, on the
gene axis of the matrix the **step's** data mapping reads: `var` for `X` and
every layer, `raw.var` for `raw.X` (whose genes are `raw/var`, often more than
`var`'s after `adata.raw = adata`), of the mapping's modality in a MuData:
where a computed gene-axis output of the same matrix goes, so the two cannot
disagree. A mapping that reads no expression matrix marks nothing: the sets stay
in `uns['cellucid']['gene_sets']`, said in one line. The web copy decides the
frame once (`anndata-copy.js` `geneSetFrame(mapping)`: `varAxisOf` of the
mapping's matrix, `slotOnGeneAxis('var', axis)`), checks the frame's own
columns through the target's `keysOf({slot, modality})`, and emits
`CopyChanges.varAxis` (`'var'|'raw'`) beside `varModality`; `changes.js`
checks the columns against that frame ("The dataset has no raw.var frame to
add columns to." when it has none) and `copy.js` writes every data frame of an
AnnData group (`obs`, `var`, `raw/var`) through one `copyFrame`, which writes
the order of the columns actually written. Python places the frame with
`_computed._place` and writes each column with `_computed.write_column` (the one
frame-column writer `write_computed` uses too; the raw matrix's frame in
place). R has no raw matrix (every R reader presents one matrix a modality, so
only a session saved on an AnnData can read `raw`): it keeps such a step's sets
in the record and says why, as its computed `raw.var` elements are not applied.
All three read the step's mapping (the saved one when the step holds none);
the golden history's branch "Raw genes" (`mapping.set` to `raw`, then a set
naming a gene only the raw matrix has) holds it, and every apply entry says its
`var_axis`.

**Two name tables, each with one home.** Tables the web app and both packages
must agree on are rendered by `scripts/generate-protocol-documents.mjs` from
their modules and copied by `scripts/sync-shared-files.mjs`, as the input
formats and the structure table are:

- **scater's reducedDim names** (`tests/fixtures/reduced-dim-names.json`, from
  `data/anndata/transcode/sce.js` `SCATER_REDUCED_DIMS`; cellucid-r's
  `inst/reduced_dim_names.json`): `X_pca` is `PCA`, `X_umap` `UMAP`, `X_tsne`
  `TSNE`; any other reducedDim `<name>` is `X_<name>`, its case kept. The web's
  SingleCellExperiment transcoder and cellucid-r's `.dataset_from()` read a
  reducedDim `PCA` as `obsm['X_pca']`, and cellucid-r's apply writes `X_pca` as
  `reducedDim(x, "PCA")` and decides whether the object holds it by the same
  rule (`.computed_held`), so an object a session was applied to, viewed again,
  shows the session's keys. Of two reducedDims read as one key (a `umap`
  beside `UMAP`), the first in the object's order is read and the other named
  in a note, in the web and in R alike.
- **scanpy's names of a Marker genes result's test and correction**
  (`tests/fixtures/rank-genes-groups-names.json`, from
  `app/analysis/shared/rank-genes-groups.js` `SCANPY_METHODS` and
  `SCANPY_CORRECTIONS`; shipped by cellucid-python as
  `rank_genes_groups_names.json` and cellucid-r as
  `inst/rank_genes_groups_names.json`). The three writers of
  `uns['rank_genes_groups']` read it (`rankGenesGroupsOf`, Python's
  `scanpy_names()`, R's `.scanpy_names()`), each taking only the table's own
  rows (the web's `Object.hasOwn`), and the Marker genes and Differential
  expression forms take their choices from its rows, keeping their own labels;
  the statistics' test list is its keys (`gene-statistics.js` `TEST_METHODS`).
  The scanpy parity test reads the table backwards: each scanpy reference case
  runs the Cellucid test and correction its scanpy names map to, and the cases
  cover every row, so the table is checked against scanpy itself.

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
| 2026-11-17 | A computed element is never written over a key the file holds in another letter case; the planner folds, the targets list keys as they are | A file system takes the two for one folder, so writing both breaks the file, and replacing the person's element is not allowed either | Exact keys; folding in each target |
| 2026-11-17 | Marker genes results are written on save as scanpy's `uns['rank_genes_groups']` (a workflow ends with markers) | `sc.get.rank_genes_groups_df` and `sc.pl.rank_genes_groups` read the copy as their own | A record of Cellucid's own shape |
| 2026-11-17 | What a Marker genes result was computed on is in the row and in `uns['cellucid']['analyses']`, never in scanpy's `params`; the record's `scope` is the open cells' digest | scanpy's readers own `params`. A Marker genes result keeps its groups' counts, not its cells, and Python and R plan from the session alone: the open cells' digest is the one all three can make | The digest of the run's own cells |
| 2026-11-17 | `unchanged` reads the earlier record back and compares values | Only a key the record lists is read, once a copy | A hash of the bytes |
| 2026-11-17 | Record packing is one function outside the element writer (`write/records.js`), through the memory model | An uncounted `new Uint8Array` was refused by the allocation contract, and counting it in the writer would have pulled its imports into the `computed` code closure | Packing in `element-writer.js`; the copy's own loop |
| 2026-11-17 | The names basis of a session only when no stored embedding is enabled | Every existing session keeps its bytes, and a dataset with a stored embedding keeps the stronger check | A names digest always |
| 2026-11-17 | One rule for "the gene axis the mapping reads" (`mappedGeneSlot`, in `app/actions/param-names.js` since 2026-11-20), read by the session code | Not a second copy in the sessions | Its own rule in the session |
| 2026-11-17 | Python writes raw's gene axis in place; R names reductions by scater's names (`PCA`, `UMAP`) and Seurat's (`pca`) | anndata 0.12 has no setter for `Raw`'s frame and refuses `adata.raw =` an AnnData built from it; scater and Seurat keep those names | Rebuilding `Raw`; one name for both |
| 2026-11-17 | R's `VariableFeatures()` follows only a selection Cellucid owns | A person's own variable features are never replaced, and a replaced selection's genes are not left stale | "Only when the assay has none" |
| 2026-11-17 | PCA's loadings in R hold only the genes the method used | Seurat's `RunPCA` and scater keep only those; a row of zeros would read as a gene with no loading | Every gene a row |
| 2026-11-17 | The golden's numbers are made by the app's own code, and its expected rows are written by rule | A planner change and a rule change disagree loudly | A golden written by hand |
| 2026-11-18 | A gene set is marked on the gene axis of the matrix the step's own mapping reads, in the web copy, Python and R | The web planner read the step's mapping, the packages the session's saved one (but the step's for a Marker genes result's matrix): a step that changed the mapping (to `raw`, or to another modality, as the MuData golden does) had the same set placed on different axes. On a raw-mapped dataset a set was kept in `uns` only | The saved mapping; the record only |
| 2026-11-18 | `varAxis`, not a slot name, in `CopyChanges`; every frame copied by one `copyFrame` | The copy's vocabulary for a gene axis is `element-slots.js`'s, and the frame's path comes from `ELEMENT_SLOTS`, so no slot list is restated. `raw/var` was copied node by node, its `column-order` as stored even when a child was renamed for a store | `varColumns` kept beside a new `varAxis` (it restates `elements` and adds a parameter to three pass-through layers) |
| 2026-11-18 | scater's reducedDim names and scanpy's test and correction names each have one home in the web repository, rendered for the packages; every generated home is checked byte for byte against its module (`shared-files-contract`) | R's apply wrote `PCA` and both readers read it back as `X_PCA`; the test and correction table was written by hand four times (web, Python, R, the form) and compared with nothing, and `computed-structures.json` had no check of its own | Hand-written copies |
| 2026-11-18 | Of two reducedDims read as one key, the first is read and the other named; a key differing from a table key only in case (`X_UMAP` given as `key_added`) is written as `UMAP` and reads back as `X_umap` | It keeps the object openable in the web and in R alike; an AnnData cannot hold both keys anyway (their folders are one on macOS and Windows) | R's refusal of names that differ in case |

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

**The copy with Prepare results** (2026-11-17, Node, the reader in process
over Suo's store on disk, the computed store on disk as a browser keeps it,
seeded values of the methods' dtypes; each variant twice in its own process,
alone, load 3.6–14):

| A copy of Suo with | Time (two runs) | File | Peak beyond the open dataset |
| --- | --- | --- | --- |
| nothing computed | 23.1 s, 22.0 s | 223.2 MB | 194 MB, 132 MB |
| QC metrics (14 obs, 6 var columns) and PCA (50 components) | 39.9 s, 30.8 s | 337.8 MB | 80 MB, 112 MB |
| the same and a Marker genes result (30 groups × 5,103 genes) | 32.3 s, 31.5 s | 342.7 MB | 121 MB, 115 MB |

`X_pca` (112 MB of float32 at Suo) is the bulk of what the Prepare results
add; it is streamed, so the peak does not grow with it. The Marker genes record
adds 4.9 MB and no measurable time. The spread of one variant (22 to 38 s with
nothing computed across runs) is the disk and the machine's load.

**A session with Prepare results** (Node, Suo, 26 elements of the methods'
shapes and dtypes; load 3.9–5.5):

| Share | Genes | Arrays held | Write | File | Write peak | Open in another browser (peak) |
| --- | --- | --- | --- | --- | --- | --- |
| QC finals (the defaults) | 5,103 | 35.6 MB | 1.91 s | 12.8 MB | 20.7 MB | 0.28 s (37.4 MB) |
| QC finals | 36,601 | 36.9 MB | 1.97 s | 14.1 MB | 21.5 MB | 0.27 s (42.6 MB) |
| QC finals and PCA included | 5,103 | 143.7 MB | 5.60 s | 120.9 MB | 474.5 MB | 0.44 s (440.9 MB) |
| QC finals and PCA included | 36,601 | 151.1 MB | 7.14 s | 127.7 MB | 478.6 MB | 0.67 s (446.8 MB) |

PCA's scores are float32 noise to a compressor (121 MB of 144 MB) and the writer
holds each carried array whole with its compressed bytes: an included PCA costs
about three times its bytes at the peak, which is why PCA is an intermediate and
travels as its recipe by default.

**The golden generator**: 0.88–0.95 s and 217–228 MB with the Prepare branch,
both Marker genes runs and the MuData golden (0.76 s and 154 MB before); the
expected file grew from 243 kB to 1.1 MB.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Arrays in the copy's changes (`obsm`, `obsp`, `varm`, nested `uns`) | Replaced by the mounted view (Decisions) |
| A file form of the `computed` value with the arrays inside it | The page memory this design avoids, and other hashes in the file than in the page |
| `manifest.computed` and the scope's `intermediates` as required keys | Every earlier file became unreadable (Decisions) |
| A not-applied row for a Marker genes key the file holds of its own | The result takes the next number instead: a person's own `rank_genes_groups` and Cellucid's sit side by side |
| Rebuilding Python's `Raw` with `anndata.Raw(adata, X=…, var=…)` | Refused by anndata ("Can only init raw attribute with an AnnData object") |
| Building `pts` frames from dicts keyed by group name | Two groups whose names read alike would merge into one column and hide the collision the check must report |
| Regenerating every SingleCellExperiment corpus file with SingleCellExperiment 1.34.0 | It would have changed `sce.rds`'s bytes, which other tests open, for no gain: only `sce_dense.rds` (with `TSNE` and a `umap` beside `UMAP`) was regenerated |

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
- **`pts` covers the genes a Marker genes result tested**, as `names` does, not
  every gene of the file.
- **`X_UMAP` stays among the UMAP keys** (`data/data-mapping.js` `UMAP_KEYS`,
  Python's `data_mapping.py`, R's `.umap_keys`, the conformance fixture):
  neither reader writes it for scater's `UMAP` any more; it stays for the name
  in capitals a Seurat reduction named `UMAP` gives (reductions keep their case)
  and that a file written elsewhere may carry.
- **A gene-set column's name is compared with the frame's own columns
  exactly**: a column held in another letter case is refused by `changes.js` in
  one sentence rather than reported as the dataset's own, as a computed
  element's folded clash is; the same holds in the packages, and one rule would
  need the three writers.
- **R has no int64**: an int64 part reads as doubles, exact to 2^53 (none is
  written today).
- **Python exports `computed_applied` but not `analyses_applied`**, and R reads
  its analyses record through an internal accessor only.
- **The MuData golden's expected `requires`** is the session header's, while its
  tip colours by `cell_type`; R asserts the plan's own `requires`.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The file | `app/history/model.js` (`ComputedCarried`, `validateCarried`), `app/session/history-file.js` (`computedOf`), `share-scope.js` (`carriedComputed`), `session-serializer.js` (`computedSource`, `keepCarried`) | `computed-travel-contract`, browser `computed-session.spec`, `history-share-results.spec` |
| The copy | `app/history/exports/anndata-copy.js` (`planComputed`, `planAnalyses`), `app/history/anndata-copy-save.js`, `app/analysis/shared/rank-genes-groups.js`, `data/anndata/write/copy-target.js`, `write/changes.js`, `write/records.js`, `write/element-writer.js`, `data/anndata-cellucid-metadata.js` | `computed-copy-contract`, `anndata-copy-contract`, `history-anndata-copy`, `history-anndata-copy-save`, browser `history-anndata-copy.spec` |
| Starting views | `app/session/published-default.js` | `session-starting-view-contract`; cellucid-datasets `tests/session-presets-contract.test.mjs` |
| The two name tables | `data/anndata/transcode/sce.js` (`SCATER_REDUCED_DIMS`), `app/analysis/shared/rank-genes-groups.js` (`SCANPY_METHODS`, `SCANPY_CORRECTIONS`); `scripts/generate-protocol-documents.mjs`, `scripts/shared-files.mjs`; cellucid-r `R/dataset-from.R` (`.reduction_obsm_keys`), `R/session-computed.R` (`.computed_reduction_name`, `.computed_held`); cellucid-python `_rank_genes_groups.py` (`scanpy_names`) | `shared-files-contract` (each generated home its module's text), `analysis-scanpy-rank-genes-parity` (every row against scanpy), `rds-corpus-conformance`; cellucid-r `test-dataset-from.R`, `test-cross-writer.R` |
| Gene-set columns | `app/history/exports/anndata-copy.js` (`geneSetFrame`), `data/anndata/write/changes.js`, `copy.js` (`copyFrame`); cellucid-python `_apply.py`, `_computed.py` (`write_column`); cellucid-r `R/session-apply.R` | `anndata-copy-contract`, `history-golden-fixture` (the branch "Raw genes"), both packages' session tests |
| The golden histories (branches "Computed" and "Prepare", the MuData golden, the analysis codec's cases, the folded row), made by the real kernels | `scripts/generate-history-golden.mjs`, `scripts/history-golden-dataset.mjs` | `history-golden-fixture`, `compute-methods-contract`; both packages read it |
| Python | cellucid-python `src/cellucid/session.py`, `anndata_session/_computed.py`, `_apply.py`, `_mudata.py`, `_rank_genes_groups.py`, `_analysis_codec.py` | cellucid-python `tests/test_session_computed.py`, `tests/test_sessions.py` |
| R | cellucid-r `R/session-file.R`, `R/session-computed.R`, `R/session-apply.R`, `R/analysis-codec.R`, `R/rank-genes-groups.R` | cellucid-r `tests/testthat/test-sessions.R` |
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
  The frame callback records the interval between two frames and nothing else:
  the memory model (`_cellucidMemory`, which sums every holder of every thread,
  5 to 12 ms of script) is sampled at every event of the queue and on a 250 ms
  timer, so a chain shorter than the interval is still counted. Before, the
  callback read the memory model on every frame and added the very frames it
  measured. `compute-run-measure-contract` holds it on a page stand-in whose
  clock, frames, timers, queue and memory model it drives.
- **A kept copy is read with 8 MB in flight.** The reads of a kept result's
  blobs hold at most 8 MB between them beside their count
  (`formats/zarr/stores/mapped.js` `BYTES_IN_FLIGHT`, `stores/common.js`
  `createLimiter`'s `bytesInFlight`): a kept array's 4 MB chunks are read
  two at a time, small ranges still sixteen at once, and a read longer than
  the bound runs alone.
- **A worker is one file on a deployed page.** A page served under any name
  but this machine's runs its bundle and starts each worker from one bundle
  file ({doc}`38_decisions_testing_and_hosted_runners`). The pool's workers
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
  closed it is landing in, the busiest of a run.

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
  and a worker's reads wait for it ({doc}`38_decisions_testing_and_hosted_runners`).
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

### Decisions and why

Of 2026-11-15, but the last three rows, of 2026-11-16. Each cause was found
by timing, in the page, every entry of script into its thread and every
WebGL call, and listing what ran inside each long frame.

| Decision | Why | Rules out |
| --- | --- | --- |
| The notification stack's size is a registered, non-inherited property set on its one reader | It was written on the root element, and a custom property is inherited: each card that came, grew or left had every element of the document compute its style again, inside the frame's rendering step (so no script showed in any trace). On the 561,947-cell dataset (5,414 elements) that was one frame of 67 to 78 ms in WebKit for each such change, at rest as well as during a run: the job's card at one second, the read's card, the cards leaving at the end. On a 3,696-cell dataset (4,586 elements) it was 41 to 48 ms, just under the bar, which is why it was only seen at scale | Publishing it only on a phone layout (a phone is where the property is read and where the engine is WebKit); leaving it inherited on the scroll box (the menu holds most of the document's elements) |
| Every custom property a script sets is registered as one that does not inherit and set on the element whose rule reads it; the lengths the select bar and the agents' dock publish are set on each of their readers by one module | The notification stack's defect was one of a class: a property written on the root or on `<body>` at run time has every element of the document compute its style again. In WebKit on a page of 5,478 elements a write of each on the root cost one frame of 80 to 145 ms; registered and set on its readers, 17 to 18 ms. The dock writes its two on each change of the sidebar's class or style and of the window's size, the select bar its one as a selection goes on. `--agent-panel-width`, written by the dock and read by nothing, went with its writer's line | An inherited property on `<body>` (28 to 59 ms a write: `<body>` holds the document); one cut off at the sidebar (it restyles whatever stands beside the sidebar, a floating panel included); handing a registered property down by `inherit` (below: WebKit does not follow it); registering the properties that descendants read (a floating panel's height, the history graph's row columns, the Cell info card's columns, the cell layers' two colors): each would need its readers set by hand for no measured gain |
| The three viewer calls that release a graph invalidate the frame only when something drawn changed | A data-mapping step that changes the graph, a computed graph landing as the mapped one included, turns the edges off, clears the edge layer and drops the k-NN tool's graph, and each of those calls counted as a change of the picture. One frame of every cell followed: 250 to 680 ms in the suite's Chromium, 73 to 113 ms in WebKit, 9 ms in Firefox. Nothing was uploaded or freed in that frame (no buffer or texture call over 1 MB, no WebGL call over 4 ms): the edge buffers were not the cost. The same path serves stored and computed graphs ({doc}`24_decisions_graph_edges_at_scale`, {doc}`28_decisions_rendering_layers`) | Slicing the edge buffers' upload and release across frames (the first reading of the profile) |
| (2026-11-18) The viewer marks a frame for `setViewLayout` only when the layout or the active view changes | A gene selection landing redrew every cell for nothing, 0.7 to 1.9 s a frame on Suo where WebGL is drawn in software | Leaving `setViewLayout` under the blanket rule that every public setter marks a frame |
| (2026-11-18) A run's frames and memory are sampled apart: the frame callback records intervals only, the memory model is read at the queue's events and on a timer | Reading the memory model in every frame callback (5 to 12 ms) lengthened the frames being measured; a timer alone counted a chain shorter than its interval (QC flags', about 100 ms) at 0 bytes | One sampler in the frame callback |
| (2026-11-19) The handed PCA's long frame is the system's memory compressor, fixed in what the gang holds (the fold), not in the cores | Every PCA wait over 10 ms (17 of 17) fell within 400 ms of the compressor at full stroke, while the page's process's workers ran 0.1 to 1.4 threads; the bursts came when the eight members first wrote their copies of Ỹ. With the fold, the bar held in 10 of 10 handed runs | A core budget during a pass (built, measured, taken out: {ref}`compute-record-engine`) |
| On handed-over buffers a gang's messages go through the page | Firefox routes a message between two workers of one page through its parent process, on one thread (`PMessagePort::Msg_PostMessages`, on the CPU 95% of the late frames' time in a profile), and that thread also sends the page its frame ticks (`PVsync::Msg_Notify`); while it copies the gang's bytes the ticks wait (gaps of up to 80 ms). The page's thread itself was idle: a 4 ms timer on it was never more than 18 ms late. A page's own workers are reached inside its process | Ports between members; smaller pieces (1 MB: 83 ms frames; 64 KB: 282 ms); fewer workers as the only answer (three: 35 ms, at 132.8 s for a UMAP against 76.3 s on eight) |
| The frame rule, not an engine's name, sets the workers | What leaves the page its frames depends on the machine and on what else it runs | A worker count for Firefox, another for WebKit |
| The frame rule judges only a wait the page had with its thread free and nothing of its own being drawn | The rule was built on the longest interval between two frames. That interval is long for two reasons that call for opposite answers: the page was ready and the frame did not come (the gang, or the machine, kept it from the page), or the page made the frame late itself. A person who colors the view by a field, takes a step back or opens a row while a layout runs owes the page a frame of every cell or a layout of the panel; counted, each such action lowered every later computation of the page. Before the change, on the 561,947-cell dataset with a UMAP on 8 workers: in the suite's Chromium two color-by actions gave frames of 10.4 and 11.9 s and the rule answered 1 worker; in Firefox one color-by gave a frame of 82 ms, all of it the viewer's own upload and draw on the page's thread, and the rule answered 5 | Counting a frame only when no action of the page ran in it (the page has no list of its own work: a landing, a restore, a panel's layout); the Long Tasks and long-animation-frame entries (Chromium only); taking the viewer's last frame cost off the next frame (a GPU's pipeline hides the first frames of a burst; the fence says when the GPU has finished); leaving the frames of the page's own drawing in the count with their held time off (where a GPU draws the frame the thread is free and the frame is as late) |
| The thread counts as held from a gap of 25 ms between two of its answers, half the budget | A lower threshold reads a free thread that a busy machine wakes late as held; a higher one lets a hold of the page's own slip through (both measured, "Tried and reverted") | 16 ms (two heartbeats); 34 ms (the budget less a display frame) |
| A frame is as long as the shorter of its two clocks says | Under a mesh of ports Firefox's frame timestamps jump further than its callbacks are apart; the other way round, a callback that a task of under 25 ms puts off reads longer than its timestamp | The callbacks alone (counted 48 ms in Firefox where no frame was over 50 ms by its timestamp); the timestamps alone |
| How the count recovers is unchanged: two chains in a row without a long wait raise it by one, and a raise the next chain takes back doubles the chains the next raise waits for | What lowers the count now is a wait the page had with its thread free, which the gang causes, or something else on the machine; the page cannot tell the two apart, so the count must be able to come back. A raise is a probe that costs at most one chain with a late frame. A chain on fewer workers than the count (one Leiden resolution runs on one) counts as a chain without a wait: it shows nothing of the count, but leaving it out would only slow the way back, and a raise it brings is tested by the next gang | A count that only falls; a raise at every chain |
| A kept copy's blobs are read with at most 8 MB in flight | WebKit serves a worker's `Blob` read through the page's own thread, and the answers of reads that end together are handled there back to back: sixteen 4 MB chunks read at once held the page's thread for the whole read (42 to 48 ms for 256 MB on a bare page; pieces of 51 to 217 ms in the product). The cost is taken in every engine for one implementation: a kept copy is read at 2.7 instead of 4 GB/s in Chromium and 1.7 instead of 2 GB/s in Firefox; in WebKit it costs nothing (83 ms against 80 to 87 ms for 256 MB) | A bound of 4 MB, one chunk at a time (the same frames as 8 MB); a synchronous access handle for the reads (26 to 52 ms for 256 MB where there is a file system, and no Blob at all, but it is exclusive in two of the three engines, and a kept result is read by every tab that shows it); a path for WebKit alone |
| `compute-never-blocking.spec` launches Chromium on the machine's GPU and refuses a software renderer; it holds each action during a run to a longest frame of 100 ms and the frame rule to its count | The spec holds what a person feels of the page while a computation runs, and a person's browser draws on the GPU. The suite's headless Chromium draws WebGL on the CPU, where a frame of every cell takes hundreds of milliseconds at rest and seconds under a gang ({doc}`38_decisions_testing_and_hosted_runners` has the row). 100 ms is what answers a person at once; the frames of the run with nothing done stay the scale spec's (50 ms) | A frame time of a page under computation taken on a software rasterizer; the suite's launch changed for every spec |
| The scale and never-blocking specs open the app as a deployed site (`DEPLOYED_APP_ORIGIN`) in every engine, and the scale spec in a window with a file system | From this machine's own name every worker starts from its sources, tens of module files each, and in WebKit each of those loads crosses the page's thread: a gap of 62 ms on the 95 requests for the pool worker's modules in a first run, 85 and 104 ms on a decode worker's. A person's browser gets the bundle, where a worker is one file. A window that keeps nothing has no file system in WebKit, so a kept result would be a Blob in memory there, as in a private window, not the file an ordinary window keeps ({doc}`38_decisions_testing_and_hosted_runners` has the rows) | Frames of a page served from its sources taken as a person's |
| The handed gang's workers are ended at each chain's close and started again right after it; no worker is started before the first run | On the deployed page the eight starts inside a first run and the eight restarts at each chain's close cost no frame over 50 ms in WebKit (worst gap of the thread 14 ms; Measurements): the frames that fell on worker starts were the sources' module loads. Ending a worker is the one sure release of its arena | Keeping the handed gang's workers across chains; starting workers before the first run |
| (2026-11-22) The pool starts its workers one a frame, at its start and when a gang is started again after its close; a close still ends the gang's workers at once | A frame is not a task: starts spaced a macrotask apart could all land in one frame, and a gang's restart lands in the frames a result is being shown in. Under Playwright's Firefox driver each start and each end also runs the driver's hook on the content process's main thread (`FrameTree._onWorkerCreated` → `nsIWorkerDebugger.initialize`, inside the `Worker` constructor). Ending the workers at once keeps the run's end (`close` answers once they are ended) and the memory model's count where they are | Starting the closed gang's workers only when the next task or gang needs them (every next run would wait for eight starts, and the price's start term and the pool's one lifecycle would change, for a share of a frame the pacing bounds); ending the workers one a frame too (their memory counted eight frames longer, the run's end waiting for them) |
| A kept result is read as a `Blob`, 8 MB in flight; no reader through a synchronous access handle is built | Measured on a bare page: a synchronous access handle reads 256 MB in 18 to 19 ms in WebKit against 90 to 169 ms as `Blob` reads, faster in Chromium and Firefox too (52 and 26 ms against 58 to 133 ms), and never touches the page's thread. But the WebKit hold it was meant to cure falls between the reads, with a file as with a Blob in memory (Measurements). A handle is exclusive per file in Firefox and WebKit while the reader holds a kept result's path shared across tabs, so its reads would open, read and close under an exclusive Web Lock by path, or read the `Blob` while another tab holds the file, and a window without a file system keeps the `Blob` reader anyway: two readers, for a read rate alone (a decision left open) | Two readers of a kept result built for a frame they do not cure |
| (2026-11-20) Firefox's and WebKit's Prepare budgets are set from Playwright runs alone, with the driver's share said beside the handed PCA and chain rows | Through Playwright a request costs more the more the page made (Juggler's `ResponseStorage` in Firefox, the inspector's request records in WebKit), and handed PCA re-reads the matrix 23 times there: the same QC pass seven times took 4.2 → 6.4 s through Playwright and 3.1 to 3.3 s flat with no driver | Timing Firefox and WebKit outside Playwright for the budgets (a second measuring path, planning otherwise than the spec's fixed device); larger reads to need fewer requests (the app changed to hide a test's driver) |
| (2026-11-21) Prepare's budgets of all three engines are reset by the one rule on the wave's final code, from runs at the machine's load of the day (5.8 to 8.0) | The machine's idle load is now 6 to 13 from another project, so runs at a load under 4 cannot be had; a rule applied to some rows and not to others is two rules | Keeping the rows measured at a load under 4 where only the machine moved |
| (2026-11-21) The scale spec's Prepare memory and stored-bytes bars are soft, as its price and frame bars were | A bar red by design (WebKit's "held beyond the model") ended the test before its price, frame and budget bars, which were then never asserted in WebKit's Prepare runs | — |
| (2026-11-21) No engine change for the handed gang's late frames in Firefox and WebKit, nor fewer members to stay under WebKit's threshold | Nothing the engine runs is on the page's thread in those frames (the heartbeat, a counter of the page's message handlers, the profiles), and the relay is a quarter of a percent of the page's thread through a handed UMAP. WebKit's pressure threshold is non-fatal and one engine's; fewer members would make every handed neighbors run slower for a pause of 50 to 90 ms once a crossing. No app change may hide an engine's or a driver's own behaviour | Fewer members on handed buffers; an engine-specific reading of the footprint; fewer page paints during a run |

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
  r1). A large dataset passes the limit whatever the app does. These rows are red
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
  made, {doc}`38_decisions_testing_and_hosted_runners`). A person's Firefox and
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
- **The frame after a run in Firefox is mostly the landing's and the driver's**:
  the landing's own work (the State panel's forced layouts, the mapping controls
  drawn again) and the test's polling through Juggler are the larger part of it,
  neither the close's; `ui/modules/state/graph.js` still reads layout between
  its writes (`data-overflows` then `clientWidth`; `writeWhere()` after the
  `--hg-top` writes), a forced layout each.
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
| The frame rule and what it counts | `app/worker-pool/frame-watch.js`; `rendering/viewer.js` (`getDrawnFrameWork`); `app/main.js` (`setPageDrawingProbe`) | `kernel-run-contract` (a frame the page waited for, whole and in part; one its own work held; a thread that answers late all the while; the two clocks parting both ways; one behind its own drawing; a viewer that is gone) |
| The notification stack's property | `app/notification-center.js` (`STACK_SIZE_READER`), `assets/css/layouts/_responsive.css` | browser `mobile-layout.spec` |
| A script-set custom property does not inherit; the published lengths | `app/ui/core/published-lengths.js`, `app/agent/dock.js`, `app/ui/modules/select-bar-placement.js`, `assets/css/base/_global.css` | `runtime-custom-properties-contract` (the names scripts set against the names registered; the listed exceptions; the module's readers against the rules that read a published length; a property nothing reads) |
| The viewer's own invalidation | `rendering/viewer.js` (`SELF_INVALIDATING_VIEWER_METHODS`, `setViewLayout`), `rendering/highlight-renderer.js` (`clearKnnEdges`), `app/ui/modules/connectivity-controls.js` | browser `idle-frame-scheduling.spec` (viewer calls that change nothing drawn, counted with `WEBGL_multi_draw`'s calls) |
| A run measured from rest to rest | `tests/browser/helpers/compute-run-measure.mjs` (`measureRun`, `runMeasured`) | `compute-run-measure-contract`, browser `compute-scale.spec` |
| The handed-over transport through the page | `numerics/engine/gang.js`, `member.js`, `app/worker-pool/task-types.js` (`KERNEL_PASS`) | `numerics-engine-contract`, `kernel-run-contract` |
| Workers started one a frame | `app/worker-pool/worker-pool.js` (`_initializeWorkers`, `_restartGang`), `utils/next-frame.js` (`yieldToFrame`) | `kernel-run-contract` (a pool starts its workers one a frame), `one-implementation-contract` (a yield to the next frame waits until the page has drawn it) |
| A kept copy's reads | `formats/zarr/stores/mapped.js` (`BYTES_IN_FLIGHT`), `formats/zarr/stores/common.js` (`createLimiter`) | `zarr-folder-reads` |
| A person's actions during a run | | browser `compute-never-blocking.spec` (the hardware path: `scripts/lib/browser-launch.mjs` `browserLaunchOptions`, `requireHardwareRenderer`; the deployed page: `tests/browser/helpers/origins.mjs` `DEPLOYED_APP_ORIGIN`, driven through `window._cellucidActions`) |
| Frames against the bar, at scale | | browser `compute-scale.spec` (the deployed page, a window with a file system: `persistentStorage` in `tests/browser/helpers/test.mjs`; the memory model's report through `window._cellucidMemory()`) |
| A worker started from one file on a deployed page; the handed gang ended at each chain's close | `workers/worker-script.js`; `app/worker-pool/worker-pool.js` (a gang's workers ended and started again at its release) | browser `compute-scale.spec` |

(compute-record-pass)=
## The matrix pass: reading the expression matrix for a computation

### What it does now

A Prepare method reads the expression matrix whole, start to end, while its
programs run: once for QC metrics, once or twice for gene selection, 13 or 23
times for PCA. That read is a **matrix pass**. It is one implementation for
every format the app opens, both orientations and both transports; its parts
are in `numerics/pass/` (pure, layer L0), the reader's side in
`data/anndata/reader/matrix-pass.js`, the run's side in `app/compute/chain.js`
and `run.js`, and the engine's in the stream protocol
({ref}`compute-record-engine`).

#### Rows, grains and the block form

- **Pass rows** are the run's scope cells in ascending stored row of the
  matrix read (the dataset's stored rows, or a modality's own rows through its
  cell map). For a file in its own order that is the scope's order; for a
  priority-ordered store it is the store's, and `numerics/pass/blocks.js`
  `passOrderOf` gives each pass row's scope row where they differ. A scope
  cell a modality has no row of never reaches the pass: the resolver cuts a
  modality's scope to the cells it measured, and every cell of a modality's
  matrix (no scope, what a price asks) is every cell it measured.
- A **grain** is 64 pass rows (`grain.js` `CELL_GRAIN`); a **gene group** 256
  selected genes (`GENE_GROUP`); a **row unit** is
  `clamp(2^⌊log₂(2^18 / density)⌋, 64, 4096)` pass rows, computed by
  doubling, never with `Math.log2` (Suo: 2,048). A by-cells call that owns
  runs of genes cuts them with `geneRunsOf` (`geneRunFirst` / `geneRunEnd` a
  run): as many runs as the genes need (at most 64), none empty.
- **The block form.** A block covers majors `[head[0], head[1])` (pass rows
  by cells, selected genes by genes) with `head[2]` entries in traversal
  `head[3]`; `ptr` (i32) each major's first entry and the end, `minor` (i32)
  the selected gene or the pass row, ascending within a major, `val` (f32) the
  canonical value. Only the scope's cells and the selected genes are in a
  block. A dense source is delivered as sparse blocks. The parts are named
  `head`, `ptr`, `minor`, `val` (or `XHead`, `XPtr`, …); a stream declaring
  other parts is refused, so a program and the reader agree by name.
- **The canonical entry** (`entries.js` `canonicalInto`) is the rule a gene's
  column is read by for the analyses (`data/sparse-column-index.js`
  `sparseColumnOf` is a call of it), and a cell's row too
  (`sparseRowFrom`): sorted by minor index, the first entry of a coordinate
  stored as `fround(v)` and each duplicate added as `fround(sum + v)` in stored
  order, a sum of exactly zero no entry (scipy's `sum_duplicates` then
  `eliminate_zeros`), a NaN an entry. An unsorted major (every row of a 10x
  `.h5`) is ordered by one numeric sort of `Float64Array` keys
  `minor · 2^21 + position`, in runs of 2^21 entries merged stably, so the
  order is the stable one in every engine for any length and any index an
  index array holds. A row read for an analysis or a cell export holds no
  stored zero, as its gene columns and a pass do.
- **The kinds of entries** (`kinds.js`): `entryKind(v)` is a count, not
  finite, negative or not a whole number, in that precedence. A program that
  reads values as counts counts the kinds where it first walks the entries
  (four integer partials), so a matrix that is not counts is known after one
  traversal.
- **Cuts** (`cuts.js`): `passCuts` cuts greedy maximal runs of majors that fit
  a slot (a major larger than a slot is a block alone); `passPlan` adds, by
  genes, gene units of about 2^15 entries a block and the row unit. A slot is
  2^21 entries (`SLOT_ENTRIES`: 16 MiB of minor indices and values) unless the
  caller says otherwise, and never larger than the cut's largest block. Where
  a major's entries are only a bound (a CSR's rows counted over every gene, for
  a pass over a gene selection), a block is under-filled; no float changes.

#### The orders of the sums

Each kind of sum has one tree, in `numerics/pass/`: per cell, one float64 sum
from +0 in ascending selected gene (`sums.js`: `sumOfRow` by cells,
`addGeneToCells` by genes); per gene, one float64 sum from +0 in ascending pass
row (`moments.js` `addMoment`); over cells, a sum a grain folded in grain order;
over genes, a sum a gene group merged in group order. None depends on a cut, a
row unit, a worker or the orientation, so a matrix stored by cells and the same
matrix stored by genes give the same bits. A value that is not finite adds
nothing to a sum and is counted as missing. The moments are plain sums (`Σx`,
`Σx²`, the non-zero entries, the missing ones) and scanpy's variance
`(Σx² − n·mean²)/(n − 1)`, clamped at 0. The Expression values' summed totals
are made by the same per-cell sum (`data/library-sizes.js`), so a computed
`total_counts` is the shown total rounded to float32, bit for bit.

#### The pass programs' one block form, and `matrix-totals`

Every program that reads the matrix pass (`matrix-totals`, `qc-pass`,
`hvg-pass`, `pca-krylov`) takes three things from `numerics/pass/stream.js`:
its shape (`streamShape` copies the cut's integers, gives the gene runs and
`permuted`, and refuses a `scopeRow` of the wrong length), its stream
(`streamBuffers` declares `head`, `ptr`, `minor` and `val` in each slot, plus
the `scopeRow` input) and its walk (`blockOf`, `grainOf`, `geneUnitsOf`,
`geneUnitFirst`/`geneUnitEnd`, `blockFirstRow`/`blockEndRow`, `scopeRowOf`);
the rows of a grain and of a row unit, and the genes of a gene group
(`grainFirst`/`grainEnd`, `rowUnitFirst`/`rowUnitEnd`, `groupFirst`/`groupEnd`),
are in `pass/grain.js` beside `geneRunFirst`/`geneRunEnd`, every range two
numbers. A change to the block form is one edit in
`stream.js`; `numerics-programs` holds that every pass program declares the one
block form and the pass's shape under every cut, and fails by the program's
name where one keeps its own copy. Each cell's factor is one function
(`cellFactor`), and a total a model reads (PCA's Pearson total, gene
selection's model total) is known by one rule (`pass/sums.js` `knownTotal`:
`total ≥ 0` and finite, else none); `expression-transform`'s test runs each
program that normalises and holds what it reads to `cellFactor` (at awkward
totals: 0, NaN, negative, near the target, 2^24 − 1; PCA of log1p made from
counts against PCA of the same values given as stored, byte for byte).

`numerics/programs/matrix-totals.js`, the smallest pass program, reads the
matrix once as a stream and gives each cell's total and its genes with a value
(at scope rows) and the totals of the genes asked for, with the kinds of entries
in its summary. By cells a unit is a grain of the block; by genes a unit is a
row unit owning its cells' totals (owned state, gathered before `place`). It is
the totals step of every chain whose values normalise from counts with no
stored total, and it states its rates, so the first price of a method with a
totals step has a time.

#### The reader's pass

Five calls, each a line of the reader worker's table, the client and the
adapter (`reader/matrix-pass.js`):

| Call | Answers |
| --- | --- |
| `matrixPassFacts(element, {scope, genes})` | What a run is planned and priced by, from metadata and what the reader holds: orientation, pass rows, the gene axis and the selection, stored and read entries (exact where the pointers are held), the largest major, `permuted`, `prefix`, whether it holds counts (the data-mapping catalog's own answer, `reader/mapping-probe.js` `matrixValueFacts`, from the first stored values; a read of them that fails fails the facts, saying so), one traversal's cost and the cost at 10, 25, 50 and 100 % of the scope, a MatrixMarket folder's held rows |
| `matrixPassMajors(element, {scope, genes})` | The entries of each major the run's cut is made from (by cells one a grain, by genes one a selected gene) |
| `fillPassOrder(element, {scope, target})` | The scope row of each pass row |
| `streamMatrix(element, {scope, genes, plan, traversals, storeKey, target})` | The blocks, traversal after traversal, two read at once (`READ_AHEAD`), posted as partial answers the page passes to the gang's first member, which copies them into the slots (on handed-over buffers, each member its share) |
| `streamFree(id, upTo)` | The gang's release of the slots it read |

- **By layout.** A CSR or dense matrix (and a 10x feature type, a column window
  of its CSR; a Loom file through its view) is read by cells: the block's pass
  rows through the row access (`matrix-access.js` `rows.passBlock`), nearby
  rows one range, each row filtered to the selection and made canonical. A CSC
  matrix is read by genes: the block's selected genes in runs of genes stored
  together, kept at the pass rows on the decode workers (`passGenes`, the
  cell-subset read by gene, `retainPassRows`) and put together in the pass's
  block. The pass rows are held there as their lookup (`subset-entries.js`):
  for every cell or the first `k` stored rows none at all, a pass row being
  its stored row; for any other scope a rank bitmap, a bit a stored row up to
  the scope's last and the scope rows before each 32 of them, one lookup an
  entry at a quarter of a byte a row. A run of genes whose every entry is
  kept comes back from its decode worker as the arrays it filled, transferred;
  one that kept fewer copies what it kept, and each block is put together in
  the pass's scratch (`subsetByColumns`' `into`, which `passGenes` hands). A
  scope that is exactly the first `k` stored rows of a priority-ordered file
  reads each gene's counted entries (`varm['cellucid_prefix_counts']`).
- **MatrixMarket, read after its map.** The map's X holds no entry; the pass
  reads a store that holds the scope's rows, held for the call (`hold(rows)`:
  the stream's `ensure` when it holds fewer, then a second root). The page's
  reader is never swapped and its gene sample never grows. A share a pass holds
  is let go only once its last hold is released.
- **What a pass holds**: its working-set part `compute read matrix <n>`,
  counted by the fill rule ({ref}`compute-record-mounted`) through one function,
  `fill-held.js` `passHeldBytes`, which the price calls too:
  - its pass rows of its own (a modality's matrix's: its rows of the scope's
    cells, those in stored order, the scope row of each); the scope's rows
    themselves are shared with the other reads of the scope;
  - whole: the blocks it makes, one a block read at once (`READ_AHEAD`), the
    pass rows' lookup on the reader and on each decode worker it may be sent to
    where it reads by genes, and what each block's reads make beside the block
    (by cells the longest row's entries as `passBlock` cuts them to the selected
    genes, or a dense block's list of the selected genes; by genes the block's
    kept entries until they are put together, at most the slot's);
  - the matrix as each block's reads decode it (`BlockRead`): a block's reads go
    out while the entries asked for and not yet handled are fewer than
    `inFlightEntries` (`AnnDataReader._inFlightEntries`: two slabs' worth on a
    disk, the link's largest request times its concurrency over a host), one read
    goes out whatever its size, and the read handed out is made into the block
    while the next go out; so a read holds at most `inFlightEntries` and the
    largest read past them (the longest stored row; the largest selected gene),
    each entry at its decoded size (a sparse matrix's index as stored and its
    value as `readNumbers` makes it, a 64-bit integer value twice), never more
    than the matrix stores, times the blocks read at once;
  - the blocks posted to the gang that have not landed. The writer
    (`numerics/engine/handoff.js` `openStreamWriter`) posts a block whole once
    its slot is free, so these are at most the stream's slots (the engine's
    `streamBytes` of the step); a block the gang freed has landed in every
    member, so the writer stops counting it on the release as well as on its
    landing, whichever word comes first.

  A MatrixMarket hold besides; all let go in one `finally`, however the call
  ends (done, stopped, superseded, a plan that ends early).
- **Background work on every decoder.** A pass's chunks, Zarr's and HDF5's
  alike, are `background` tasks on every decode worker the reader runs: a chunk
  a person's read needs is decoded first, and nothing caps how many of the
  pass's chunks are under way (`zarr/chunks.js` `decodeChunk` takes the read's
  flag, which its two calls in `zarr/array.js` pass from the read's activity).
  The gang and the decoders together may ask for more threads than the machine
  has cores ({ref}`compute-record-engine`).
- **Work nobody waits for gives way to a computation.** The reader worker does
  two kinds of work no one waits for: a gene index of a cell-major matrix built
  ahead of need (or going on after the genes it was built for were answered),
  and a built index being kept in this browser. Both run on the reader thread,
  the decode workers and the link, and take the reader thread only between
  parts of a few milliseconds (`INDEX_SLICE_MS`, 2), and only while no
  extraction the page waits for and no computation runs (`reader.js`
  `_backgroundTurn`). Every request of a computation the reader worker answers
  (its reads, its matrix pass, its result claimed, stored, read and mounted: the
  worker's `computation` group, `forComputation`) runs as the computation's
  (`_forComputation`), and a result being written holds the reader from its
  `computedClaim` to its `computedFinish` or `computedAbort` (`_holdComputation`,
  by write), the span of the run that computes it, so the gaps between a run's
  requests are its own too; the holds move to the reader that replaces the open
  one, and go with the computed store. A run claims its result as it starts and
  records or aborts it as it ends, so the reader knows a computation is under
  way without a message of its own; a result found kept is read, not computed,
  and holds nothing beyond its requests. A read that waits for the index (a gene
  a person asks for) makes it work someone waits for: it goes on whatever runs,
  and a paused index is woken as the read begins to wait (`onWaiting`). A kept
  index is made and written a piece at a time, each piece sized from what the
  one before took, so its making, its checksums and its write take about
  `INDEX_SLICE_MS` of the reader thread (`kept-column-index.js` `keepRun`,
  `KeptArray.pieces(nextBytes)`; the first piece 1 MiB). The index structure a
  slow link's pass 1 builds (`valuesOnDemand`) is filled in parts of
  `INDEX_SLICE_MS` (`_sliced`), with the reader's turn between them; a stop
  asked for meanwhile lets the fill end rather than lose what pass 1 read.
- **A decoded chunk's rate is its decoder's own time.** The decode worker times
  each chunk from the start of its decode to its end, a span shared with chunks
  decoding at once divided among them (`decode-worker.js` `DecodeTimes`), and
  answers it (`ms`); the pool notes that (`noteDecoded`). In this thread a chunk
  is timed from the start of its decode here. The rate never counts the wait
  behind the worker's other task, a new worker's start or the messages either
  way; `decodingRate` (one decoder's rate times the chunks decoded at once) is
  what every reader of it takes, a local file's link rate among them
  (`linkMeasurementOf`).
- **Requests under way.** A pass keeps as many requests under way as the link
  runs for background work, from its first block to its last: each block asks
  for every chunk it touches at once (`matrix-access.js` `passGenes`, a run of
  genes stored one after another read as one range of the row indices and one
  of the values; `passBlock` by cells), and the next block's requests are
  queued while one is decoded, made and posted. The link decides how many run
  (`formats/io/link.js` `backgroundConcurrency`): over HTTP/1.1, five of the
  browser's six connections (the sixth is kept for a read a view waits for,
  {doc}`22_decisions_link_model_and_request_planning`); over HTTP/2, one fewer
  than the highest concurrency its search found to pay, up to the host's
  streams. An `http:` host is known to answer over HTTP/1.1 from its first
  request (`link.js` `watchProtocol`): no browser asks for an `http:` address
  over HTTP/2 or HTTP/3 (HTTP/2 is negotiated by ALPN over TLS, RFC 9113 §3;
  HTTP/3 runs over QUIC). A burst's test of multiplexing holds a burst to its
  own round trip where that is shorter than the link's (the link's shortest is
  of earlier requests, an upper bound of a round trip now).
- **Generations and stores.** Every block asserts the reader's generation.
  Majors name the store they were made from (`'stored'`, or a MatrixMarket
  share's key); a stream whose store is another is superseded, and the run
  ends with "the cells were read again … Run it again", as it does when the
  reader released the read (its generation moved). Nothing plans it again.
- **Work shared by several calls.** Everything the AnnData reader reads once
  and keeps for the reads after it runs on a signal of its own and answers each
  read on that read's signal (`utils/abort.js` `SharedWork`, `SharedWorks`,
  `sharedOnce`): a read cancelled while another waits for the same work never
  fails the other; work every waiter left stops (nothing waits at the store any
  more) and is begun again by the next read; work that failed is kept by no one
  and read again by the next read. The reader's shared work, each with its home:

  | Work | Home | Kept |
  | --- | --- | --- |
  | A CSC matrix's column access | `reader/matrix-pass.js` `columnsOf`; the open view's `reader/matrices.js` `_matrixColumns` | the node / the matrix state |
  | Whether a matrix holds counts | `reader/mapping-probe.js` `matrixValueFacts` | the matrix as stored and log1p base |
  | The keys the file stores in a group | `resolve.js` `storedKeysOf` | an adapter |
  | The prefix counts of a level around a gene's rows | `reader/gene-columns.js` `_prefixLevelCounts` (`_levelCounts`) | the opening |
  | Open rows in store order (a subsample's CSR or dense matrix) | `reader/gene-segments.js` `_storeOrderMatrix` (`_storeOrdered`) | until the segment takes it |
  | Whether a 64-bit integer obs column holds identifiers past 2^53 | `reader/fields.js` `_holdsIdentifiers` (`_identifierColumns`) | the opening |
  | A subsample's kept rows' pointers (every kept row's, and first rows by count) | `views/cell-subset.js` `readRowPointers` (`ctx.pointerReads`, `ctx.prefixReads`) | the view |
  | The prefix counts of the level an opening opens | `prefix-reads.js` `startPrefixReads` (`_prefixReads`) | the opening |

  What an opening reads ahead of need is the store's: a CSC matrix's column
  pointers (`_pointerReads`) and the title are read while the dataset opens, on
  no signal of the opening, so the opening's own signal stopping after it opened
  stops none of them, and the store's close does. They are carried to another
  opening of the same store. A read ahead that fails is forgotten (`reader.js`
  `readAhead`): the first gene that needs it reads it itself, and only a read
  that was waiting for the failed read is told of the failure. A data-mapping
  completion that failed is forgotten too (`BaseAnnDataAdapter`
  `completeMappingCandidates`), so the next ask reads again, and the counts
  fact's one chunk read stops once every asker has left (`probe.js`
  `storedValueFacts` takes read options; the reader's `probeMapping` takes a
  `signal`).
- **Whether a matrix holds counts has one home**, `reader/mapping-probe.js`
  `matrixValueFacts`: the data-mapping catalog (what the form says) and the
  pass (`matrixPassFacts`' `holdsCounts`, what a run is planned and priced by)
  ask it of the matrix as stored, once a matrix and an `uns['log1p']` base. A
  read of the first values that fails is kept by no one: the facts fail with
  "The first values of X could not be read (…), so whether it holds counts is
  not known.", the price reports it, a run ends with it, and the next ask reads
  again. Nothing is guessed in its place.
- **What the reader read** (its entries, the whole numbers a float32 rounds)
  reaches the kernel beside its arrays (`filled[role].matrix`).

#### The pass in a run

A kernel's `chain` names the steps that read the matrix by its expression
input's role: `streams: { X: { matrix: <role>, order: <its u32 order input>,
genes: <its genes input> } }`. A pass is one matrix and one gene set
(`chain.js` `passKey`: `matrix` and `matrix@mask`), each cut from its own
majors and priced from its own facts. When the chain opens (`run.js`
`openEngine`) the reader says the majors and the pass is cut from them; the
fills are the matrix, block by block during the step, and the pass order where
it is permuted (where it is not, the order input is handed over empty). A
selection's var positions are read on the page when the chain opens and handed
to every program of the pass. A run's chain stops before a plan whose pass
reads a gene selection an earlier plan of the same run makes (`chainSplit`):
that plan opens its chain once the selection is stored, so PCA, neighbors and
UMAP still share one chain. A later step of the same method reads the matrix as
later traversals (PCA's totals step, then its Krylov steps), so only the first
traversal pays the transfer where the source keeps what it fetched.

#### The price of a pass

A price is made of the same plan as the run, cut from the reader's facts
instead of the majors (the entries spread evenly over the majors, the first at
least the largest the facts name, so a slot is never priced smaller than the
run's). A step that reads a stream takes, traversal by traversal, the longer of
its share of the phases that read the stream and the reader's time for that
traversal, plus the phases that read none. A traversal after the first of a
stream held resident has no read term.

The reader's time is the read plan's one cost model (`subsample-plan.js`
`passReadMs`). A traversal like one the reader made already is priced as that
one went: the reader times its delivery (`readMs`, from asking for each block
to holding it, without slot waits, reads under way at once counted together
once) and keeps what its last traversal of each matrix took an entry, by
fetching or not (`delivered`), which the next facts carry (`cost.readNs`). A
first traversal is the longest of the transfer over the link the facts carry
(`matrix-pass.js` `passLinkOf`: a host on this machine at its round trip at rest,
as every other read of it, `data/host-link-memory.js` `thisMachinePricing`; a remote
host at the round trip under load the reader measured; either at no less a
request than the host's pace, below; at the link's background concurrency, which
a pass's requests run at, and `passLinkOf` carries no other: six requests at once
is what reads are shaped for, five what a pass keeps under way on an HTTP/1.1
host), the decoding (the decoders' measured rate, `cost.decodeBytesPerMs`, times
their number) and the reader thread's own work: on the entries (`passEntryNs`,
stated at 14 ns an entry by cells and 0.5 by genes until a pass is measured,
`STATED_PASS_ENTRY_NS`: the filter, the canonical form, the copy into a block)
and on the decoded bytes it takes in, as this page measured it on its last
passes (`passIntakeNs`, `kernel-run.js`, an average with half the weight on the
newest) or, before any, as stated (`STATED_PASS_INTAKE_NS`, 0.7 ns a byte). Each
place that thread spends its own time on a read's bytes counts it to the read's
activity (`ReadActivity.spent`): the decode pool sending a chunk or a run of genes
to a worker and taking its answer (a message of several reads' tasks shared by
their bytes), the stores placing a decoded chunk in its range
(`hdf5/read-plan.js`, `zarr/array.js`) and keeping a copy of one it used in part,
the conversions of a slab (`data/anndata/values.js`: 64-bit integers widened,
values converted), and the pass posting each block from the moment its slot is
free (the wait for the gang before that is the gang's). The pass reads what its
traversals added (`streamMatrix`'s `intakeMs` over its `decodedBytes`), apart
from its loop over the entries (`readerMs`). For the first traversal of a
versioned remote file the writes through to the kept parts are added, at the
rate this browser writes them (`keptWriteBytesPerMs`). An unsharded Zarr array on a web host fetches each
chunk by its own request (`stores/http.js` `objectRequests`, the array's
`chunkObjects`); this holds for every caller of `priceParts`. A pass by cells
that reads every gene counts each gene's entries (`geneEntries`), so a later
pass over a gene selection is priced at the share of entries those genes hold
(on the PBMC the deviance's 4,000 genes hold six times their share of the
genes). A traversal made only where an earlier one found it needed is counted
apart (a stream's `fewest`).

**A pass's time a request.** A host that answers one request at a time (a
server on this machine; the reader thread taking each answer in) takes a pass of
thousands of small requests at its own pace, not at its round trips over the
requests under way. The link measures it over its own requests of background
work (`formats/io/link.js` `passRequestMs`): over a stretch of ends with the
background concurrency of such requests under way (a pass keeps exactly that
many under way and none queued), the time between completions less their bytes'
transfer, over every end of the stretch, kept once the stretch ends. A pass is
priced at no less a request (`passLinkOf`), a host of this machine's too: the
pace is the host's, not a moment of the machine (`thisMachinePricing` still
prices such a host's round trip at rest and takes no live time a request under
load). Requests a page's view waits for are not counted (Tried and reverted).

**Kept across visits.** What a pass's requests took the host is kept per host in
this browser with its other link measures (`data/host-link-memory.js`; the reader
worker reports it in its link measurement, `linkMeasurementOf`, and the page
keeps it, `rememberHostLink`). A visit's passes are priced at the kept pace until
one of its own measures the host (`rememberedPassPace`, inside `pricingLink`),
whatever else the opening measured: an opening's reads cannot measure it. The
kept pace is not scaled by the round trips as the kept rate and round trip under
load are: it is a floor of a request's price that binds only where the host's
own pace is slower than its round trips over the requests under way (a server
answering one request at a time), and that pace does not follow the path; where
the round trips bind, they price the pass. A host never visited has none: its
first pass is priced at its round trips, and the price says it is estimated
(`price.js` `unknownPassPace`: a pass whose first traversal fetches requests, is
not priced from what an earlier traversal took an entry, over a link that knows
no pace or is not measured; `passLinkOf` hands the pace, null where none is
known). No method is named. While the machine's link is held, the kept pace is
not weighed, as nothing else kept of the host is (`plannedHostLink`). A visit's
measures are blended into the record's by one function (`blendedMeasure`): each
weighed by the bytes it rests on, the record's at half its weight. The round
trip and the rate are measured by every visit and rest on its delivered bytes
(`evidenceBytes`); the round trip under load and a pass's time a request are
measured by some visits only, and each rests on the bytes of the visits that
measured it (`loadedEvidenceBytes`, `passEvidenceBytes`). A visit that measured
none of one leaves it and its weight as they are.

**Work over the genes that hold an entry.** A phase that works only on the genes
holding an entry states its work over them: gene selection's loess fit
(seurat_v3), each point's local fit over its window of the genes that vary, and
the shares of the Pearson residuals and the deviance, one a gene with counts in
each batch (`hvg-pass.js` `work`, over `genesWithEntries`). The pass's cut says
how many of its selected genes hold an entry as far as the reader knows
(`numerics/pass/cuts.js` `passPlan`, `integers.genesWithEntries`): by genes the
stored columns (`matrixPassFacts`, `matrixPassMajors`); by cells, what the last
traversal of every gene and every row counted (`geneEntries`), else what the
matrix's gene index counted in its first pass (`sparse-column-index.js`
`entryCount`, through the access's `countedEntries`): an index built ahead of
need after the opening or kept in this browser, used only where it is of every
stored row of the matrix (an index of a subsample's open rows says nothing of
cells it does not hold). The index counts stored entries, a stored zero or a
duplicate among them, so it is a bound of the canonical count a traversal makes;
on the PBMC both give 23,036 genes. A traversal of fewer rows (a scope of some
cells) counts fewer and bounds nothing of a larger scope: it gives a selection's
share of the entries, never the count. Where the reader knows none (a CSR file
before its index has counted or any traversal of every row, a dense matrix
before one, a MatrixMarket folder's matrix), the facts say null, the cut takes
every selected gene, and the price is said to be estimated wherever that count
changes it (`price.js` `priceOfPlans` prices the run once more with none: a
method whose work does not follow the count, QC metrics, is not). The kept rates
moved to a new key (`cellucid:kernel-ns:v3`) with this count: a rate kept for
the old count is not read. A later traversal fetches again
only where the source keeps nothing of what it read. The price says the
traversals, the bytes downloaded, kept already and kept by the run, the bytes
held, and the matrix read (`passes`, `downloadBytes`, `keptBytes`, `keepsBytes`,
`reads`, {ref}`compute-record-run`). A price on a share of the cells takes the
reader's cost at the least of the priced shares that holds it (`costAt`), so a
share never costs more than every cell.

**What making a result again costs** is in its record (`cost.ms`, what the
computed store's room weighs a result by): for a method that reads the matrix,
its price in the run's own chain with nothing the kept parts hold now, from the
rates the run just measured (`price.js` `remakeMsOf`, `made.remakeMs`); for
every other method, what the run took.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-16 | The pass lives in the reader's compute reads, in scope space (original positions, the run's scope, no gene sample), and reuses the row and gene reads of `matrix-access.js` | One read path for every format; the open cells' gene stream works in another space (the open cells, a gene sample) | A page-side pass driver; the analyses' gene stream |
| 2026-11-16 | Per-gene sums in ascending pass row, which is the stored row order; per-cell sums in gene order; one sequential float64 sum a gene | One result per recipe whatever the cut, the workers, the orientation or the engine. A compensated sum would change no result that matters and cost a pass | A tree that depends on the cut; Welford with runs of zeros |
| 2026-11-16 | The grain is 64 rows | Small enough that a block of a few thousand rows splits over every worker; large enough that folding the grains costs nothing | 4,096 rows |
| 2026-11-16 | The moments are plain sums, with the cancellation bound written here (Measurements) | scanpy's own formula; the bound is small for counts | A two-pass variance (another traversal) |
| 2026-11-16 | A `matrix-totals` step in each chain that normalises from counts with no stored total | One program every normalising chain reuses; the totals traversal is at most about one thirteenth of the default chain (Measurements) | Each program summing its own totals in a first phase |
| 2026-11-16 | One block form for every kernel, sparse only; a dense source is delivered as sparse blocks | A fully dense block costs 0.99 to 1.14 times the same arithmetic without an index through the sparse kernels | A dense block flag every kernel reads |
| 2026-11-17 | `canonicalInto` holds the canonical rule alone; the kinds of entries, the search of a block and the order of keys live beside it | `entries.js` is in the kept gene indexes' and converted stores' code fingerprints: a helper added to it would empty them whenever it changed | Helpers in `entries.js` |
| 2026-11-17 | A row read is its canonical entries (`sparseRowFrom` calls `canonicalInto`) | One rule for a cell's row, a gene's column and a pass; a row read for an analysis held stored zeros a column did not | Rows read as stored |
| 2026-11-17 | An unsorted major is ordered by a key sort (`minor · 2^21 + position`), in runs of 2^21 merged stably | The comparator sort cost 88 to 98 ns an entry, the key sort 15.2 (same bits on 71.8 M entries of 121 matrices); runs of 2^21 keep every key exact for any index an index array holds, with no limit and no refusal | A comparator sort; one span chosen per call, which loses bits past a minor index of 2^27 |
| 2026-11-17 | One block made at a time; the reader reads the next block while the gang works on the slot just written (two blocks read at once since 2026-11-18, below) | Reading binds, not the copy | Several blocks made ahead |
| 2026-11-17 | The CSC pass reuses the cell-subset read by gene, with the pass rows retained on the decode workers for the pass's life | One implementation of keeping a gene's entries at some cells, its canonical path for a duplicate or unsorted gene included | A second gene read for passes |
| 2026-11-17 | A kernel names the matrix by its input role; the run's chain cuts it | The cut depends on the data (the majors, known when the run opens) and, for a price, on the facts; a kernel then never learns whether a pass is permuted | A cut in the kernel |
| 2026-11-17 | The majors are read when the chain opens, once a run | The chain's layout depends on the cut | A layout before the data is known |
| 2026-11-17 | No per-block synchronisation term in the price | A phase's measured time holds each of its calls' barrier | `blocks × syncMs` |
| 2026-11-17 | The remake cost is the price with nothing kept, not the run's time | A run that read its file's kept parts was fast because of them; once they are removed, making it again fetches the file, and the room should know that | The run's wall time, which wave 0 recorded |
| 2026-11-17 | The writes through to the kept parts are added to the first traversal, not overlapped | Measured: on a fast link the writes add 4.0 s to a 5.6 s pass (what the measured write rate gives); on a slow link they fill its waits. Adding prices both within 0.95 to 1.03; overlapping prices the fast link at 1.83 | `max(transfer, decode, entries + writes)` |
| 2026-11-17 | MatrixMarket keeps its held store (the parsed matrix) rather than parsing on every traversal | It is only 1.5 to 2.5 times faster a traversal on a local file, but a remote share would be downloaded again on every traversal, and gunzip is one thread | Parsing the text on every traversal |
| 2026-11-18 | A held subset's lookup on the decode workers is a rank bitmap; every cell and a prefix are rows below `k`, looked up not at all; the gallop over sorted rows stays for a one-off subset (an analysis's cells) | One lookup an entry, as fast as a table of each row's position (2.6 against 2.6 ns an entry for a tenth of Suo's cells, 6.9 against 6.5 for a half) at a quarter of a byte a stored row where the table takes 4 (Suo: 140 KB against 2.2 MB on each decode worker; a 100 M-cell file: 25 MB against 400 MB). A pass row is its stored row for every cell or a prefix. A subset read once puts each cell at its place in the order it was given, which a rank cannot say | A row table `Int32Array(nObs)`; the identity held as a subset (8 bytes a cell on each worker, galloped through on every entry); one lookup for every subset |
| 2026-11-18 | Whether a matrix holds counts is read once, in the data-mapping probe, and the pass asks it there; a failed first-values read fails the facts | The form and the run must read one answer; a second home (the pass's own cached probe) kept a failed read as "unknown" for the node's life, and a run then resolved Automatic to seurat and PCA's values to stored without a word | A cached null; a second probe; resolving Automatic from an unknown |
| 2026-11-18 | Work several reads share (column access, stored keys, the counts fact, the reader's prefix counts, rows in store order, the identifier scan, row pointers) runs on `SharedWork`, each waiter on its own signal; what an opening reads ahead runs on no caller's signal and is forgotten if it fails | One caller's stop never fails another, the rule `utils/abort.js` states for every shared read. A read ahead joined by the opening would stop once the opening ended or was stopped after it returned, and the first gene would read it again; reported to a read that did not wait for it, its failure failed the first gene read (and was carried to the next opening) | A promise cached with its first caller's signal; a hold handed from the opening to the reader (the same result with a release on every path) |
| 2026-11-18 | A superseded pass ends its run, and nothing plans it again; a recipe's file inputs are checked against the catalog before any read | The run cannot know whether the person still wants it on the new cells; the recipe path must refuse a missing input with words and a code, as the run path does, and a read must not be its check | Re-planning from the majors inside the reader; the reader's plain error reaching the person |
| 2026-11-18 | Every cell of a modality's matrix is the cells it measured | A computation on a modality runs on the cells it measured at most, so that is what "every cell" means for its matrix; a price, which tells no scope, priced every cell and failed | A refusal of the price; telling a scope on every form change |
| 2026-11-18 | A pass reads two blocks at once | QC metrics' time followed the test host's answer time (3.1 to 3.5 s at 0.7 ms a request, 6 to 9.6 s at 1.5 to 4 ms): a block was read only once the one before was posted, so the link was idle while a block was decoded, cut and posted | More blocks at once (each holds a block and its slabs more; two kept QC within one mode) |
| 2026-11-18 | The pass programs take their shape, stream and walk from `pass/stream.js`; `matrix-totals` is the smallest, no longer a template | Four programs restated the stream's declaration and the shape: `blockOf` had four copies, `rowsOfUnit` three, `grainRows` two, the scope-row placement five, and the guides told the next builder to copy `matrix-totals.js` | A template program each pass program copies |
| 2026-11-19 | A first pass over a host on this machine is priced at its round trip at rest (since 2026-11-20 at no less than the host's own time a request of a pass, below); an `http:` host is HTTP/1.1 from its first request | The round trip under load is the median of the opening's last requests, taken while the opening's own reads kept the reader busy: the moment the file opened in, not what a pass's requests take (QC's first price on Suo varied 2.7 to 9.5 s on one code path). A loaded machine could make a burst pass the multiplexing test: the loopback test host was taken for HTTP/2 (`backgroundConcurrency` 99) in one of six loaded runs | The round trip under load for a host of this machine; learning an `http:` host's protocol from bursts |
| 2026-11-19 | The reader's request scheduling is not changed; the sixth HTTP/1.1 connection stays free during a pass | Nothing in the reader holds the requests under way below the link's concurrency (Measurements), and the price follows the depth already (0.54 to 1.01 of the run's time at every answer time measured). A browser serves what it queues beyond its connections first come, first served: a pass holding all six would make a read a view waits for wait behind up to two blocks' requests. The cost is at most a sixth of a request-bound pass over HTTP/1.1, and nothing over HTTP/2 | Reading more chunks at once (a block already asks for every chunk it touches; the link decides how many run) |
| 2026-11-19 | A Zarr chunk read for a pass is a `background` task, as an HDF5 chunk already was | `decodeChunk` sent every Zarr chunk as a foreground task whatever its read: a pass over a Zarr store (Suo) went ahead of the page's own reads, against the decode pool's priority rule | Foreground by format |
| 2026-11-20 | The reader's work nobody waits for (a gene index built ahead of need, one being kept) waits while a computation's requests run and while its result is written, and takes the reader thread in parts of about 2 ms; a read that waits for the index makes it work someone waits for | Opening the PBMC (CSR) lists its genes right after the first view, which starts the by-gene index about 0.4 s before QC metrics is asked; its keeping followed, ten pieces of 16 MiB each a CRC-32 and a synchronous write of 40 to 55 ms on the reader thread, yielding only to a graph's extraction. QC's first three `computedPut`s took 116 to 136 ms each (1 to 10 ms without) and its `mount` 356 ms (6 ms). Gating on a computation's requests alone left each request behind at most one piece; smaller pieces alone left the index taking turns between a run's requests (the landing's 20 sequential requests). Holding the reader for the run's whole write removes those turns | A grace after each computation's request (a fitted timeout); pausing the index during every page read (a field's or a gene's colours is one short read; the index's 2 ms parts already keep it near its idle time) |
| 2026-11-20 | A decoded chunk is timed on its decode worker, from the start of its decode | The rate is one decoder's, and the price multiplies it by the decoders a pass keeps busy (`decodingRate`). Timed from the hand-off, a chunk sent while its worker decoded another (two a worker), or to a worker still starting, counted the wait as decoding; beside the index's decodes the PBMC's first QC price was 0.84 to 1.16 s instead of 0.71 s | Timing from the hand-off |
| 2026-11-20 | A pass's reader is priced a time a decoded byte it takes in, beside its time an entry | The reader thread's time on a traversal was 700 to 766 ms on the PBMC (by cells) where its loop over the entries took 397 to 420; the rest, 255 to 370 ms for 287 to 291 MB decoded, was the chunks handed to the decoders and taken back, placed in their ranges, the indices widened from 64 bits, the blocks posted. By genes on Suo the same work took 350 to 410 ms for 350 MB beside a loop of 27 to 35 ms. The price had counted the loop alone, so QC metrics' first traversal of the PBMC was priced 445 ms for about 800 | A larger stated time an entry (the work follows the decoded bytes, 12 a stored entry on the PBMC's int64 indices, 8 on Suo's); the residual of a traversal less its other terms as the reader's time (it takes in whatever the link term misses) |
| 2026-11-20 | The reader's intake a decoded byte is measured on each pass, counted where the thread spends it, and the stated value is the same quantity | A first statement of 1.1 ns a byte came from a sampler of the thread's whole busy time, which held yields and waits that are no work of the pass. Counted where it is spent: 0.56 to 0.77 by cells on the PBMC, 0.60 to 0.86 by genes on Suo shared, 0.78 to 0.86 handed (25 passes, median 0.71): stated as 0.7 | Keeping the sampler's 1.1 as the stated value beside a measured value of another quantity: the first price and every later one would disagree by the difference |
| 2026-11-20 | A pass's fetches are priced at the link's background concurrency | `passLinkOf` passed the link's shaping concurrency beside it, and the transfer took the shaping one (six on an HTTP/1.1 host): a pass's requests run behind the page's reads at five, measured 4.9 under way on average over Suo's 5,334 | Pricing a pass at every connection |
| 2026-11-20 | A pass's requests are priced at no less than what the host took a request of the last pass over it, measured over the link's own requests of background work at the background concurrency, requests waiting or not, and kept once the pass ends; a host of this machine's too | Suo's pass keeps exactly five requests under way and none queued, so the link's time a request under load (which needs requests waiting) was never measured, and it was forgotten at every break anyway. During Suo's pass each request took 2.03 to 2.08 ms on average with five under way, against a round trip of 1.13 to 1.45 ms: the host answers about one request every 0.4 ms. Measured over a pass's own requests it is 0.39 to 0.64 ms on Suo (loads 10 to 76), its 5,334 requests then 2.1 to 3.4 s against traversals of 2.4 to 3.8 s, where its round trips over five priced 1.6 to 1.7 s | Counting every stretch with the background concurrency under way, the page's own reads included (an opening's bursts measured 0.15, 0.41, 0.53 and 1.06 ms a request and priced QC metrics' first run on Suo at 0.89 to 2.12 times its run); keeping only a stretch's last window (16 ends) |
| 2026-11-20 | seurat_v3's fit and the shares are stated over the genes that hold an entry, as the reader knows them, carried by the pass's cut | The fit was stated as `B·G·window(G)` over every gene; it runs over the genes that vary (on the PBMC 23,036 of 33,538), each point's window theirs, so the PBMC's step was priced 5.2 s for a 1.8 s run. Over the genes that hold an entry: 2.3 to 2.4 s for 1.8 to 1.9 s shared, 3.14 s for 2.98 s handed | A second count after the run (the plan's own `fitCount`), which no price before it can read; a stated rate refitted to the PBMC |
| 2026-11-20 | A row-major file's genes with entries are read from its gene index once the index's first pass has counted them, at no read; before, the price is said to be estimated where the count changes it | seurat_v3 as the first computation of a fresh PBMC page was priced over all 33,538 genes, 2.06 times its run; once the index built ahead of need has counted them (0.4 to 0.7 s after the opening on an idle page), 2,362 and 2,368 ms for 2,149 and 2,128 ms (1.10, 1.11; load 16 to 17). Before it has, 3.82 s for 2.07 to 2.26 s (1.70 to 1.85), said estimated | A sampling read of the gene indices for every first price (it costs every person a read); another dataset's share; a count from a traversal of fewer rows (it bounds nothing of more) |
| 2026-11-20 | A traversal's genes with entries bound a later scope only when it read every row; a dense matrix's traversal counts them too | The count a traversal of a scope of some cells made was kept as the bound of every later pass, of more cells too (QC metrics of the visible cells, then seurat_v3 of every cell priced over too few genes); a dense matrix's traversal counted none | Keeping a traversal's counts of fewer rows as a bound |
| 2026-11-21 | A pass's time a request is kept per host across visits and prices a visit's passes until one of its own measures the host; a host never visited is priced at its round trips, said estimated | The first pass of every visit was priced at the round trips: QC metrics' first price on Suo 0.62 to 0.89 of its run. Kept, a revisit's first price is 0.92 to 1.01 of its run where the first visit's was 0.77 to 0.84 (loads 15 to 19) | A stated time a request for a host of this machine (a fitted constant); scaling the kept pace by the round trips as the kept rate is (the pace that binds is the server's, not the path's) |
| 2026-11-22 | A pass's count and its price are one function of the fill rule (`passHeldBytes`): the reader counts from what it opened (the link's `inFlightEntries` at the read, the dtypes, the longest row, the largest gene), the price from the facts the reader gives of the same (`matrixPassFacts`' `blockRead`) | A pass counted `READ_AHEAD × 2 × SLAB_BYTES` of slabs (128 MiB) and the price three 1 MiB pieces under way, whatever the matrix held: a 360-entry matrix's pass counted 134,223,032 bytes. Two slabs at 8 bytes an entry also undercounted a disk read of float64 values (12 bytes an entry) and a remote host whose window (its largest request times its concurrency) passes two slabs. A bound the two compute differently would drift | A bound of the reader's beside the price's |
| 2026-11-22 | Each read is bounded by the matrix, and the blocks read at once multiply it | Two blocks read at once read disjoint majors within a traversal, but a stream of one block a traversal reads the same majors in consecutive traversals | One bound of the matrix for all reads together |
| 2026-11-22 | The blocks posted and not landed are bounded by the engine's `streamBytes` (shared: the slots in the arena; handed: each member's shares of its slots, every member counted), and a freed block counts as landed | The writer posts a whole block at once, so a piece size bounds nothing, and it dropped a block only on its landing word: a landing that came after the release kept the block counted with nothing to bound the count. The release is posted only once every member has passed every call naming the blocks it frees, so their pieces are in every slot that takes them | Three pieces under way; dropping a block on its landing alone |
| 2026-11-21 | Each kept link measure rests on the bytes of the visits that measured it, blended by one function | The round trip under load was weighed by every visit's bytes, also of visits that never measured it, and two copies of the rule were written out beside a third: a browse of 1 GB that measured none held a kept 400 ms against a next visit's 800 ms at 464 ms where the visits that measured it say 667 (`host-link-memory-contract`) | Weighing an optional measure by every visit's bytes; fading a measure on a visit that did not measure it (nothing to weigh it against) |

### Measurements that justify it

**A full traversal with no kernel** (2026-11-16, two reads in flight, blocks of
2^21 entries, the selection and the scope applied; load averages beside):

| Source | Picked from this computer | Served over loopback HTTP |
| --- | --- | --- |
| Suo, Cellucid-ready Zarr (CSC; 561,947 × 5,103; 43,691,461 entries; 16,384-element zlib chunks) | Chromium 0.93–2.1 s (load 52–79); Firefox 4.2 s at 1 decode worker, 1.4–1.7 s at 4–8 (load 24–28); WebKit 1.9–2.8 s (load 17–18) | request-bound, about 10,700 requests a traversal: Chromium 3.7–7.6 s (load 21–30); WebKit 5.2–6.5 s; Firefox 14–44 s at a load of 57–163 (not a usable number) |
| Its CSR copy | Chromium 0.85–1.5 s; Firefox 1.3–2.1 s at 4–8; WebKit 3.2–4.3 s | Chromium 9.9–22 s (load 50); WebKit 6.5–10.5 s |
| 10x PBMC 10k v3 `.h5` (CSR by cell; 11,769 × 33,538; 24,825,783 entries; int64 indices) | Chromium 0.49–1.1 s; Firefox 0.69–1.4 s at 2–8; WebKit 0.28–0.77 s | about 600 requests: Chromium 0.40–1.2 s; WebKit 0.29–1.2 s; Firefox 0.72–3.1 s |

What binds: decoding in Firefox below 4 decode workers; the request count of a
Zarr folder of small chunks over HTTP (the reader thread busy 4–20 % of the
time); the reader thread on the 10x `.h5` from 4 decode workers on (busy 60–85
%, converting int64 indices and ordering unsorted rows). The reader's own time
an entry with no kernel was 20–45 ns from a picked file in Chromium and WebKit,
30–100 ns in Firefox at 1–2 decoders, 100–200 ns from a served Zarr folder and
12–50 ns from a served 10x `.h5`.

**Nothing is reused from one traversal to the next.** The decoded-chunk cache
(256 MiB in Chromium, 128 MiB in WebKit) is smaller than a traversal's decoded
bytes (Suo: 333 MiB), and least-recently-used over a cyclic scan keeps nothing:
traversal 2's hit share equals traversal 1's (1.5 % with every gene, 55 % with
4,000 genes). This is why a pass read more than once is held resident where
the room holds it ({ref}`compute-record-engine`).

**The share of a block a bound leaves empty**: CSR with 4,000 of Suo's 5,103
genes 21 %; CSR with 4,000 scattered genes of the PBMC's 33,538 89 %; the PBMC
with scanpy's `seurat` top 4,000 88 % (they hold 12 % of the entries); CSC under
a half-cell scope 50 %. No float follows from it.

**MatrixMarket** (the PBMC as 10x-style text: 302 MiB, 77 MB gzipped; Node, load
40): a traversal parsing the text took 0.82–1.4 s, gunzip alone 0.67–1.5 s (one
thread, binding from 2 decode workers on), against 0.3–0.8 s for a stored matrix
of the same size.

**The totals traversal's share of the default chain** (2026-11-16): one
PBMC-size cell-major traversal reads in 0.3–0.8 s in Chromium and WebKit and
0.7–1.5 s in Firefox; the default Prepare chain on the PBMC reads the matrix
about 13 times, each costing at least one such read, while the kernels on top
are small (PCA's work over the 12 % of entries the selected genes hold is under
0.1 s a traversal). The totals traversal is therefore at most about 1/13 (7.7
%) of the chain, under the tenth that would have moved the totals into each
program.

**The variance's cancellation bound.** A sequential float64 sum of `n` squares
has a relative error of at most about `n·ε` (ε = 2^-53), so the variance's
relative error is at most about `n·ε·(1 + mean²/var)`. For a gene of counts,
whose variance is at least about its mean, at a million cells and a mean of 100
the worst case is about 1e-8 of the variance and the typical error (`√n·ε`)
about 1e-11; the values summed are float32 (6e-8). The test holds the mean and
the variance against numpy's two-pass formula within 1e-13 and 1e-11.

**`matrix-totals`** (Node 26, one thread, a 20,000 × 4,000 matrix of 4,799,215
entries, load 19): by cells 9.5 ns an entry, by genes 13.0; with 2,000 genes'
totals asked for, by cells 34.7 (every unit's binary search of every row), by
genes 15.7. Its stated rates are 1.3 ns an entry on shared memory and 1.5 on
handed-over buffers (the three engines' kernel rates, 0.9–1.8).

**The price against the run** (2026-11-17, `matrix-totals` over every cell and
gene, Chromium 158, three runs in one page, alone among heavy jobs; the first
run has no rate and says "time not known yet"; at the gang and decoder split of
that day, 6 workers and 2 decoders):

| Source | Transport | Load | Run 2: price / took | Run 3: price / took | Peak priced | Reader ns an entry |
| --- | --- | --- | --- | --- | --- | --- |
| PBMC `.h5`, picked | shared | 8.8 | 2,598 / 2,515 ms | 2,554 / 2,496 ms | 113.7 MiB | 87.8 |
| PBMC `.h5`, served | shared | 7.7 | 2,653 / 2,600 ms | 2,623 / 2,578 ms | 113.7 MiB | 87.4 |
| Suo Zarr, picked | shared | 7.2 | 2,225 / 2,107 ms | 2,160 / 2,105 ms | 138.6 MiB | 1.3 |
| Suo Zarr, served | shared | 6.0 | 4,082 / 4,086 ms | 4,081 / 4,092 ms | 138.6 MiB | 1.3 |
| PBMC `.h5`, picked | handed | 6.3 | 2,636 / 2,727 ms | 2,606 / 2,677 ms | 269.8 MiB | 88.4 |
| Suo Zarr, picked | handed | 5.6 | 2,325 / 2,388 ms | 2,276 / 2,303 ms | 373.9 MiB | 1.3 |

The PBMC's reader time an entry was mostly the comparator sort of rows a 10x
file stores unsorted; on Suo (by genes) the reader thread waits while the decode
workers subset each gene. **After the key sort**, the reader's time an entry on
the PBMC was 15.6 ns (87.9 before) and its part of a traversal 0.38 s (2.18 s):

| `matrix-totals`, runs 2 / 3, ms | 6 workers and 2 decoders, comparator sort (load 7) | 6 and 2, key sort (load 4) | every worker and decoder, key sort (load 5) |
| --- | --- | --- | --- |
| PBMC `.h5`, picked, shared | 2,553 / 2,495 | 739 / 734 | 646 / 630 |
| Suo Zarr, picked, shared | 2,093 / 2,104 | 2,210 / 2,174 | 2,121 / 2,111 |
| Suo Zarr, served, shared | 3,986 / 3,803 | 4,108 / 4,073 | 3,968 / 3,939 |
| PBMC, handed over | 2,681 / 2,672 | 908 / 910 | 859 / 857 |
| Suo, picked, handed over | 2,275 / 2,286 | 2,393 / 2,313 | 2,366 / 2,358 |

**The write-through of the first traversal** (Suo's folder served under a
name that is not loopback, a pass over every gene: 63.6 MB in 5,334 requests;
Chromium, load 10–17): this browser writes kept pieces at 13–17 MB/s (origin
private storage, checksums included). On a fast link the pass took 9.6 s
keeping and 5.6 s not; over 50 Mbit/s and 20 ms, 28.1 s against 28.2 s. Priced
with the writes added, measured / price was 0.95–1.03 kept and 1.15–1.72 not
kept.

**A slow link** (2026-11-16, a prototype of PCA at four Krylov steps on Suo
served under a mapped name through a throttle of 20 ms a response and 50 Mbit/s
shared, Chromium): with kept parts the run took 39.5 s against a price of 25.4
s (1.56); with nothing kept 143.6 s against 114.8 s (1.25); with nothing kept
and the stream resident 51.3 s against 38.6 s (1.33). With kept parts every
traversal after the first fetched nothing and took 0.9 s, the local rate: the
selected genes' chunks are a subset of those the totals traversal kept. The
price held within a factor of 2; most of what it missed was the link's request
turns under load. Every run gave the same bits; the longest frame was 17 ms.

**The decode workers' lookup** (2026-11-18, Node 26.11.1, alone among heavy
jobs, load 7 to 16; `keepSubsetRun` over Suo's real CSC rows, 43,691,461
entries in 43 runs of about 2^20, one thread, median of 5, two rounds):

| Scope | Before: sorted rows walked by gallop | After |
| --- | --- | --- |
| every cell | 30.9 and 31.0 ns an entry (1.35 s a traversal) | rows below: 6.9 and 6.6 ns (0.29–0.30 s) |
| every other cell | 27.9 and 27.5 ns | rank bitmap: 8.8 and 8.5 ns |
| every tenth cell | 15.0 and 15.3 ns | rank bitmap: 3.8 and 3.8 ns |

The every-cell case is what every gene-major pass of a Cellucid-ready file
pays on every traversal: at Suo 1.35 s of decode-worker CPU a traversal for the
lookup alone, about four times the traversal's inflate. A rank bitmap against a
table of each row's position (same loop otherwise, median of 7, load 20 to 23):
every other cell 6.88 against 6.54 ns, every tenth 2.60 against 2.58, every
cell 3.72 against 2.70; the bitmap holds 140,488 bytes a worker at Suo, the
table 2,247,788. A whole gene-major traversal of Suo's X through the reader's
pass (every cell, 22 blocks, 8 decode workers on Node's threads): 3.16 to 3.49
s before, 1.86 to 2.06 s after (one first traversal of 11.68 s at load 14.5,
not seen again, its cause not found and left out of the ratio); the reader
thread's own time a traversal 24 to 33 ms before, 12 to 15 after. In Chromium
(the scale spec, alone, load 6 to 14) gene selection went from 9.0 and 10.9 to
6.8 and 7.2 s shared (10.6 → 7.4 handed), seurat_v3 from 4.5 and 5.7 to 3.5
(5.8 → 3.8), QC metrics from 4.9 and 5.9 to 3.4 (5.4 → 3.9); PCA, held resident
after its first traversal, moved little. What the pass counts of its rows on
the decode workers: one more worker adds exactly the bytes one worker is sent
(before, a pass of every other cell of 300 counted 600 bytes a worker where each
was sent 1,200, and Suo's every cell 2.2 MB counted for 4.5 MB sent).

**The reader's requests under way** (2026-11-19, QC metrics on Suo: a CSC Zarr
folder of 16,384-element chunks, 5,432 to 5,441 requests a traversal, 65 MB;
handed-over buffers, Chromium, runs alone at a load of 2.1 to 7.0, three runs
each; the datasets' host held Suo in memory and answered every request only
after a fixed time; "under way" is time-weighted over the span the step's
requests covered):

| Host | Answer time | QC metrics | Requests under way (mean; most) | Share of the span at five | Price said |
| --- | --- | --- | --- | --- | --- |
| HTTP/1.1 | 0 ms (answer 0.05 ms) | 2.81 to 2.86 s | 0.20 to 0.21; 6 | 0 (the host idle 79 % of the span) | 2.39 to 2.61 s |
| HTTP/1.1 | 10 ms | 14.3 to 14.5 s | 3.94 to 4.01; 6 | 72 to 73 % | 12.3 to 12.4 s |
| HTTP/1.1 | 30 ms | 36.2 to 36.8 s | 4.50 to 4.54; 6 | 84 to 86 % | 28.9 to 30.3 s |
| HTTP/2 | 0 ms (answer 0.3 ms) | 3.12 to 3.14 s | 0.59 to 0.76; 32 to 55 | (not request-bound) | 2.83 to 3.18 s |
| HTTP/2 | 10 ms | 2.91 to 2.97 s | 18.5 to 21.2; 99 | (not request-bound) | 1.61 to 1.76 s |
| HTTP/2 | 30 ms | 2.98 to 3.01 s | 47.9 to 48.3; 99 | (not request-bound) | 2.66 to 2.71 s |

Over HTTP/1.1 the time is the requests times the answer time plus each
connection's turnaround (the browser handing a body to the reader's worker and
the worker asking again, 1.9 to 2.4 ms), over five: 5,441 × (30.7 + 2.3) ms / 5
= 35.9 s against 36.2 to 36.8 s measured. A timeline of a 30 ms run in quarter
seconds holds 4.5 to 4.8 requests under way from the pass's first block to its
last. Over HTTP/2 the pass keeps 48 requests under way at 30 ms and is bound by
the reader's own work, 3.0 s at every answer time. The PBMC's `.h5` (one file,
CSR) is read in a few dozen large ranges: 1.7 to 1.9 s at 0, 10 and 30 ms. An
earlier reading of "about 1.2 requests under way" was the host's busy share on
a host answering in under a millisecond (the step bound by the reader's and the
gang's work, the host idle most of it), not the pass's depth: read as the depth
it predicted 2.3 minutes at a 30 ms answer time. Before the read ahead, at a
median answer of 1.1 to 1.2 ms, QC took 5.6 to 6.0 s; after, 3.1 to 3.5 s, and
the slow runs left (6.1 to 7.1 s, 3 in 27) were a host reading its files from a
disk cache another run had emptied (its median answer 3.2 ms instead of 0.8),
which the scale spec's host holding Suo in memory took away.

**The reader's work an entry**, measured as a pass's reader-thread time over
its entries: by cells 9 to 23 ns (the synthetic file, the PBMC), by genes 0.48
to 0.51 ns after Suo's first traversal in six quiet runs (stated 14 and 0.5).

**The reader's work nobody waits for, beside QC** (2026-11-20; the PBMC, 11,769
cells × 33,538 genes, CSR `.h5`, opened on the deployed origin and the six steps
dispatched one after another, Chromium, each run a fresh browser, alone; price /
run in seconds). Before, QC metrics and QC flags only (load 3.2 to 3.8):

| | QC metrics | QC flags |
| --- | --- | --- |
| index ahead of need (as shipped), 5 runs | 0.84–1.16 / 1.39–1.89 | 0.14–0.35 / 0.05–0.29 |
| no index ahead of need (in a scratch tree), 5 runs | 0.71 / 1.03–1.08 | 0.06–0.07 / 0.05–0.06 |

With the per-request gate and pieces only (15 runs, load 3.9 to 7.5): QC 0.76–0.77
/ 1.07–1.19, flags 0.06–0.13 / 0.07–0.08. With the run's hold, on the final tree
merged with the integration branch (15 runs, load 3.6 to 7.1):

| | QC metrics | QC flags | gene selection | PCA | UMAP | Leiden |
| --- | --- | --- | --- | --- | --- | --- |
| handed (8) | 0.76–0.77 / 0.99–1.04 | 0.04–0.07 / 0.07–0.08 | 1.91–2.02 / 1.99–2.07 | 7.23–7.29 / 8.77–9.20 | 1.67–1.68 / 1.39–1.43 | 0.17 / 0.15 |
| shared (7) | 0.75–0.77 / 0.92–0.98 | 0.03–0.07 / 0.06–0.07 | 1.74–1.86 / 1.90–1.92 | 6.73–6.76 / 8.14–8.44 | 1.19 / 1.17–1.23 | 0.17 / 0.15 |

QC metrics takes what it takes with no index at all, in one mode. QC flags'
first price there is the price's own question, answered at its cause in
{ref}`compute-record-run` (the start of the pool's workers under way, and the
action's own stages).

**QC metrics' first traversal, term by term** (2026-11-20, Chromium, alone, an
instrumented copy of the tree; the reader thread's busy time sampled by a
zero-delay message loop during the pass, gaps over 1 ms counted; one-minute load
1.4 to 5.7):

| | PBMC (CSR `.h5`, by cells, 24.8 M entries, 13 blocks) | Suo (CSC Zarr, by genes, 43.7 M entries, 22 blocks) |
| --- | --- | --- |
| the traversal | 775 to 841 ms | 2,181 to 2,293 ms |
| priced read before (transfer or decode, + entries × 14 or 0.5 ns) | 438 to 457 ms (decode 98 + reader 348) | 1,220 to 1,478 ms (requests 5,334 ÷ 6 × 1.45 ms + 22) |
| the reader thread's busy time | 675 to 766 ms, of which its loop 397 to 420 | 383 to 440 ms, of which its loop 27 to 35 |
| its other work: decoders' messages, placing, widening, posting, yielding | send 24 to 29, answers 24 to 35, place 30 to 32, widen 66 to 68, post 23 to 91, yield 18 to 58 ms | send 78, answers 21, post 45 to 116, yield 48 to 71 ms |
| decoders (5, or 4 at times) | 512 to 603 ms of their own time for 288 to 291 MB | 886 to 919 ms for 350 MB, and 266 to 277 ms cutting genes |
| requests | 30 to 33, 35 MB | 5,334, 66.7 MB, 2.03 to 2.08 ms each on average, 4.9 under way |
| the pool's first start | 27 to 41 ms for 8 | 35 to 48 ms for 8 |

With the intake, the background concurrency and the bundle's start counted:
QC metrics' first price over its run 0.88 to 0.95 on the PBMC (15 fresh browsers,
load 7.8 to 15.6), 0.86 to 0.92 shared and 0.80 to 0.87 handed on Suo (before:
0.72 to 0.78 and 0.61 to 0.70); seurat_v3 on the PBMC after QC metrics and the
deviance 2.33 to 2.40 s for 1.77 to 1.88 s shared, 3.14 s for 2.98 s handed
(before: 5.2 s for 1.8 s, and 5.33 s for 2.95 s), on Suo 1.07 to 1.13. The fit's
own rate (one worker of a full gang, ns a count of the new statement): Suo 98.0
to 99.9 shared, 102.6 to 106.5 handed; the PBMC 42.0 to 42.9 shared, 98.6 to 99.9
handed, stated as their geometric means, 65 and 100. The shares (deviance,
PBMC), stated likewise in the new count: 830 and 1,300.

**A pass's time a request and its intake, measured** (2026-11-20, Chromium,
alone, a fresh browser each, the tree with logging; the stated intake still 1.1
in these runs; the other project's processes held the machine at a load of 4 to
76 throughout):

| | one-minute load | QC metrics' first price / run | traversal | intake, ns a decoded byte | a pass's time a request |
| --- | --- | --- | --- | --- | --- |
| Suo shared (by genes, 5,334 requests) | 7 to 76 | 0.62 to 0.89 (13 runs; 1.24 once the opening's bursts were counted) | 2.40 to 3.38 s | 0.60 to 0.86 | 0.41 to 0.64 ms (load 31 to 76) |
| Suo handed | 10 to 12 | 0.71 to 0.87 (5 runs; 1.05 and 2.12 with the opening's bursts) | 2.36 to 2.53 s | 0.78 to 0.86 | 0.39 to 0.41 ms (load 10 to 11) |
| PBMC shared (by cells, about 30 requests) | 13 to 19 | 0.84 to 0.91 (5 runs) | 0.80 to 0.93 s | 0.56 to 0.77 | none: no stretch of a window of ends |

The pass's time before and after the intake is counted (QC metrics' run, the two
trees in turn under one alone slot): Suo 4.39 and 3.01 s before, 3.15 and 3.33 s
after (load 15 to 20); the PBMC 1.06 and 1.10 s before, 1.02 and 1.05 s after
(load 6 to 9). A counted point costs 52 ns (two `performance.now()` and an
addition, Node, loaded machine); a Suo traversal counts about 27,000 (0.06 % of
it), the PBMC's about 2,400. On the final tree (load 8 to 19), the PBMC's six
steps in 15 fresh browsers: every step within 1.28 to 1.51 of its price; the
scale spec's Suo Prepare passes on both transports (load 9 to 13); the workflow
walk's price tests pass on both datasets (load 7 to 10).

**A first visit and a revisit** (2026-11-21, Chromium, alone; each run a fresh
browser that opens Suo from the datasets host on this machine and runs QC
metrics, then a fresh page of the same browser profile that opens it from the
same host again and runs it again; the host holds Suo in memory and keeps no
version, so both visits fetch the whole pass, 350 MB in 5,334 requests; load 15
to 19):

| | first visit: price / run | revisit: price / run | the pace the first visit kept |
| --- | --- | --- | --- |
| Suo shared | 2,098 to 2,242 ms for 2,731 to 2,779 (0.77, 0.79, 0.82), said estimated | 2,593 to 2,681 ms for 2,729 to 2,834 (0.92, 0.95, 0.96) | 0.355 to 0.371 ms a request |
| Suo handed | 2,285 to 2,392 ms for 2,830 to 2,872 (0.80, 0.81, 0.84), said estimated | 2,746 to 2,761 ms for 2,724 to 2,809 (0.98, 1.01, 1.01) | 0.379 to 0.381 ms a request |

The revisit's price rests on no rate this machine has not measured (it is not
said estimated): its kernels' rates were measured by the first visit's run, and
the host's pace by its pass.

### Tried and reverted

| What | Why it went |
| --- | --- |
| A table of each row's position (`Int32Array(nObs)`, −1 outside) as the pass rows' lookup | As fast as the rank bitmap (within 5 % on Suo's rows) at 16 times its memory on every decode worker |
| Reading more chunks at once in the pass | A block already asks for every chunk it touches (about 250 requests a block at Suo, two blocks at once), and the link decides how many of those run |
| A prototype reader that copied a 10x row's entries in stored order | A member's binary search then found the wrong entries: the block form's minor indices must ascend, which is the canonical rule's first step |
| Column sums a member's rows at a time | The same variances but other bits between orientations; grains folded in grain order made every run equal |
| A CSC pass of every cell read in-thread, the subset kernel only for a subset | Two paths for one rule; retaining the pass rows on the decoders makes the one path cost a gallop over rows that are all in scope |
| CSR row pointers of a column window cached in a map of the pass's own | Memory nobody counted; they are read for the call |
| A price of a share from every cell's facts scaled down | A CSR share was priced as every cell; the price takes the cost at the share instead |
| One span for the key sort (2^26), refusing a longer major | Keys pass 2^53 above a minor index of 2^27 and reorder silently; runs of 2^21 are exact |
| A key buffer kept by the module | 5 % faster, held for a worker's life |
| The writes through inside the reader's term | Measured / price 1.83 on a fast link |
| Gating the reader's background work on a computation's requests alone, with 2 ms pieces | Within the factor, but QC flags' first price reached 1.86 times its run, and QC ran about 80 ms longer than with no index: the index took a turn between each of the landing's 20 sequential requests (its stores took 140 ms against 30) |
| A host's time a request from every stretch of the link under load, whoever's requests they are | On Suo the opening's bursts left 0.15, 0.41, 0.53 and 1.06 ms a request in four fresh browsers, against 0.41 to 0.51 for a pass's own; QC metrics' first price came out at 0.89 to 2.12 times its run. Requests a view waits for are timed by what else the reader thread does as their answers come, and are of other kinds (metadata, obs columns) than a pass's chunk reads |
| Dropping a block from what is under way only on its landing, and bounding the price by the slots | The count could then pass the bound when a landing word came after the release; the writer drops on either word instead |
| The last window of a pass's ends alone | Kept at a break, the last 16 ends stood for the whole pass: 0.25 to 0.35 ms on Suo, where the pass took 0.44 to 0.53 a request |

### Known limits and open items

- **A Zarr folder of small chunk files served over HTTP/1.1 is
  request-bound**: its time is its requests times the answer time and the
  connection's turnaround, over five. A host that multiplexes (HTTP/2, HTTP/3;
  GitHub, Hugging Face and most CDNs do) or a store with fewer, larger objects
  (a sharded Zarr v3 store, a `.zarr.zip`, an `.h5ad`) is not. The turnaround of
  2 to 2.4 ms a request on each HTTP/1.1 connection is the browser's and the
  worker's.
- **An `https:` host's protocol is still learnt from bursts where the host
  hides its Resource Timing**: a thread busy enough to handle every completion
  of a burst together, late, can still make an HTTP/1.1 host's burst pass the
  multiplexing test when the link's shortest round trip is also above the
  burst's.
- **The decode pool's rate prices a pass's decoding as every decoder at once**,
  as if each ran on a core of its own; on Suo it never binds.
- **The first pass ever over a host is priced at its round trips.** Nothing can
  measure a pass's time a request before a pass has run, and an opening's reads
  do not: on a host this browser has not read a pass from, QC metrics' first
  price on Suo is 0.77 to 0.84 of its run, and the price says it is estimated.
  Every later pass, in that visit and in later visits to the host, is priced at
  what the last pass measured.
- **A pass too short to measure the pace leaves the host unmeasured.** A pace
  needs a stretch of a window of ends with the background concurrency under way
  (`RECENT_REQUESTS`, 16): the PBMC's pass of about 30 requests measures none, so
  a first pass over another matrix of such a host stays priced at its round
  trips and said estimated; its round trips price it within the factor there
  (QC metrics 0.66 to 0.91 of its run).
- **An origin is one host.** The pace is kept by origin (scheme, host and port):
  a different server answering on the same port of this machine is priced at the
  earlier server's pace until its first pass measures it.
- **The seconds before a row-major file's gene index has counted its genes.** The
  index is built ahead of need after the opening, behind every read the page
  waits for and every computation (`_backgroundTurn`): on the PBMC, 0.4 to 0.7 s
  on an idle page, about 10 s while a computation runs beside it at a load of 19.
  Until then seurat_v3's fit, the residuals' and the deviance's shares are priced
  over every gene, 1.70 to 1.85 times the run on the PBMC, and the price says it
  is estimated.
- **The reader's time not counted to a read.** The thread also handles each
  fetch's answer, schedules the promises between them, collects garbage and
  yields: none of it is counted to a read (`spent`), so a pass's read term is
  under its traversal by it, as is the run by the stages around the pass: QC
  metrics' first price on the PBMC is 0.66 to 0.81 of its run with the stated
  intake of 0.7.
- **A fitted value is made once a distinct x.** The loess fits each distinct log
  mean once, and genes of equal totals share one: the PBMC's 23,036 genes that
  vary have 5,643 distinct means (Suo: 3,489 of 5,102). No price before the run
  knows the ties; the stated count is the bound over the genes that hold an
  entry, and a rate measured on one dataset carries its ties to the next. Within
  the factor on both datasets.
- **Stated work over a bound elsewhere.** The Pearson residuals' shares and PCA's
  residual basis count a batch's distinct totals at most its cells
  (`DISTINCT_PRICED`, `n`), Leiden and UMAP a graph's entries at their bound
  (`entriesMost`): over by their bound's ratio, within the factor on both
  datasets (Leiden 1.25 to 1.33 on the PBMC).
- **A computation that reads a gene through the gene index** (no Compute method
  does) waits for the index as a person's read does: the index then goes on for
  it whatever runs. An analysis's reads (differential expression, a dot plot) are
  page reads, not a computation's: work nobody waits for takes 2 ms turns between
  their parts, not none. The kept parts of a remote file whose version is known
  are written as their responses arrive (`kept-parts.js`), the pass's own work;
  on the PBMC served from memory none are written, so this was not measured.
- **A chunk a pass and a page's read share** (one decode for both) keeps the
  priority of the read that started it, as an HDF5 chunk group does. A
  MatrixMarket folder's stream share is parsed as foreground work: it is one
  stream for every caller, a person's genes read among them.
- **The pass rows' lookup is counted once for each decode worker** the pool may
  run, the most it is sent to; a pass whose runs reach fewer workers holds less
  than it counts.
- **A stream the run holds whole has its posted blocks bounded by its whole
  first traversal.** Its slots are that traversal's blocks, so the writer never
  waits for a slot and could post all of them before one lands: the price counts
  them so (Suo's gene selection, shared: priced 0.89 GiB against 0.58 GiB
  counted, within the factor of 2), though landing is prompt and the count never
  comes near it. A writer that also waited for block `b − STREAM_SLOTS` to land
  before posting block `b` would bound every stream at two blocks; it would pace
  a resident stream's first traversal by the landing word's round trip through
  the page, and is not built.
- **The decoded chunks a store keeps** are the memory model's decoded chunks
  (`formats/io/decoded-budget.js`, the `decodedBlocks` share), not the pass's
  part; a chunk being decoded on its way into a range is in neither.
- **An opening cancelled while it reads a CSC matrix's column pointers of a
  store another opening still reads** (a step taken over in place) lets that one
  small read finish; the store's close stops it otherwise.
  `embedding-payload.js` `_transformOf` and `_embedding` answer a read whose
  shared transform was cancelled by reading again for itself rather than
  joining shared work: correct, but it reads the embedding again.
- The moments' variance loses digits for a gene whose values are huge and
  nearly equal, as scanpy's same formula does.
- `blocksOf` and `inMemoryMatrix` hold a matrix in both orientations and its
  selected copy: they are for examples, tests and the in-memory fill.
- A by-cells call that sums very many genes' totals costs every unit a binary
  search of every row of the block.
- A modality's matrix is read whole by genes for a prefix scope (the prefix
  counts are the root X's).
- R objects (`.rds`/`.rda`) are read as the stores they are transcoded to; their
  pass is held by the store layouts' tests, not by an R corpus case of its own.
- Kept data this made again: {ref}`compute-record-store`, Known limits.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The pass's parts | `numerics/pass/` (`blocks.js`, `cuts.js`, `entries.js`, `grain.js`, `kinds.js`, `moments.js`, `sums.js`, `pearson.js`; `pass/README.md`) | `numerics-pass` |
| The reference program | `numerics/programs/matrix-totals.js` | `numerics-programs`, `numerics-pass` |
| The reader's pass | `data/anndata/reader/matrix-pass.js`, `data/anndata/reader/fill-held.js` (`passHeldBytes`, `BlockRead`), `numerics/engine/handoff.js` (`openStreamWriter`), `data/anndata/matrix-access.js` (`rows.passBlock`, `passGenes`, `retainPassRows`), `data/anndata/subset-entries.js` (`rankLookupOf`), `data/anndata/reader/mapping-probe.js` (`matrixValueFacts`), `data/anndata/transcode/matrix-market.js` (`hold`), `formats/zarr/chunks.js` (`decodeChunk`) | `compute-reads-contract` (a pass's rows looked up in every form; the working set read with one and two decode workers; a pass keeps every request the link runs at once under way: a stand-in link of 4, 16 or unlimited connections answering 10 ms late on a virtual clock; every decode task under way during a pass of a Zarr store, a Cell Ranger file and a CSC Zarr store is background work) |
| Shared work, reads ahead | `utils/abort.js` (`SharedWork`, `SharedWorks`, `sharedOnce`), `data/anndata/reader.js` (`readAhead`), `prefix-reads.js` (`startPrefixReads`), `data/base-anndata-adapter.js` (`completeMappingCandidates`) | `gene-reads-fetch-once`, `open-cells-resize-orchestration`, `data-mapping-log1p-hvg-contract`, `formats-io-contract` |
| The link's protocol, depth and a pass's pace | `formats/io/link.js` (`watchProtocol`, `backgroundConcurrency`, `passRequestMs`), `data/host-link-memory.js` (`thisMachinePricing`, `rememberHostLink`, `rememberedPassPace`, `blendedMeasure`), `data/anndata/reader/matrix-pass.js` (`passLinkOf`), `app/compute/price.js` (`unknownPassPace`) | `formats-io-contract`, `subsample-share-cost-contract`, `host-link-memory-contract`, `compute-reads-contract`, `compute-run-contract` |
| The reader's intake and its genes with entries | `formats/io/activity.js` (`spent`), `formats/io/decode-pool.js`, `data/anndata/values.js`, `data/sparse-column-index.js` (`entryCount`), `numerics/pass/cuts.js` (`genesWithEntries`), `app/worker-pool/kernel-run.js` (`passIntakeNs`) | `compute-reads-contract`, `compute-run-contract`, `numerics-pass` |
| Work nobody waits for, and a decoder's own time | `data/anndata/reader.js` (`_backgroundTurn`, `_forComputation`, `_holdComputation`), `data/anndata/kept-column-index.js` (`keepRun`), `formats/io/decode-worker.js` (`DecodeTimes`), `formats/io/decode-pool.js` (`noteDecoded`, `decodingRate`) | `compute-reads-contract` (every compute read and `computed…` request is in the worker's `computation` group) |
| The price of a traversal | `data/anndata/subsample-plan.js` (`matrixPassCost`, `passReadMs`), `data/kept/kept-parts.js` (`keptWriteBytesPerMs`) | `subsample-share-cost-contract`, `kept-parts-contract` |
| The pass in a run | `app/compute/chain.js` (`runChain`, `passKey`), `app/compute/run.js` (`openEngine`, `chainSplit`), `app/compute/price.js` (`passesOf`, `remakeMsOf`) | `compute-run-contract` |

(compute-record-prepare)=
## The Prepare methods: QC metrics, QC flags, gene selection, PCA

### What it does now

Four methods of the family Prepare (`family: 'prepare'`) take a count matrix
to a latent space: `qc-metrics`, `qc-flags`, `highly-variable-genes` ("gene
selection") and `pca`, in that order in `METHODS`. Each is a method like
wave 0's ({ref}`compute-record-methods`); each but QC flags reads the
expression matrix as a pass ({ref}`compute-record-pass`). Their results go
under scanpy's keys and are validated against scanpy (or, where scanpy has no
function, against a transcription of the paper or of Single-cell Best
Practices) on planted and real data.

#### Ground the four share

- **Which matrix is read: the counts.** `app/utils/field-roles.js`
  `countsMatrix(matrices)` names the counts by name and content: a layer named
  as counts (`counts`, `raw_counts`, a UMI layer, then any name with `counts`
  as a word), then `raw`, then `X`, each only when its stored values are
  counts. A layer named otherwise is never the counts. The method's Matrix
  option overrides it (`MATRIX_OPTION`). On a matrix that is not counts, the
  flavours that need counts are drawn disabled with "needs counts"
  (`methods/shared.js` `ruledOutWithoutCounts`, by the matrix a run reads:
  `candidates.js` `matrixRead`), Automatic reads the matrix as stored, and the
  status line says so.
- **Where the cells' totals come from** (one rule, `data/library-sizes.js`
  `totalsSourceOf`): the file's `uns['cellucid']['totalCounts']` field, then a
  field named like a total (`field-roles.js` `librarySizeFields`), each only
  for the **mapped** matrix; any other matrix's totals are summed. A computed
  `total_counts` is never a library-size source (no feedback loop). A stored
  total is read from its obs field beside the matrix with no traversal; summed
  totals are a `matrix-totals` step in the chain.
- **The values a method computes from** are its flavour's: counts, the
  log-normalised counts (each cell scaled to the target by
  `fround(target / total)`, then `fround(log1p(y·f))`, the expression
  transform's arithmetic), Pearson residuals, or the stored values. The target
  is the session's Expression values target (10,000 or the median, frozen as a
  number, {ref}`compute-record-prepare-ui`), recorded in the recipe; a step
  records the expression domain as read only when its values normalise.
- **Values it cannot compute from.** A kernel's `ended(made)` answers what the
  run read that it cannot compute from (`kernels/counts.js` `notCountsOf`: read
  as counts, any entry that is not a whole number of 0 or more, or that a
  float32 rounds; read as stored, any that is not finite). The run is refused
  with them (`methods/shared.js` `notCountsSentence`, code `not-counts`) before
  anything is stored. The rule is in the kernel's closure; the sentence is not.

#### QC metrics

`compute.qc-metrics` (program `qc-pass`) writes scanpy's
`pp.calculate_qc_metrics` columns in one read of the matrix. On the cells:
`total_counts`, `log1p_total_counts` (float32), `n_genes_by_counts` (int32),
`log1p_n_genes_by_counts` (float64), `pct_counts_in_top_<N>_genes` (float64,
one an N of `percent_top`: 20, 50, 100, 200, 500; default 20),
`total_counts_<f>`, `log1p_total_counts_<f>`, `pct_counts_<f>` (float32, one a
family of `qc_vars`: `mt`, `ribo`, `hb`; default all three). On the genes of
the axis read (`raw.var` for `raw.X`): `n_cells_by_counts` (int32),
`mean_counts`, `log1p_mean_counts`, `pct_dropout_by_counts` (float64),
`total_counts`, `log1p_total_counts` (float32). Every column is a final; the
name is the set form (a file that stores any key of the set gets every key
numbered together). The gene families are `GENE_FAMILIES` under scanpy's keys
(`QC_FAMILY_KEYS`), matched against the gene names the data mapping names on
the axis read; a family's chip shows how many genes it matched. Diagnostics:
`distributions` (histograms of the log1p totals and genes) and the scatter of
totals against genes, coloured by each cell's mitochondrial share where that
family was asked (`counts-genes-mt`, Best Practices' quality plot), else plain
(`counts-genes`).

By cells, a grain unit makes every number of its rows, gene units make each
gene's; by genes, a row unit owns its cells' state across blocks. A row's
largest `max(percent_top)` values are kept in one bounded min-heap in both
forms (`pushLargest`) and summed the same way (`sumsOfLargest`: largest first,
then the row's implicit zeros, then negative values), so the order the entries
arrive in changes no bit. The per-cell state is gathered on the first worker
and placed at scope rows by one unit, which also takes the medians.

#### QC flags

`compute.qc-flags` (program `qc-flags`) writes `obs['outlier']`,
`obs['mt_outlier']` and `uns['outlier_thresholds']` by Single-cell Best
Practices' rule, read again on 2026-11-17 (its notebook of 2026-09-29):

- `outlier`: beyond `nmads` (5) median absolute deviations (unscaled), either
  side, of `log1p_total_counts`, `log1p_n_genes_by_counts` or
  `pct_counts_in_top_20_genes`;
- `mt_outlier`: beyond `mt_nmads` (3) deviations above the median of the logit
  of `(total_counts_mt + 1) / (total_counts + 2)`, **and** `pct_counts_mt >
  mt_percent` (8). `mt_nmads` null writes no mitochondrial flag.

The flags are plain booleans, as scanpy's, unless the program counted a cell
with no total (then a nullable boolean column, the cell holding no flag).
Thresholds are per group of `groupby` when `per_sample` (default true);
`groupby` left to Automatic is the sample field by its name (`field-roles.js`
`sampleField`), else every cell together, which is what `per_sample` off
computes: the form's Samples then says "Automatic: every cell together", and a
result's "Computed from" table says the same of a labeling that read no field
(`define-method.js` `INPUT_KINDS[kind].none`, read by the form and by
`describe.js`); cells of no category are one more group. The recipe records
`per_sample` as the run takes it (`kernels/qc-flags.js` `resolve`: true only
where a sample field was read, `groupsRead(shape) !== null`), so the recipe, its
scanpy line ("# per sample, each group on its own" only where groups were read)
and its recipe id say what was computed, and asked per sample on cells no
sample field groups it is the same result as per sample off, reused across the
switch. A metric whose MAD is 0 flags nothing in that group and says so
(`no_deviation`). The record holds `params`, `groups` and, for each metric,
float64 lists `median`, `mad`, `lower`, `upper`, `cells` (one entry a group and
a last one for the cells no group names). The flags read a QC metrics result:
left to Automatic the newest holding what they need, else the file's own
scanpy-named columns, else QC metrics computed first in the same run with the
newest result's options plus what is missing. In one run they read the metrics
where the run made them. No matrix is read: a changed threshold costs
milliseconds. Diagnostic: `thresholds` (the chosen group's histogram between
its bounds, the group with the most flags first). Which QC metrics role each
metric of the record is the values of is said in one place: the program says
the buffer each metric is of (`QC_FLAG_METRIC_BUFFERS`, read by its own
`metricValues`), the kernel the role each input is read from, and the kernel
exports the metric's role (`THRESHOLD_ROLES`), which the thresholds diagnostic
draws from (a missing column refuses with its name).

Each rule is held where it is made. A metric whose MAD is 0 flags nothing at
every layer: the validation runs the flags per sample on scanpy's metrics with
one sample's top-20 share held at one value in most of its cells and three cells
far from it (a constant group flags nothing with or without the guard, so only
values that differ under a deviation of 0 tell the guard apart), and holds the
program's guard (`qc-flags.js` `beyond`), the summary's `no_deviation`, the
method's notes (counted, never read word by word) and the diagnostic (no
reference line, one note in that group). The mitochondrial rule is the logit's
upper side and a strict cut on the share: two groups (a share of about 30 % and
about 2 %, a cut-off of 10 %) hold that a cell far under the first group's lower
bound with a share of 15 % is not flagged and that a cell above the second
group's upper bound whose share is exactly 10 % is not. Best Practices' own
float32 code may differ from the float64 rule only within 1e-6 of a cut, or
where its float32 cut is no number: the reference generator records, cell by
cell, each rule whose verdicts differ with the cell's distance from the float64
cut, and the cells whose values make a float32 cut no number; the validation
holds every difference to that, those cells to be exactly the cells with no
count, each flag's differing cells to the reference's count and each float64
verdict to the reference's flag. On the seeded matrix 14 cells differ on
`outlier`, all on the top-20 share, whose float32 median is no number because
of the one cell with no count.

#### Gene selection

`compute.highly-variable-genes` selects the genes that vary most in five
flavours, one row each of one table (`numerics/programs/hvg-flavors.js`
`HVG_FLAVORS`, at L0 because the kernel and both programs read it; it holds no
words): whether a flavour models counts (and is refused on a matrix of none),
what it reads of counts it does not model (normalised, or normalised and log1p),
whether a matrix the data mapping marks log1p is read back through `expm1`,
whether its model takes each cell's summed total, the pass's mode, its
dispersion rule, how its batches combine (averaged dispersions, the median of
places, the sum), whether it selects by cut-offs, the options it reads, the
statistic a candidate must have, the statistics it writes (and those it writes
with a batch key), the keys it orders genes by and what its summary adds. The
method's choices and which a matrix of no counts rules out, the options'
visibility, the outputs a recipe writes, `ranked`, the summary's and the
diagnostics' `when`s, the kernel's recipe and chain, and the programs' checks
and buffers are all read from the rows; a new flavour is a row, its maths in the
two programs, and its words (the method checks at load that every row has words
and that every option and statistic a row names is declared). Automatic becomes
a flavour in one place, `flavorOf(asked, {holdsCounts, nTop})`: the binomial
deviance when the matrix read holds counts and a number of genes is asked, else
seurat (values that are not counts, values not known, or a selection by
cut-offs). The kernel's `resolve` calls it, and so do the form's `when`s with
the counts of the matrix the form says the record reads, so Automatic shows the
options of the flavour it will be; a recipe never holds `auto`, and the method's
`code` and `reference` read a recipe and refuse a flavour that is no row. The
five: `deviance` (the default on counts: Townes et al. 2019, as Best
Practices advises, 4,000 genes), `pearson_residuals` (Lause, Berens and Kobak
2021), `seurat_v3` (Stuart et al. 2019), `seurat` and `cell_ranger`. On a
matrix that is not counts the default is `seurat` on the stored values. It
writes `var['highly_variable']`, the flavour's statistics under scanpy's names
(`means`, `dispersions`, `dispersions_norm`, `variances`, `variances_norm`,
`residual_variances`, `highly_variable_rank`, `binomial_deviance`; with a batch
key `highly_variable_nbatches` and, for seurat, cell_ranger and Pearson,
`highly_variable_intersection`) and `uns['hvg'] = {flavor}`. A run under keys
an earlier result holds replaces that result whole (the earlier flavour's
columns do not stay beside the new ones). It lands as the mapping's highly
variable genes when the mapping names none on that gene axis.

The chain: a `matrix-totals` step when the totals are summed, then `hvg-pass`
over every gene, then `hvg-select`. `hvg-pass` reads every gene's moments in
each batch on its first traversal; between traversals it fits seurat_v3's loess
(log10 variance on log10 mean, dloess's direct surface, in units of 1,024
points) and each gene's clip, Pearson's residuals of the cells with no count
over each batch's distinct totals, and the deviance's log shares; a second
traversal (seurat_v3, Pearson, deviance) sums the clipped values, the residual
corrections or the deviance terms. `hvg-select` finishes each flavour per batch,
combines the batches, orders the genes as scanpy sorts them and takes exactly
the number asked among the candidates (genes in at least `min_cells` cells,
default 20), writing the selected positions a later step reads. A candidate is
a gene in enough cells with its flavour's statistic (by cut-offs, with a mean).
A variance needs two cells, so a batch of one cell is left out for every
flavour, and with no batch used (batched, or a scope of one cell) no gene has
its statistic and none is selected, which the run says; `batches` and
`batches_left_out` are in every summary (with no batch key every cell is one
batch). seurat and cell_ranger on a stored matrix leave a value that is not
finite out of its gene's numbers and count it (`non_finite`, said with QC
metrics' sentence, `methods/shared.js` `nonFiniteSentence`). cell_ranger reads
no number of bins (it bins by the means' percentiles); seurat_v3 with batches
orders by its rank, then the batches, as scanpy sorts and as its `ranked` says;
cut-offs keep scanpy's rule (a gene whose normalised dispersion is no number
meets cut-offs as `nan_to_num` makes it). Diagnostics: the flavour's statistic
against the mean (`dispersions`, `variances`, `residuals`) or each gene's
deviance, selected and not apart, each declaring the axes it draws
({ref}`compute-record-prepare-ui`).

#### PCA

`compute.pca` computes the principal components of the selected genes as
scanpy's `pp.pca` and writes `obsm['X_pca']` (float32, cells × k, NaN outside
the scope), `varm['PCs']` (float32, every gene of the axis × k, 0 for a gene
outside the selection) and `uns['pca']` (`params` with `zero_center`,
`use_highly_variable`, `mask_var` and `layer` where a layer was read;
`variance` and `variance_ratio`). All three are intermediates. `X_pca` is a
latent the mapping can name and a layout candidate, as a stored one is; it
lands as the mapping's latent space when the mapping names none. Neighbors'
latent input makes PCA when the dataset has no latent space, and PCA's mask
input makes a gene selection when there is none: on a file with no embedding a
UMAP plans gene selection → PCA → neighbors → UMAP in one run.

The program `pca-krylov` is randomized block Krylov iteration (Halko,
Martinsson and Tropp 2011; Musco and Musco 2015) on `C = X̃ᵀX̃`, the mean taken
out two-sided and implicitly (`X̃B = XB − 1(μᵀB)`, `X̃ᵀỸ = XᵀỸ − μ(1ᵀỸ)`), the
matrix read as a stream and never copied or centred in memory:

- **values** `log1p` (the default on counts), `pearson_residuals` (each cell's
  total over every gene, each gene's over the scope, `theta`, `clip`
  defaulting to √n) or `stored`; optionally not centred (scikit-learn's
  `TruncatedSVD`) and optionally scaled (`x / σ_g`, ddof 1, a σ of 0 kept at
  1), the scaling applied to the basis so the kernels are the same;
- **steps**: each gene's moments and the entries' kinds in the first
  traversal; a start block of Rademacher draws by var position and column, so a
  gene keeps its draws when the selection changes; `q + 1` products, each
  followed by two block Gram–Schmidt passes and two QRs (a column dead below
  `2^−30` of its norm before); Rayleigh–Ritz on the live columns (`tred2` /
  `tql2`); the loadings `V = QW` with scikit-learn ≥ 1.5's sign (the gene of
  largest |loading| positive); one more traversal for the scores;
- **work in scratch**: the start block's orthonormalisation and each product's
  two QR decompositions work in one scratch buffer, `qr` (`householderQrWorkLength(G, l)`),
  the start's Rademacher draws laid where their block is answered; the by-genes
  reader of a product's second traversal keeps its per-gene cursors in the
  scratch `cursor`; the Rayleigh–Ritz eigen problem works in `eigen`
  (`symmetricEigenWorkLength(m)`) and `columns`, named by its phase alone, so
  counted on one member. No phase of PCA makes an array of its own
  ({ref}`compute-record-engine`). On a resident run each log1p value is made once,
  in place (`values`), and on handed-over buffers the product's second traversal
  folds through the row units that own Ỹ;
- **sizes** (`krylovSizes`, recorded): `k = min(n_comps, n − 1, G − 1)`,
  `l = min(k + 10, G)`, `q = 10`. The kernel refuses fewer than two cells or
  genes first (`too-small`); `krylovSizes` throws a `TypeError` that names the
  call and no words (a broken invariant, in PCA's kept code). Traversals by cells `q + 3` (13), by genes
  `2(q + 1) + 1` (23), one more by genes when scaled, plus the chain's totals
  step where the values normalise. The rank is the components whose eigenvalue
  is above `2^−30` of the first; those past it are zero.
- Pearson residuals' cells of no entry are summed by distinct totals
  (`R = D + Z0`: `H_t = Σ_g r0(t·p_g)·M_g`), `r0` evaluated where it is used.

The summary answers the cells, genes, components, the components that vary
(`rank`), the variance explained, the first component's share, the elbow (the
component furthest below the chord of the scree, both axes on [0, 1]), the cells
left out (no total) and `variance_ratio`, so an agent reads the scree through
`compute.result`. A kernel's `reads` brings the loadings (genes × k), variance
and ratio into the page once its steps ran; the page places the loadings at
their var positions as float32. Diagnostic: `variance` (variance ratio bars, the
cumulative line, the elbow, and the columns a neighbor graph of this PCA read).

#### References and fixtures

- **One reference environment** for every offline generator of the Prepare
  methods: `.environments/compute-references/venv`, built by
  `.environments/bootstrap.sh compute-references` from one lock,
  `cellucid/scripts/compute-references.lock`: the whole `pip freeze` (51
  packages, CPython 3.12.13) of `scanpy==1.11.5 anndata==0.12.19
  scikit-misc==0.5.2 scipy==1.16.3 scikit-learn==1.9.0 statsmodels==0.14.6
  pandas==2.3.3` with numpy, h5py, mudata, networkx and umap-learn, installed
  `--no-deps` then `pip check`. It is never used at test time; each generator
  has `--check`.
- **One counts model** (`scripts/generate-counts-fixtures.py`): six types with
  disjoint markers (log2 fold 2 to 3), log-normal libraries, Gamma–Poisson
  counts (θ = 10), real mitochondrial, ribosomal and haemoglobin symbols, 2 %
  dying cells, ambient counts and near-empty droplets, one gene with no count
  and one with exactly 1 everywhere. It writes `tests/fixtures/compute/synthetic-counts.h5`
  (a Cell Ranger 3+ matrix, 3,000 barcodes × 2,000 genes, written by the
  formats corpus's own Cell Ranger writer and read back with `sc.read_10x_h5`)
  with its truth and the reference chain run on it, and
  `tests/browser/fixtures/compute-counts.h5ad` (600 × 300, three samples) with
  three variants: `-first-class` (scanpy's stored twin of each Prepare
  structure), `-raw` (counts in `raw`, log-normalised values in `X`) and
  `-log1p` (a matrix that is not counts).
- **The references of the methods**: `scripts/generate-prepare-fixtures.py`
  (QC metrics by scanpy, QC flags by the Best Practices rule in float64, gene
  selection's five flavours by scanpy, dloess's direct fit and the binomial
  deviance in two algebras) → `tests/fixtures/compute/prepare-reference.json`;
  `scripts/generate-pca-reference.py` (scanpy's ARPACK on Pancreas and the
  synthetic counts: log1p, not centred, scaled, Pearson residuals) →
  `tests/fixtures/compute/pca-reference/`.
- **The real PBMC.** The sample catalog's sixth sample, `pbmc10k`: 10x Genomics'
  "10k PBMCs from a Healthy Donor (v3 chemistry)" filtered matrix (Cell Ranger
  3.0.0; 11,769 cells × 33,538 genes; 24,825,783 entries; CC BY 4.0, the
  licence confirmed by the owner), published in cellucid-datasets byte for byte
  as 10x serves it, fetched by a pinned build record (URL, bytes, SHA-256),
  opening to the empty view on the names basis ({ref}`compute-record-no-embedding`).
  `scripts/generate-pbmc-reference.py` writes the reference chain on it
  (`tests/fixtures/compute/pbmc10k-reference.json`).
- **Workflow 1 as an acceptance walk** (`tests/browser/compute-workflow-counts.spec.mjs`):
  the synthetic file and the PBMC, each opened to the empty view, then QC
  metrics, QC flags, the flagged cells hidden, gene selection and PCA on the
  visible cells, PCA's diagnostic drawn, expanded and downloaded, UMAP (the
  first view), Leiden, Expression values to log1p, Marker genes, clusters
  renamed after their population, the session and the AnnData copy saved;
  with a Python holding scanpy the copy is read and a neighbor graph built from
  its `X_pca`, and the session applied by cellucid-python and cellucid-r gives
  the same bytes. Every bar is the walk's agreement with the reference chain
  run on the same file: the flagged cells' Jaccard index with the reference's
  at least 0.95 (sets, not counts), at least 0.99 of the reference's 4,000
  selected genes, the subspace of PCA's loadings against ARPACK's on the app's
  genes at least 0.9999 (PCA's own validation bar), Leiden's adjusted Rand
  index at least the reference's mean less twice its spread over seeds, and a
  marker of each population in the first 20 of its cluster. A second test of
  each file holds each computed step within twice its price, timed from Run to
  the landing on the machine's own cores; it compares times, so it is tagged
  alone and runs only on a machine running nothing else
  (`CELLUCID_BROWSER_SET=alone`, {doc}`14_testing_ci_and_release_process`),
  never in CI.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-16 | Gene selection is one method with a flavour option (deviance, Pearson residuals, seurat_v3, seurat, cell_ranger) | One method's keys, form and help; a run under the same key replaces the whole earlier selection | One method a flavour; a mix of two flavours' columns |
| 2026-11-16 | QC is two chained methods: QC metrics (the pass) and QC flags (from the metrics, no matrix read) | A changed threshold never reads the matrix again | One method that reads the matrix for every threshold |
| 2026-11-16 | Defaults follow Single-cell Best Practices where it and scanpy differ: deviance with 4,000 genes on counts; unscaled MADs, 5 on the three QC metrics and the mitochondrial rule as the chapter states it; PCA not scaled; flags per sample | The owner's rule that Best Practices usually wins over scanpy's defaults | scanpy's defaults everywhere |
| 2026-11-16 | PCA is randomized block Krylov with implicit centring, 50 components, on the selected genes' log-normalised values | Against ARPACK, block Krylov reached a subspace overlap of 1.00000 and a 15-neighbour graph agreeing 0.998 to 1.000, where power iteration reached 0.84 to 0.88; no copy of the matrix is written | Power iteration (the plan's first wording); a copy of the centred matrix |
| 2026-11-17 | Ten Krylov steps | The smallest q that meets every bar on the validation's datasets: eight steps (enough on Suo and the PBMC with 4,000 genes) fails on Pancreas and the synthetic file, whose flat spectral tail is the hard case; an independent prototype gives the same numbers there, so the shortfall is the method's. It costs two traversals by cells and four by genes over eight | q = 8 |
| 2026-11-17 | The sign rule is scikit-learn ≥ 1.5's, by the gene loadings | scanpy's results carry it | Signs by the scores |
| 2026-11-17 | Automatic values: log-normalised on a matrix the probe says holds counts, as stored on any other | Automatic should not choose a refusal | Log-normalising an unknown matrix |
| 2026-11-17 | The size factors are no field of their own | scanpy writes no key for them; the totals are QC metrics' `total_counts` | A Cellucid key |
| 2026-11-17 | Every QC metrics column, both orientations, one read and the same bits; scanpy's arithmetic where it fixes the bits (`pct_counts_in_top_N` as `(T / t) · 100` in float64, `pct_counts_<f>` a float32 quotient then a float32 product) | On the seeded reference every column is bit-identical to scanpy's except two float64 log1p columns, at most one ulp (det-math against libm) | A second traversal; our own arithmetic order |
| 2026-11-17 | The finish of QC metrics is one unit on the first worker | On handed-over buffers a parallel finish needs every cell's state shared to every worker; one unit costs under a tenth of a run (Measurements) | A finish split by cell ranges |
| 2026-11-17 | QC flags in float64 over the values that are numbers; comparisons strict; a metric whose MAD is 0 flags nothing in its group | An order statistic is one number whatever order the cells arrive in. The chapter's own code runs on float32 and takes `np.median` with NaN, so a cell with no count leaves the top-20 metric flagging nothing; on the seeded reference that differs in 14 cells, all for that reason | float32 thresholds; NaN in a median |
| 2026-11-17 | The flags are plain booleans unless a cell had no total | A computed `outlier` reads in pandas as `bool`, as scanpy's and the stored twin are; decided from the program's count, since the engine may hand the mask over unread | A nullable column always |
| 2026-11-17 | The flags' record is `uns['outlier_thresholds']`, with one list entry a group | The thresholds are what Best Practices' rule decided, kept with the groups they were taken in | `uns['outlier']` |
| 2026-11-17 | Exactly n genes are selected, ties to the gene first in the file, in every batch | A recipe says how many genes were taken; scanpy takes every gene tied with the last (the summary counts those left out as `tied`) | scanpy's tie rule |
| 2026-11-17 | The candidate floor (`min_cells`, default 20, Best Practices' `filter_genes(min_cells=20)`) masks the selection only; every statistic is over every gene | The statistics stay scanpy's; the floor keeps genes of a few cells out of the selection | Filtering genes out of the matrix |
| 2026-11-17 | seurat reads counts normalised directly (`float32(y · float32(target / total))`), not `expm1` of float32 log values; cell_ranger merges equal percentile edges where scanpy raises; a batch of one cell is left out and said; Pearson clips each batch at the square root of its own cells, and a cell with no count has residual 0 | Each is the definition with no rounding of scanpy's own path, or a case where scanpy fails or reuses another batch's number | Following scanpy where it raises or misplaces |
| 2026-11-17 | The loess fit lives in `hvg-pass`, between its traversals | The clip must be known before the second traversal, and one stream step is what a resident stream can hold | The fit in `hvg-select` |
| 2026-11-17 | `n_top_genes` null is scanpy's cut-offs for seurat and cell_ranger; the ranking flavours then take 4,000 (recorded) | A refusal there would make a recipe of the options' own grid refuse; the number says what is done | Refusing null |
| 2026-11-17 | A run under keys an earlier result holds replaces that result whole, for every method | Before, a seurat_v3 selection followed by a deviance one kept the first's `variances_norm` beside the second's columns, and a Leiden run of other options kept the first's modularity | Replacing key by key |
| 2026-11-17 | One reference lock holding the whole freeze, no GPL package; one counts model for every counts fixture; `--check` compares content | The bars compare numpy's `percentile` and `median` exactly, so a transitive version that moves changes a fixture; HDF5 records write times, so bytes cannot be compared | A top-level request; a model a fixture; byte comparison |
| 2026-11-17 | The synthetic `.h5` lives in `tests/fixtures/compute/`, not the formats corpus | The corpus's generator rewrites its index and drops entries it did not write | A corpus entry |
| 2026-11-17 | The deviance is a numpy transcription of the paper's formula (Townes et al. 2019) | No GPL code is read or ported; scry is GPL | Reading scry |
| 2026-11-17 | The PBMC reference ranks markers by Wilcoxon with tie correction, and takes exact neighbours | The app's Marker genes test is R's `wilcox.test` (tie corrected), and the populations must be found as the app ranks; scanpy's approximate neighbours fail on the pinned scipy above 4,096 cells, and a reference should be exact | scanpy's untied Wilcoxon; pynndescent |
| 2026-11-18 | Gene selection's flavours are one table at L0, the words in the method; Automatic is resolved once (`flavorOf`), also by the form's `when`s; `code` and `reference` read a recipe and refuse `auto` | Seven hand lists restated what a flavour is and drifted: cell_ranger's recipe carried `n_bins`, an option it does not read (two ids for one result, `n_bins=` in its line); seurat_v3's `ranked` with batches left out `nbatches`; Automatic showed no flavour option, so a person on Automatic with Genes left blank could not reach the cut-offs it selects by; the reference page printed scry's R line in a `python` fence, the fence taken from Automatic read one way and the body another | Lists kept in step by a test; Automatic resolved where each reader needs it |
| 2026-11-18 | No gene is selected when no batch has two cells, and the run says why, for every flavour | seurat_v3, Pearson residuals and the deviance took the first genes of the file on a scope of one cell | A selection of the first genes |
| 2026-11-18 | What Automatic reads is said once (`candidates.js` `matrixRead`: named, or a layer by a counts name, then `raw`, then `X`, each when it holds whole numbers, else the mapped matrix as stored), and the form rules out the choices that need counts by it (`ruledOutWithoutCounts`) | A layer of whole numbers under another name (scVelo's `spliced`) beside a log-normalised `X` offered the deviance, Pearson residuals, seurat_v3 and PCA's log-normalised values, which the run then refused | The form's own guess at the matrix |
| 2026-11-18 | QC flags' tests hold each rule at the layer it is made, by values a removed guard would change | Constant columns flagged nothing with or without the MAD-0 guard; one group cannot hold both mitochondrial edges; a count of differing float32 cells would let a far-off difference pass | Constant columns; counts in place of cells |
| 2026-11-18 | Workflow 1's price bar is a test of its own, tagged alone | Its walk is held in CI in every engine; the price is a machine's time and is compared only on a machine running nothing else | Comparing the walk's times in CI |
| 2026-11-19 | QC flags' record metrics map to QC metrics' roles in one place (`QC_FLAG_METRIC_BUFFERS`, `THRESHOLD_ROLES`) | The diagnostic restated the map (`THRESHOLD_METRICS`) and the program kept a `switch` of its own: a renamed role would have drawn an empty histogram silently | Three copies kept in step by a test |
| 2026-11-22 | A recipe records what the run did, not what was asked: QC flags' `per_sample` is true only where a sample field was read | Asked per sample on a dataset that names no sample field, the thresholds were every cell's together while the recipe said "Per sample: yes", its scanpy line "# per sample", and the same flags had two recipe ids across the switch, so a kept result was not reused. Every other kernel's `resolve` was checked for the same: gene selection records `batch_key` as named and reads the batches exactly then, `n_top_genes` as the bound asked (the summary says asked and selected); PCA `n_comps` as `krylovSizes` clamps it, `values` as resolved, `clip` as taken; neighbors the resolved dimensions, `exact` and search parameters, the seed only where the search draws; QC metrics its families and shares in their choices' order; Leiden and UMAP each parameter the program runs | Recording the option as asked (the form says what the run does either way) |

### Measurements that justify it

**PCA's quality against scanpy 1.11.5's ARPACK in float64** (Node, one
thread; load 5–15; bars: subspace overlap ≥ 0.9999, 15-NN overlap ≥ 0.995,
variance relative error ≤ 1e-6 where the gap to the next component is ≥ 1 %,
per-component |cos| ≥ 0.9999 there, signs equal):

| Case | q | Subspace | 15-NN | Variance error, gap ≥ 1 % | Elsewhere |
| --- | --- | --- | --- | --- | --- |
| Pancreas log1p (2,000 `seurat` genes) | 8 | 0.9999982 | 0.9989 | 4.4e-6 (fails) | 9.6e-6 |
| | 9 | 0.9999999 | 0.9998 | 2.1e-7 | 4.6e-7 |
| | 10 | 1.0000000 | 1.0000 | 8.4e-9 | 1.5e-8 |
| Pancreas log1p, scaled | 9 | 0.9999465 | 0.9931 (fails) | 3.5e-6 (fails) | 1.9e-4 |
| | 10 | 0.9999946 | 0.9981 | 3.3e-7 | 2.6e-5 |
| Pancreas log1p, not centred | 10 | 1.0000000 | 1.0000 | 1.4e-9 | 1.4e-8 |
| Pancreas Pearson residuals | 10 | 1.0000000 | 1.0000 | 2.6e-13 | 9.8e-13 |
| Synthetic log1p (every gene) | 8 | 0.9984730 | 0.9514 (fails) | 7.2e-6 (fails) | 1.1e-3 |
| | 9 | 0.9998670 (fails) | 0.9850 (fails) | 6.0e-7 | 2.1e-4 |
| | 10 | 0.9999889 | 0.9961 | 4.1e-8 | 2.8e-5 |
| Synthetic Pearson residuals | 10 | 0.9999968 | 0.9980 | 1.3e-7 | 1.1e-5 |

On Suo and the PBMC with 4,000 genes (a prototype, 2026-11-17), q = 6 failed
the subspace and 15-NN bars, q = 7 the variance bar, q = 8 met every bar.
Every run of the prototype and of the program gave one digest per dataset and q
across three engines, both transports, 1 to 8 members, resident or not, and by
cells against by genes.

**PCA through the product's modules** (q = 10, 50 components, Chromium, alone,
load 5–17, a fixed selection, second run): Pancreas (2,000 genes) 2.8 / 2.9 s
shared / handed on 8 workers, 6.6 s on 1; the PBMC (4,000 genes, by cells) 7.9 /
8.4 s, 15.6 / 16.0 s on 1; Suo (4,000 genes, by genes) 31.6 / 42.6 s, about 122 s
on 1. The totals step took 0.1 s, 0.65 s and 2.1 s. With the stream held
resident (2026-11-17, same day, {ref}`compute-record-engine`): the PBMC 5.5 s
and Suo 24.4 s on 8 shared workers. The time in a person's wait (from Run to
the result landed) and the budgets set from it are in {ref}`compute-record-run`.

**Reading's share of PCA** (a prototype at q = 8, shared memory, 6 workers and
2 decoders; seconds; "resident saves" is the share of PCA's time a stream read
once removed):

| Source | Engine | PCA, s | PCA resident, s | Resident saves |
| --- | --- | --- | --- | --- |
| Suo CSC, picked folder | Chromium / Firefox / WebKit | 18.3 / 26.6 / 25.1 | 18.5 / 20.5 / 14.7 | −1 / 23 / 41 % |
| Suo CSC, served | Chromium / Firefox / WebKit | 38.4 / 89.8 / 49.9 | 16.9 / 22.9 / 17.0 | 56 / 75 / 66 % |
| Suo CSR copy, picked | Chromium / Firefox / WebKit | 15.8 / 29.2 / 29.4 | 14.2 / 18.0 / 12.1 | 10 / 38 / 59 % |
| PBMC `.h5`, picked | Chromium / Firefox / WebKit | 6.3 / 17.0 / 5.6 | 3.8 / 5.8 / 3.1 | 40 / 66 / 45 % |
| PBMC `.h5`, served | Chromium / Firefox / WebKit | 6.6 / 16.2 / 5.3 | 3.9 / 5.5 / 3.0 | 41 / 66 / 43 % |

**Kernel rates** (one thread on blocks in memory, ns an entry, load 3.8–4;
Chromium / Firefox / WebKit): by cells the moments 25–28 / 36–39 / 18–20, a
60-wide product `rows` 101–102 / 135–136 / 83, `gsum` 105–109 / 138–139 / 94–95,
the scores 90–92 / 118–125 / 76; by genes `cells` 116–128 / 144–155 / 101–112,
`genes` 113–122 / 143–153 / 100–112. The transform alone costs 18–31 ns a value.
By genes a member walks a block one row unit at a time, keeping the unit's rows
of `Y` in cache: with one row range a member the phases cost about 250 ns an
entry at Suo. A fully dense block costs 0.99 to 1.14 times the same arithmetic
without an index.

**QC metrics and QC flags in one chain** (Chromium, alone, load 7–18, the
second of two runs; "kernel" from blocks the page holds, "product" from the
reader as a run does):

| Dataset | Transport | Kernel ms, 8 / 1 workers | Product ms, 8 / 1 workers | Browser peak MB |
| --- | --- | --- | --- | --- |
| Pancreas (by genes, 2.2 M entries) | shared | 29 / 64 | 113 / 146 | 680 |
| | handed | 58 / 80 | 136 / 154 | 680 |
| PBMC (by cells, 24.8 M) | shared | 114 / 447 | 721 / 715 | 1,110 |
| | handed | 224 / 489 | 783 / 734 | 1,360 |
| Suo (by genes, 43.7 M) | shared | 663 / 1,772 | 2,585 / 2,578 | 1,450 |
| | handed | 733 / 1,914 | 3,071 / 2,643 | 2,120 |

The read dominates (a product run takes its reader's time whatever the
workers); the finish costs about 85 ns a count at Suo (240 ms of 663); QC
flags take 4–108 ms; no frame passed 17 ms. Against the seeded reference: the
integer columns and totals equal, means 0 ulp, float32 log1p 0 ulp, float64
log1p ≤ 1 ulp, shares 0 ulp; the flags exactly equal per sample and over every
cell, thresholds within 1e-12.

**Gene selection** (Chromium, alone, load 3–11; the whole method from the
reader, second run, 8 workers, ms; deviance / Pearson / seurat_v3 / seurat /
cell_ranger): Pancreas 190 / 188 / 195 / 171 / 180 shared, 241 / 233 / 216 /
210 / 219 handed; PBMC 1,554 / 1,560 / 1,735 / 1,359 / 1,473 shared, 2,206 /
1,972 / 3,002 / 1,545 / 1,589 handed; Suo 4,830 / 4,646 / 2,530 / 4,329 / 4,591
shared, 5,693 / 5,092 / 2,949 / 4,537 / 4,588 handed. At Suo the totals step is
2.2 s of the deviance's 4.8 s. Validation: seurat and cell_ranger means and
dispersions 2e-16 from the transcription, normalised dispersions bit-equal as
float32, selection Jaccard 1 against scanpy; seurat_v3 against dloess direct
1.5e-14, against scanpy's interpolated fit 2.9e-3 at worst, Jaccard 1; Pearson
7.9e-15 against the dense transcription; deviance 1.1e-14 against the closed
form. On the synthetic file seurat_v3's 500 genes hold all 240 planted markers,
the deviance's 168 of them, as the reference's own deviance does.

**The reference chain on the synthetic file** (truth of
`synthetic-counts.h5`): 92 cells `outlier` and 69 `mt_outlier`, every dying
cell and near-empty droplet among them, 15 healthy cells too, 2,905 kept;
seurat_v3 (1,000 genes) selects all 240 planted markers; the ARI against the
planted types is 1.0 for each of five Louvain seeds. The file is 3,014,099
bytes (2,919,586 non-zeros, density 48.7 %).

**Workflow 1** (Chromium, the machine's own ten cores, a fresh browser):
synthetic — 95 cells flagged, equal to the reference's; ARI 1 (bar 1); subspace
≥ 0.9999; Python and R apply equal. PBMC — 1,204 flagged, equal to the
reference's; 4,000 of 4,000 genes shared; ARI 0.841 against a bar of 0.729 (the
reference's Louvain spread); the six canonical populations' markers in their
clusters' top 20; PCA's first variance ratio 0.1393 against ARPACK's 0.13929;
Python and R apply equal.

**The tutorial quotes the reference.** The counts-to-clusters tutorial
({doc}`../h_analysis/16_tutorial_counts_to_clusters`) walks workflow 1 on the
PBMC and quotes as its results (in bold) only numbers the reference chain holds:
the file's size, the cells each flag marks and keeps, the medians and the
thresholds back from the log1p and logit scales the rule works on, the genes
selected and the first component's share of the variance.
`tests/compute-tutorial-contract.test.mjs` reads the page and fails on a bold
number the reference does not hold. A number of one run that no test holds (the
clusters Leiden found, 24 in the walk where the reference's Louvain labels have
22; a gene family's size) is not quoted.

**What a run measures, alone** (`compute-scale.spec` "Prepare from its
matrix" per transport: QC metrics, QC flags per sample, gene selection by its
default and by seurat_v3 under its own name, PCA of 50 components on the
deviance's genes, neighbors on `X_pca` at 50 columns with its recall; each step
held to its budget, the five Prepare steps to the chain's; the price to a
factor of two of time and counted memory; no frame over 50 ms; PCA's stored
bytes at most `4nk + 4Gk + 64 KiB`). The budgets and the runs they come from
are in {ref}`compute-record-budgets`; the same recipe gives the same digests on
both transports. `compute-long-day.spec` walks a day of Prepare on a file of
counts (600 × 300): QC metrics, QC flags, seurat_v3 then deviance under one
name (the second replaces the first whole), PCA, neighbors from it, a QC pass
stopped while it runs, PCA removed from the browser and made again; after each
end nothing of a run is counted, the stopped pass lands nothing and keeps no
arena, PCA is kept at rank 0 below every final with a cost to make again, and
made again it gives the same digests. Two more cases show what a pass keeps:
over the counts file served as a remote file with a version (answered through
the browser context's route, `tests/browser/helpers/versioned-host.mjs`, since a
host on this machine sends no version and keeps nothing), QC metrics' pass
writes what it reads through to the file's parts, which Stored lists in use by
the tab, which room made while the tab reads them leaves, which a later visit's
pass (another key, the same counts) reads with no request, and which room made
once the file is closed removes, leaving the person's results; and a MatrixMarket
folder's map and matrix share are kept transcodes (rank 1), read by a later pass
with nothing converted again, nothing of the pass counted once it ends, left by
room made while a tab reads them and removed once none does. Each case compares
what the kept-data catalog counts with the files on disk (Known limits).

**Gene selection's table** (`computeInline`, 20,000 × 2,000 counts at 10 %,
500 genes, median of 7, load 6.3 → 5.6; before / after the flavour table, ms):
seurat 241–244 / 242–259; cell_ranger 342–345 / 342–353; seurat_v3 195 /
189–193; Pearson 431–447 / 425–430; deviance 587–609 / 582–599: no change beyond
noise.

**QC flags' tests against mutants**: before, 29 tests of `numerics-prepare`,
`compute-validation-qc-flags` and `compute-diagnostics-contract` passed under
each of eight mutations (the kernel's `no_deviation` forced to 0, the deviation
note's or the per-group note's condition false, the diagnostic's note removed,
its reference-line guard forced true, the program's deviation guard removed, the
mitochondrial rule two-sided, `>=` for `>` on the share); after, 31 tests and
every mutation fails at least one. A planted entry in a copy of the fixture
fails the float32 test (a mitochondrial difference 1e-2 from the logit cut,
counted or not; an outlier difference 1e-2 from total counts' cut; a cell with
counts among those that make the top share's cut no number); a planted
difference 5e-7 from the cut passes.

### Tried and reverted

| What | Why it went |
| --- | --- |
| A missing value taken as one of a row's zeros when ranking its largest values | It gave a share above 100 % on a row with a missing value |
| Refusing `n_top_genes` null for the ranking flavours | The options' grid made it a refused recipe |
| `hvg-select` reading its own output to write the positions | No unit reads an output; one unit writes both from a local selection |
| Gene selection's finished moments as an output later phases read | On handed-over buffers only the first member holds an output; they are state |
| Tiling PCA's dense passes | The same bits and no faster at 2,000 genes |
| Keeping each entry's value between PCA's two by-cells phases | Handed over, the buffer would reach every member after each block, doubling the relay |
| Rounding PCA's loadings from the handoff in `elements` | A handed-over output is a port, read once; the few small outputs are read into the page instead |
| The near-empty droplets as extra barcodes beside 3,000 typed cells | The file is the stated size: 2,980 typed and 20 near-empty |
| scanpy's untied Wilcoxon for the PBMC's populations | It listed platelets, which the app's tie-corrected test ranks below markers its cluster alone expresses; measured on the app's own clusters |

### Known limits and open items

- The finish of QC metrics is one unit; its cost grows with the cells.
- `percent_top` above the gene count is computed (100 %) where scanpy raises,
  with no note.
- seurat_v3's trend is not drawn in its diagnostic (the record holds no fit).
- **On the seeded matrix no cell lies near a float32 cut**, so the "within
  1e-6" branch of QC flags' float32 bar is held by a planted copy only; the bar
  is checked by every regeneration of the reference.
- Pearson's `H` and `A` are `n × l` each (270 MB each at Suo's size), declared
  before the distinct totals are known.
- The scores of a `zero_center: false` PCA are `X·V`; their variances are those
  of the scores (ddof 0), not ordered.
- `compute-validation-pca` takes about 70–85 s in one thread; it runs in the full
  contract suite, not in the core set.
- The synthetic model is easy for clustering (ARI 1.0): it does not grade a near
  miss, which is what the PBMC is for; its density is far above a real 10x
  file's.
- The PBMC walk runs where a datasets checkout is (locally and at the gate);
  the hosted CI runs the synthetic walk.
- **The kept-data catalog counts a kept directory's blobs, not its manifest
  nor its page checks** (`data/anndata/transcode/space.js`), so a store held in
  its manifest (a MatrixMarket folder's map) is counted as 0 bytes, and room
  made, the Stored dialog and the room estimate under-count it
  ({doc}`23_decisions_partial_reading`, Known limits). The long day's two
  kept-data cases are red on their counted-against-disk check until it is
  fixed, and pass every other check in every engine.
- The PBMC's licence could not be read from 10x's page at download (HTTP 429);
  the citation is 10x's standard attribution, the licence the owner's
  confirmation.
- Kept data this made again: {ref}`compute-record-store`, Known limits.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The methods' words | `app/compute/methods/qc-metrics.js`, `qc-flags.js`, `highly-variable-genes.js`, `pca.js`, `shared.js` | `compute-methods-contract`, `compute-registry-contract` |
| Their numbers | `app/compute/kernels/qc-metrics.js`, `qc-flags.js`, `highly-variable-genes.js`, `pca.js`, `counts.js`; `numerics/programs/qc-pass.js`, `qc-flags.js`, `hvg-pass.js`, `hvg-select.js`, `pca-krylov.js` | `compute-validation-qc-metrics`, `compute-validation-qc-flags`, `compute-validation-highly-variable-genes`, `compute-validation-pca`, `numerics-prepare`, `numerics-programs` |
| The counts and the totals | `app/utils/field-roles.js` (`countsMatrix`, `sampleField`), `data/library-sizes.js` (`totalsSourceOf`, `factorsOf`) | `field-roles`, `expression-transform` |
| Gene families | `app/analysis/shared/gene-sets.js` (`GENE_FAMILIES`, `QC_FAMILY_KEYS`, `countGeneFamilies`) | `compute-validation-qc-metrics` |
| References | `scripts/compute-references.lock`, `generate-counts-fixtures.py`, `generate-prepare-fixtures.py`, `generate-pca-reference.py`, `generate-pbmc-reference.py` | each generator's `--check` |
| Workflow 1 | `tests/fixtures/compute/`, `tests/browser/fixtures/compute-counts*.h5ad` | browser `compute-workflow-counts.spec`; `compute-tutorial-contract` (the tutorial's numbers against the reference) |
| Gene selection's flavours | `numerics/programs/hvg-flavors.js` (`HVG_FLAVORS`, `flavorOf`), `app/compute/candidates.js` (`matrixRead`), `app/compute/methods/shared.js` (`formReadsCounts`, `ruledOutWithoutCounts`, `nonFiniteSentence`) | `compute-methods-contract` (the flavours of the table offered, ruled out, shown, recorded, written and ranked by), `compute-validation-highly-variable-genes` |
| Scale and a long day of Prepare | | browser `compute-scale.spec` (alone), `compute-long-day.spec` |

(compute-record-no-embedding)=
## Opening a file with no embedding

### What it does now

A file whose `obsm` holds nothing Cellucid can draw (a 10x Cell Ranger `.h5` on
its own, a Loom file, a MatrixMarket folder with no projection, a Seurat object
with no reduction, a SingleCellExperiment or SummarizedExperiment with no
`reducedDim`, an AnnData or MuData with an empty `obsm`) opens like any other:
its cells, fields, genes and matrices, an empty view that points to Compute,
and every part of the app that needs no positions. Python's `prepare()` and
R's `cellucid_prepare()` write such a dataset, and `cellucid serve`,
`serve_anndata`, `show_anndata`, `cellucid_view()` and `cellucid_serve()` serve
it.

- **No refusal is left.** The reader's refusal of an opening "to be drawn", the
  10x `.h5` and Loom views', the R object and MatrixMarket transcoders' (the
  latter from a table's first lines, before its lists were read), the remote
  host's refusal of a 10x `.h5` and the adapter's "nothing to plot" are gone,
  with their sentences, the `drawn` option and the early table probe. The two
  Python refusals of a served Loom or `.h5` without an embedding are gone too.
- **The identity's embeddings record keeps its shape**: with no embedding it is
  exactly `{items: {}, defaults: {}, default_dimension: null}`
  (`data/data-source.js` `validateIdentityEmbeddings`); anything between is
  refused as before. The dimension manager registers no layout for it,
  `getDefaultDimension()` is null, `setViewLayout('live', null)` is allowed (a
  kept view always shows a layout).
- **The data mapping may enable nothing.** `enabled: []` with every default null
  is valid; an enabled embedding with no default is refused `no_default`; a
  default with nothing enabled `default_not_enabled`. `mappingReport(mapping)`
  lists the facts of a valid mapping a person or an agent is told; one today,
  `'no_embedding'`, which nothing refuses on. The shared conformance fixture is
  version 10, and Python (`data_mapping.py`, `mapping_report`) and R
  (`R/data-mapping.R`, `.data_mapping_report`) run every case of it.
  `mapping.set` is version 2 (an empty `embeddings.enabled` allowed).
- **Advice is a function of what was opened**, computed once by the reader
  worker with the opening: `views/refusal.js` `embeddingHintOf({format,
  fromLink, matrixPath})` (10x `.h5`: the `outs/` folder beside it, or download
  it first from a link; an `outs/` folder without projections: run with
  `--nosecondary`; a Cell Ranger MatrixMarket matrix: its `outs/` folder; a Loom
  file: where Loom keeps one; anything else: null). `adapter.noEmbeddingNotes()`
  answers `{hint, detail}`, the detail listing what the file's `obsm` holds
  (`noEmbeddingDetail`: "obsm holds: X_df (table), spatial (2 × 2, not
  representable as float32 at cell 1)."). Both are null for a file that stores
  an embedding whose mapping was emptied.
- **The scene without positions** (`rendering/viewer.js`). The live cells are
  published with `positions`, `layoutKey` and `dimensionLevel` null together or
  none of them. One gate, `liveShowsLayout()`, decides whether the renderer holds
  the live cells. Without a layout the renderer, its spatial trees, its levels of
  detail and its GPU stores hold no point; colors, transparency, the cell
  priority and the highlight are validated against the viewer's `pointCount` and
  kept in the viewer; picking answers null; the frame loop draws the background
  only (it still resolves the presented layout, so what stands over the plot
  follows the sidebar). `updatePositions(positions, dimension, layoutKey)` from no
  layout is the first layout, loading the renderer with the kept arrays and the
  dimension's default framing; `clearPositions()` goes back.
- **The state.** `initScene({positions, pointCount}, obs)` takes the cell count;
  `getViewDimensionLevel` is null exactly when a view shows no layout (only the
  live view can); `clearViewRepresentation('live')` retires every kept view and
  takes the live view to no layout; both directions emit
  `view:representation-changed`.
- **One rule moves the views**: `mapping-manager.js` `planRepresentationMoves`.
  A view with no layout moves to the opening the next mapping names; when a
  view's layout leaves and the next mapping names no default, the live view goes
  to no layout and every kept view is retired (carried out last, after the
  groups have committed). Every change of the embeddings goes through
  `applyDataMapping`, so this one rule covers Compute's landing of a first
  embedding, a notebook's `embedding.push`, an agent's `mapping.set`, the panel,
  a restore of the mapping, and Remove or Undo of the only embedding (which
  returns to the empty view).
- **The empty view** (`app/ui/modules/empty-view.js`, its words in
  `app/compute/no-embedding.js`): one line, "No embedding yet · Compute one (i)",
  centred in the viewer's presented area, shown exactly while a dataset is open
  and the live view has no layout; the canvas is named "View 1: no embedding
  yet". Compute one opens Neighbors and embeddings at UMAP with the keyboard on
  Run, its line naming the chain and the time; it runs nothing. The (i) carries
  the hint and the detail.
- **One availability rule for what needs positions**
  (`app/dataset/positions-availability.js`). Positions are missing for one of two
  reasons, and each has its own words and its own way on: no cells at all (no
  dataset is open: "Open a dataset to keep views.", refused as "No dataset is
  open. Open one in Session › Open data to keep a view.") or cells that no view
  places (a dataset with no embedding shown: "No view shows an embedding yet:
  compute one in Analysis › Compute › Neighbors and embeddings to keep
  views."). `positionsOf({cells, layout})` decides the state, in that order
  (without cells there is nothing to compute an embedding of);
  `positionsUnavailableReason(positions, purpose)` gives a control's title and
  `positionsRefusal(positions, purpose)` an action's refusal, always with
  `code: 'unavailable'`. The coordinator decides the state once
  (`ui-coordinator.js` `publishPositions`, from the runtime's cells, told at each
  runtime publication, and the live view's layout, told at each dataset
  publication and each change of the live layout) and tells every part that
  needs it through one method, `setPositions`: Keep view, figure export, the
  Select mode switches (Select mode is left when the positions go), the camera
  path (Save position off, a playing path stopped) and the empty view (shown
  exactly in the "no embedding" state). The parts that act on request read the
  same rule with their own facts: `camera.reset`, the dimension keys and
  `view.embedding.default`/`cycle`, the edges toggle, `view.picture`,
  `camera.framing` and `vector_field.summary`. Select mode with no dataset is
  off with "Open a dataset to select cells on the plot.", as every other control
  that needs positions is, rather than a switch that turns on and does nothing;
  the highlight tools and their gestures' notices are unchanged. The empty view's
  words are said once, by `empty-view.js` from `no-embedding.js`; the tips'
  table keys the empty view's tip by `NO_EMBEDDING_TIP` and its body names the
  place by `EMBEDDING_PLACE`, which `noEmbeddingTo` uses. The spatial subsample
  method keeps its own reason ("needs an embedding to thin"): it depends on the
  embeddings the data mapping enables, not on the live view.
- **The reads.** `dataset.summary` gains `mapping_notes`; the views domain
  records `embedding: null` for a live view with no layout; the viewer
  protocol's `ready` carries `dimensions: null` (a value widened, the document's
  schema unchanged), which Python (`jupyter/_wire.py`) and R
  (`R/viewer-protocol.R`) accept.
- **A session on the names basis.** When the data mapping enables no embedding
  the file stores (the empty view, or only computed embeddings), the dataset
  fingerprint's cell order is `{embedding: null, dimension: null, digest}`, the
  digest taken over the open cells' obs names as stored
  (`data/cell-order-digest.js`): each cell's four little-endian words are its
  original position, `nameHash`, 0 and 0, under the embedding digest's two
  seeds; `nameHash` is MurmurHash3 x86_32 of the name's UTF-8 bytes under seed 0.
  The reader worker computes it (`reader/names.js` `readCellOrderNameDigest`),
  reading the names in steps of 262,144 rows, folding as they arrive and keeping
  only the digest for the opening's cells. The route is the adapter's
  `obs_names` beside `obsm/{i}/{cols}`. A names mismatch has its own refusal ("the
  cell names differ … listed in a different order, or they were renamed").
  Python and R compute the same digest (vectorised by byte length in numpy; by
  16-bit halves in R) and check it when they apply a session.
- **The packages write it.** `embeddings` is optional in `prepare()` and
  `cellucid_prepare()`; such a store is written with an empty `obsm` and the
  writer says once "Written with no embedding: Cellucid opens it with nothing
  drawn and computes one on request." The cells come from the first component
  that names them (the embeddings, `obs`, the expression matrix, then the object
  given), and every later one must agree, a refusal naming both by what they
  are ("obs has 40 rows, but embedding 'X_umap' has 41."). `latent_key` and
  `embedding_defaults` are refused when there is no embedding.
- **The catalog's attribution keys**: a `datasets.json` entry may carry
  `citation: {text, url?}` and `license`; they attribute a file that states no
  citation of its own (a raw 10x `.h5`), shown as the provider citation in one
  line; a file's own citation wins. A catalog entry's `name` names a file that
  names itself nowhere (before, the file name was shown). The PBMC sample's
  starting view is the empty view on the names basis.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-16 | A file with no embedding opens everywhere, to an empty view that points to Compute; the data mapping reports `no_embedding` instead of refusing, in the web app, Python, R and the shared fixture (owner) | Compute makes the embedding; a count matrix is where workflow 1 starts | A refusal with advice to compute an embedding elsewhere |
| 2026-11-17 | One rule, no format exception: every input with no embedding opens through its own view or transcoder | A 10x matrix file's refusal "because its files never hold one" was a special case of the same fact | Format-keyed refusals |
| 2026-11-17 | The hint is a function of the opening (format, link, matrix path), computed once by the reader worker | A converted store reopened from this browser's storage opens without its converter; the opening's record is the same on every visit (measured), so the sentence is too, and the views stay free of advice | Advice in each view |
| 2026-11-17 | The MatrixMarket map is built as for any folder | The early refusal read only the tables' first lines; now the lists and tables are read whole and, of a matrix larger than them, only its size line (GEO GSE158055's 8.2 GB matrix is still never read at opening) | An early table probe |
| 2026-11-17 | The hint and the detail are not in the identity | The identity describes the dataset; they are advice | New identity keys |
| 2026-11-17 | The renderer holds no point without a layout, rather than the cells at made-up positions | A file with no embedding has nothing to draw; holding the per-cell arrays in the viewer and giving them at the first layout keeps one renderer path (the first layout is `loadData`) | Zeros or random positions |
| 2026-11-17 | The gate is the live layout key | The viewer already published `layoutKey: null` for the scene with no dataset; no second flag | A `hasPositions` flag |
| 2026-11-17 | Panels follow a coordinator publication; reads that act on a named view ask the viewer | As cell presence is published; each control keeps a `layoutShown` | Each panel watching the viewer |
| 2026-11-17 | No step is refused by the view moves; emptying a file that stores an embedding is allowed | The data-mapping panel no longer says "Turn at least one embedding on"; "Make one embedding a default" only when some embedding is on | A mapping that must enable one |
| 2026-11-17 | A computed latent is not drawn as the first view; Compute's landing enables an embedding only | PCA's `X_pca` is a candidate in Data mapping; a stored `X_pca` is drawn by the best guess at opening, so the two differ, and the tip says so | Drawing two columns of PCA |
| 2026-11-17 | The names basis only when no stored embedding is enabled; names as stored, never made unique | Every existing session keeps its bytes, and a dataset that stores an embedding keeps the stronger check; a digest must be what Python and R compute from the file as read | A names digest always; unique names |
| 2026-11-17 | A computed embedding never becomes the basis | A session that carries only its recipe has nothing to digest when it opens | Digesting a computed embedding |
| 2026-11-17 | One routing word for the names basis, not a second method | One path for both bases from the session to the worker | A second digest call |
| 2026-11-17 | No viewer-protocol schema change for `dimensions: null` | No key changed; a reader that refuses null fails on the document's example, which moved the packages | A schema bump |
| 2026-11-17 | One order for the cell count in both writers (embeddings, obs, expression, data), and a refusal names the component | Two writers that must refuse the same inputs take one order; "the embeddings have" was wrong for a modality's obs and meaningless once embeddings are optional | Python's and R's own orders |
| 2026-11-17 | The licence goes in the citation line | CC BY asks for attribution and licence where the data is shown, and every place that shows the dataset shows its citation | A new identity key |
| 2026-11-18 | One availability rule decides every control and action that needs positions: no cells → open a dataset; cells but no layout → compute an embedding; otherwise available. No exception is keyed to one control | The first build published only the live layout, and each part combined it with cell presence itself: two did (Keep view, figure export) and the others did not, so with no dataset open Select mode, `camera.reset`, the dimension keys and the camera path told the person to compute an embedding, which cannot be done without a dataset. No part holds the two facts now, and a new part takes its words from the rule | Select mode usable over an empty plot as before Compute (an exception keyed to one control, and a switch that does nothing) |
| 2026-11-21 | What every part says while no view shows an embedding is Compute's (`app/compute/no-embedding.js`), and whether what needs positions can act is the dataset's (`app/dataset/positions-availability.js`): both left `app/ui/` | The words name the method Compute offers (`layoutOfferOf` over `METHODS`), and the agents' reads, the actions and the data layer read them as the controls do, so from `ui/` they made every one of those import the interface; nothing below the interface imports it now ({doc}`35_decisions_interface`) | Both under `app/ui/` |

### Measurements that justify it

**Opening** (the reader's open as the worker runs it; median of 7; load 148, so
the bytes are the measure): h5ad 20,000 × 2,000 sparse 1,198,728 bytes with no
embedding against 1,293,952 with `X_umap`; Loom 49,594 against 54,458; a Seurat
`.rds` 11,180 against 16,186; a Cell Ranger 3 MatrixMarket folder 6,636 against
14,219. No opening with no embedding reads more than the same input with one,
and each reads exactly what its refusal had already read.

**The scene** (Suo opened whole, shown on `X_umap_3d`, then its mapping emptied,
then given back; Chromium, load 7.2–7.8): renderer points 561,947 → 0; GPU bytes
11.27 MB → 4 B; frames drawn in 2 s at rest 3 → 0 (122 animation frames, the
longest 18 ms). Emptying the mapping 11.1 ms; the first layout 21.4 ms
synchronous and 27.4 ms to the first frame; a dimension switch 7.2 ms.

**The names digest** (Suo's 561,947 obs names, 35 bytes each, in memory; load
4.8): JavaScript 47 ms, Python 170 ms, R 1,970 ms; the three agree on Suo and on
eight names with every tail length, an empty and a non-ASCII name. Through the
reader on Suo's folder (load 33): every cell 316 ms, a uniform subsample of
100,000 cells 149 ms, a second ask 0.07 ms (kept); the PBMC's 11,769 names 7–8
ms (207 KB read).

**The packages' writers** (`prepare()` / `cellucid_prepare()` to a Zarr folder,
median of three): the PBMC (no embedding) 5.66 s and 31,242,496 bytes in Python,
7.73 s and 31,121,805 bytes in R (load 15–17), where both refused it before;
Pancreas's store is byte for byte the size it was.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Summing the names in the page | The page holds no name of a file read in parts; the worker reads them by blocks |
| Asking the obs index through `readObsNames({rows})` a block | A range that is the whole index is read and kept whole by that method, which the digest must not do |
| Positioning the empty view from frames while nothing was drawn | The frame loop returned before it resolved the presented layout; it now resolves it in that branch too (the selection bar over the no-dataset scene had the same defect) |
| A row check inside each of `resolve_obs` and `resolve_expression` | Every count checked twice, and the first refusal depended on the order the components were resolved; one `cells_of` over all of them |
| A wait for the viewer's point count in the catalog check | It is the open cell count in the empty view too; the check reads `hasLayout` |

### Known limits and open items

- A data-mapping transaction that fails after the kept views were retired for a
  move to no layout cannot put them back; only a defect in clearing can fail
  there, and Undo brings them back from its `views` value.
- The names basis cannot tell two exports with the same names in the same order
  but other values apart; it applies only where there is no stored embedding.
  A names digest reads every open cell's name once per save, check or publish,
  never on autosave.
- `noEmbeddingNotes()`'s detail lists the file's `obsm` as opened; a computed
  latent mounted later is not in it.
- The figure's "fit the frame to the cells" keeps its own refusal when no cell
  is drawn, which also covers cells hidden by a filter.
- Kept data this made again: {ref}`compute-record-store`, Known limits.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| Opening, the hint, the detail | `data/anndata/views/refusal.js`, `data/anndata-reader-worker.js`, `data/base-anndata-adapter.js`, `data/data-mapping.js`, `data/data-source.js`, `data/dimension-manager.js` | `data-mapping-conformance` (fixture version 10), `anndata-corpus-conformance`, browser `layout-view-formats.spec` |
| The scene and the moves | `rendering/viewer.js`, `rendering/viewer/viewer-contracts.js`, `app/state/managers/mapping-manager.js`, `app/ui/core/ui-coordinator.js` | browser `empty-dataset-state.spec`, `layout-view-formats.spec` |
| The empty view | `app/ui/modules/empty-view.js`, `app/compute/no-embedding.js` | browser `layout-view-formats.spec` |
| What needs positions | `app/dataset/positions-availability.js` (`positionsOf`, `positionsUnavailableReason`, `positionsRefusal`), `app/ui/core/ui-coordinator.js` (`publishPositions`, `setPositions`) | `positions-availability-contract` (the rule over every combination of its facts, its words never mixed, each mounted part told each state in turn: a new part is one row of its table), each refusing read's and action's contract in both states; browser `empty-dataset-state.spec` (with no dataset) and `layout-view-formats.spec` (with no embedding), one list of every control and action that needs positions (`tests/browser/helpers/positions.mjs`) |
| The names basis | `data/cell-order-digest.js`, `data/anndata/reader/names.js`; cellucid-python `anndata_session/_apply.py`; cellucid-r `R/session-apply.R` | `session-cell-order-digest-contract`, cellucid-python `test_session_cell_order_fingerprint_contract.py`, cellucid-r `test-sessions.R` |
| The packages | cellucid-python `prepare_data/_inputs.py`, `data_mapping.py`, `jupyter/_wire.py`, `session.py`; cellucid-r `R/inputs.R`, `R/data-mapping.R`, `R/viewer-protocol.R` | cellucid-python `test_prepare_anndata_contract.py`, `test_data_mapping_conformance.py`, `test_viewer_channel_contract.py`; cellucid-r core run |

(compute-record-prepare-ui)=
## The Prepare row, the median target, diagnostics and the agents

### What it does now

#### The median target of the expression values

The Expression values setting (Session › Data mapping › Expression values)
has a third part, the **target**: the total normalizing scales each cell to,
`{rule: 'fixed', sum: 10000, cells: null}` (the default, scanpy's usual
`target_sum=1e4`) or `{rule: 'median', sum, cells}`, the median of the cells'
totals taken once when the person (or an agent, through
`expression.transform.set` version 3, `{target: 'median'}`) chooses it, and
frozen as that number with the count of cells it was taken over. The
`expression` domain's value is `{normalize, log1p, target}`.

- **Where the median is taken** (`app/state/managers/expression-values.js`
  `_medianSource`), the first that applies: the obs field of totals the
  transform reads, over **every cell of the file** through the reader's
  `fillObsValues` with no scope (on a subsample it is still the file's median);
  else a computed QC metrics `total_counts` of the mapped matrix over more cells
  than the transform's totals reach; else the transform's own totals over the
  open cells (the one pass the shown values use, priced and asked for as heavy
  work). The values are the finite totals above 0; with none, the choice is
  refused ("No cell has a total count above 0").
- **Frozen.** A growing opening, genes read for more cells, a cell-order change
  and a modality switch keep the number. A restore, a history move, Undo and
  Redo put the saved number back onto any subsample. Only choosing "To the
  median" again takes it anew (Retake, shown when a median taken now would be
  over more cells). A replay re-dispatches `{target: 'median'}`, so another
  dataset gets its own median. The choice is held while Normalize is off.
- **Keys and words.** `transformKey` is `normalized@<sum>` /
  `normalized-log1p@<sum>` at any total other than 10,000; the fixed keys are
  unchanged, and a median of exactly 10,000 shares them. Every cache keyed by
  the key tells two targets apart. `transformWords` → "Normalized to the median
  (2,471.5) · log1p". A method's scanpy line writes the frozen number
  (`sc.pp.normalize_total(adata, target_sum=2471.5)`): scanpy's own
  `target_sum=None` takes the median of the cells it is handed, which differs by
  layout.
- **Library sizes.** One function, `DataState.libraryTotalCandidates()`, gives the
  obs fields that may hold a matrix's totals (continuous, the file's, neither a
  person's own nor a computed column); the state's source line, the data layer's
  run sizes and stored totals, and Compute's resolve call it. A median of a
  computed total is a frozen number, not a library size.
- **Compute reads the target part only**: the `expression` domain gives a
  `compute.*` step the part `{part: 'target'}` (`value.target.sum`), and the
  resolver records the domain as read only when a plan's values normalise. Turning
  normalize or log1p on or off leaves a Prepare result up to date; another
  target makes it out of date.
- **The packages** read and check the target (fixed exactly 10,000 with no
  cells; a median above 0 over a whole number of cells from 1) and record it in
  the apply's provenance; the history model gains `ExpressionTarget` (version 3).
- **In the history's text.** `expression.transform.set` answers the value it
  set (`state/domains/expression.js` `transformOutcome`: `normalize`, `log1p`,
  `target`, and for a median `target_sum` and `target_cells`, with `shown`), and
  its label is said from that outcome by the function the domain's history line
  uses (`transformLineWords`): "Expression values: normalized to the median
  (2,471.5, of 40,000 cells) · log1p"; a median chosen while the values are not
  normalized is said too, and the fixed target as "normalized to 10,000".
  Python's and R's methods text read the label, so all three name the number.
- **The total's source** is the output a method declares as each cell's total
  of the matrix read (`cellTotals`, `computedTotalsOf`), not a method's name: a
  result of a method the registry does not list declares none.

#### The Prepare row and its form

- **Every option kind has a control** (`app/analysis/ui/components/render-options-form.js`).
  The kinds whose value names what the data holds (`latent`, `graph`,
  `expression`, `labeling`, `genes`, `result`) are one control: a native select,
  first choice Automatic in the words of what Automatic reads now ("Automatic:
  layers['counts']", "Automatic: computes one"), then what the data offers. Which
  context call lists the choices is the table `DATA_CHOICES` (`arrayChoices`,
  `matrixChoices`, `labelingChoices`, `genesChoices`, `resultChoices`); a context
  without the call throws, naming it. A value the data no longer offers is listed
  as held, "(missing)", and the select marked invalid. A choice the data rules out
  stays visible and disabled with its reason (a select's option label, a
  segment's or chip's title), and a held one is refused by Run with
  `"<label>: <reason>"`. A select's `auto` choice says what it resolves to now
  (`resolvedChoice`, from the last price: "Automatic: Binomial deviance"). A gene
  family's chip shows its count on the matrix read (`familyCounts`). A form read
  again keeps a select's options and a chip row's buttons when the choices are
  the same, so the keyboard stays where it was.
- **One list for the form and the run.** What each select offers and what
  Automatic reads are the lists the resolver resolves an input by, in
  `app/compute/candidates.js` (`matrixCandidates`, `labelingCandidates`,
  `geneColumnCandidates`, `resultCandidates`, …), so a form
  cannot say "Automatic: X" while a run reads Y.
- **The status line** keeps one line of words of known length: a limit first,
  else the chain (one step named, "Needs PCA"; two or more counted, "Needs 2
  steps first"; one made again counted, "Updates 1 step first"; where Automatic
  passed over a stored latent space, "Needs PCA or a latent space"), a download
  ("Reads 1.4 GB", only when the passes fetch over the network), the cells; then
  the time in its largest unit, left off where it is not known
  ({ref}`compute-record-rows`). Its (i) adds the rows Reads (the
  matrix, its modality, "(counts)" or "as stored (not counts)"), Values,
  Normalized to, Genes, Passes over the matrix, Held while it runs, Read from the
  file and Kept by this browser. The price answers what these need (`fetchBytes`,
  `resolved`, `genes`; `compute.price` adds `passes`, `matrix_reads`,
  `kept_bytes`, `keeps_bytes`, `resident_bytes`, `reads`).
- **Normalized to** is a segmented control above a method's options while its
  values normalise (the last price's recipe holds `target_sum`): the session's
  Expression values target, dispatching the same action as Data mapping's seat
  and following `expression:changed`.

#### Diagnostics

A method declares its diagnostics as plots (`{id, title, plot, reads, axes,
when}`). A diagnostic reads what it declares and nothing else: `diagnosticOf`
hands its builder reads that refuse, by name, any element, input, gene axis or
summary key the declaration does not name (`reads`; `reads.ranked: true` for the
selection and the statistics the recipe ranks genes by, `method.ranked(params)`);
which element is the record, the flags or the grouping follows from its
structure and its input's kind, never a role's spelling. A diagnostic drawn as
points declares its `axes` (`x`, `y`, a `color`, the axes on a `log` scale; `x:
null` is the genes by the rank of `y`), each an element it reads, and
`defineMethod` refuses a plot of points without them. A diagnostic's medians and
median absolute deviations are selected on an analysis worker
(`COMPUTE_ORDER_STATISTICS`, the same order statistics `numerics/order-stats.js`
takes), and a column is handed to its histogram or scatter as it was read
(missing cells NaN). Its CSV is the app's one CSV rule (`csv-export.js`
`toCSVCell`: a number that is not finite is a blank cell). A scatter plot with
the point layer hands Plotly no point: its trace holds the range of each axis
(two points, which Plotly's autorange takes as every point, the markers being of
one size, found on the page's thread in one pass over the typed values,
`scatterExtent`), the color values with their range and the names; the layer is
handed the values (`_cellucidPoints: {x, y}`) and its raster worker lays every
marker out at Plotly's pixel, colors it as Plotly's color scale would
(`point-layout.js` `plotlyScaleColor`) and indexes the markers by cells of 16 px
for the hover (`hoverIndex`); Plotly's scatter hover asks the layer for the
nearest marker (`cellucidClosest`, the vendored bundle's one new patch), found as
Plotly's own loop would. The volcano draws its genes the same way, so the scatter
layer has one path. A diagnostic's preview is as wide as the panel at every
sidebar width, and an expanded view offers a pane only while it holds
something (`app/analysis/ui/components/modal.js` `offerPanes`): with no option
the Export row stands above the plot, which takes the view's width, and a footer
with nothing to show is not shown. Generic Compute code reads a method's
declaration, never its name: PCA's variance marks the columns every result
computed from its components reads, and Compute one offers the first method
that writes a layout, in its family's row (`no-embedding.js` `layoutOfferOf`).
`app/compute/diagnostics.js` `diagnosticOf(result, diagnostic, reads)` answers a
drawing of an existing plot type (`histogram`, `scatterplot`, `barplot`, through
their page data and options), a table, the picks above the preview (metric,
group) and notes, or null with nothing read when the result is not made. A
method's diagnostic with no builder is named by the contract test. They are
drawn by the one plot panel the analyses use (`app/analysis/ui/components/plot-panel.js`,
{doc}`37_decisions_analysis`): a preview in the Computed list's details, Expand
with the numbers beside the plot and notes under it, PNG and SVG at 1200 × 800,
CSV `<result>_<diagnostic>.csv`. The plot types gained what the diagnostics draw:
reference lines on the histogram and scatter plot, the scatter's point layer
(every point drawn as one image), point names, a continuous colour and curves,
and the bar plot's given bars, second-axis line and markers. A result's inputs
are read at its scope through `fillObsValues` (as the reader presents them now);
gene names by the mapped gene-names column. `compute.result` answers the same
tables (at most `top` rows each, with how many there are in all), so the CSV and
the agent read one implementation; `rankedGenes` is the one order of a
selection's genes. A diagnostic's arrays are counted in the working set while
its details are open (`compute diagnostic <id>`) and let go when they close,
when the list redraws and when the row unmounts.

The Computed list's details hold, in order: Before relying on it (the
diagnostics), Numbers (a list of numbers reads "50 values" and opens a table),
Written as, Computed from, In scanpy, Where it differs. A result not made says
"Not made yet" with Make where its plot would be. A result with more than one
show-action has one "Use ▾" menu ("Use as latent space", "Use as highly variable
genes", …), so the line holds three buttons. Open details stay open across a
move.

#### The agents

- **Four tools**, `compute_qc_metrics`, `compute_qc_flags`,
  `compute_highly_variable_genes` and `compute_pca`, made from the registry like
  wave 0's; `compute_result` reads them back (the numbers, the diagnostics'
  tables, a selection's genes in rank order, with `component: k` the top genes of
  PCA's k-th component by absolute loading).
- **The data guard.** Under "Agents see names and summaries only", a number that
  is one cell's own value is left out: QC metrics' medians (`median_total`,
  `median_genes`, in the outcome and in `compute_result`) and the columns
  `median`, `mad`, `lower` and `upper` of QC's tables (the table-column rule,
  which `compute.result` now applies to its tables as `analysis.result` does). A
  Compute step's outcome names the obs fields its groupings read, an Automatic
  one as it resolved (`labelings`), and the guard's shaped-groups rule reads them
  once the run has ended: a grouping left to Automatic that resolves to a field an
  agent made by naming cells is refused as a named one is.
- **One-cell numbers, declared.** A summary entry that is one cell's own value
  says so (`cellValue: true`: QC metrics' two medians, neighbors' 1st percentile
  recall); the guard's rules (`data-guard.js` `SINGLE_CELL_STATISTICS`) read
  that declaration, never the key's spelling (a table's columns are still
  classified by name). A rule may also null a value at a path when it holds
  (`paths: [{at, when}]`): the median target in `dataset.summary`, in a transform
  step's outcome, and in a computation's `resolved.target_sum`
  (`define-method.js` `medianTargetSum`: a sum other than 10,000 is a median).
- **Words said for their reader.** A step's label is said once, for a person,
  when it is recorded, and every history text is built from it; the median target
  belongs in that text and must not reach an agent under the switch. What an
  agent under the switch is told is said again at read time from what the guard
  lets out, never stored a second way: `data-guard.js` `stepAsSent(definition,
  step)` (the outcome without what is withheld, the label said again by the
  action's own `describe`), and `history/describe.js` `trackerAsSent(tracker,
  catalog)`, from which every history read for such a reader is built
  (`history.get`, `.step`, `.stale` and the stale reasons that quote a step, also
  in `compute.list` and `compute.result`, `.search`, `.methods`, the report as
  text, and the reports of the moves that replay; `history.diff` and
  `history.verify` ask each domain's owner for its lines `withheld`). The words
  that hold a median target outside a step take `withheld` too
  (`data/expression-transform.js` `describeValues`, `transformKeyWords`,
  `transformFormula`; `analysis/shared/result-provenance.js`
  `describeProvenance`, `staleReasons`). The dispatcher's meta carries
  `summariesOnly`, set only by the tool call; the actions that say words for
  their reader are listed once (`SAID_FOR_THE_READER`), and one that ran while
  the switch was turned on is not sent. A name the history makes from a label (an
  agent's branch "Claude: …", "Without …") is made from the label as sent.
- **The instructions** name the Prepare methods and say once that a dataset may
  open with no embedding: nothing is drawn until `compute_umap` makes one,
  computing gene selection, PCA and neighbors first when the file has no latent
  space.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-16 | "To the median" is a choice beside "To 10,000"; the default stays 10,000 (owner) | Best Practices and scanpy both use the median; existing results keep their values by default | The median as the default |
| 2026-11-16 | The median is a number frozen when chosen and recorded with its cell count; zero-total cells excluded; taken over the cells whose totals are known when chosen | A target that moved with the open cells would change every normalised value whenever a subsample grew; a restore onto another subsample keeps the saved number | A median recomputed on each change |
| 2026-11-17 | The median is taken in the action's handler, not by `prepares` | A definition with `prepares` must declare reads, and its step would go out of date whenever the cells or the mapping changed: the opposite of a frozen number. The heavier work of the same action already runs in its handler under its `heavy` | A prepared value |
| 2026-11-17 | A computed total is recognised by its method and output name (`qc-metrics`, `total_counts`; since 2026-11-19 by the output a method declares, `cellTotals`, below) | No structure or registry field says "the cells' totals"; one for one reader would be a second vocabulary | A registry flag |
| 2026-11-17 | The fixed target's key stays `normalized` / `normalized-log1p`, and a median of exactly 10,000 shares it | The key names the values, and those values are the same | A key with the rule in it |
| 2026-11-17 | One control for the six data kinds, one context call a kind | The six differ only in which list they read; one shared call would draw a matrix option with graphs in it until the row learned the kind | One control a kind; one `arrayChoices` |
| 2026-11-17 | Disabled with its reason, not hidden; a ruled-out value held is not rewritten | A flavour that vanished leaves the person wondering where it went; the state a history step or a session holds is put back as it was | Hiding choices |
| 2026-11-17 | The lists live in `candidates.js`, which the resolver calls | The form's context is synchronous and called on every refresh, the resolver asynchronous; pure lists serve both | The form asking the resolver |
| 2026-11-17 | `resolvedChoice` from the price | The kernel's `resolve` is the only rule of what `auto` is, and the price runs it already | A second rule in the form |
| 2026-11-17 | The line's download fact is the passes' fetch, not `downloadBytes` | `downloadBytes` also counts arrays a run is handed from the dataset, which a local file never fetches | "Reads 34 KB" on a local file |
| 2026-11-17 | Normalized to is laid out as the form's segmented options (label and (i) on a line, the control under it) | Beside its label it was cut off and wrapped at 280 px | A one-line seat |
| 2026-11-17 | The thresholds table's columns are `group, metric, cells, median, mad, lower, upper`; the mitochondrial logit is in the table, not drawn; seurat_v3's diagnostic has no trend | A per-metric flag count or a drawn logit would compute the program's comparison a second time (exporting it would move every kept QC flags result); the record keeps no fit | A second implementation of the rule |
| 2026-11-17 | A long table is drawn in chunks of 250 rows | Every gene is listed; the page is not held | A truncated table |
| 2026-11-17 | Table columns are classified for the data guard by name, at run time; the contract fails a summary read whose result holds a table with no column rule | A diagnostic's columns depend on the flavour and the data, so no schema names them | A declaration a column |
| 2026-11-17 | A count is not named like a statistic (QC flags' `no_deviation`, not `mad_zero`) | The name rule would have withheld a count as one cell's value | Exceptions to the name rule |
| 2026-11-17 | Options whose words no call depends on carry them in the packages' help (`x-doc`), not in the tool (PCA's `n_comps`, gene selection's `flavor`) | The tools measured 18,816 characters against a projection of about 17,700; the run caps the components and the recipe records the flavour | Words a call never needs, sent every turn |
| 2026-11-17 | The tools' ceiling is the measured 18,633 characters | Raised on purpose, by what this wave measured | A ceiling with slack |
| 2026-11-18 | A one-cell number is withheld from every text an agent reads under the switch by saying the text again at read time from the guarded summary (`stepAsSent`, `trackerAsSent`), not by storing a second, guarded label | The methods text Python and R write is the recorded label, and the methods must say the number every value was scaled to; every read already takes a tracker, so one view covers them all and a read added later is covered by building it from the view; the guard can null whole words, never a number inside a sentence | Labels without the number; a label function threaded through every read |
| 2026-11-18 | A summary's one-cell numbers are declared (`cellValue`), and a path rule nulls the median target | The guard read the key's spelling; a median target lives at paths no key name says | Rules by key name |
| 2026-11-19 | A diagnostic reads what it declares and nothing else; a plot of points declares its `axes` | The builders read literal roles and kept their own table of each gene plot's axes (`GENE_PLOTS`), and drifted from the declarations: seurat_v3 and Pearson residuals read `highly_variable_rank`, batched recipes `nbatches`, none declared; PCA's elbow is a summary number its declaration did not name. A declaration that falls behind its builder now fails at once, and the contract draws every diagnostic for every recipe of the grid and every flavour from reads that answer only what is declared | The roles listed again beside each builder; axes guessed from the order of `reads` |
| 2026-11-19 | A scatter with the point layer hands Plotly no point, and the layer lays out, colors and indexes every marker on its raster worker | Drawing QC metrics' Total counts against genes at Suo's 561,947 cells held the page's thread 466 to 589 ms in one task: Plotly's calc made a record a point and colored each, and the layer took each point's pixel and a string key a point on this thread | Plotly's calc in a worker; a sample of the points; the scatter's calc patched to skip its records (more of the bundle patched, the hover still needing records) |
| 2026-11-19 | The ranges are found on the page's thread in one pass over the typed values | 3.9 ms at 561,947 points and 13 ms at 2,000,000 (Node, load 4): within a frame, where a worker's round trip would copy the arrays once more before Plotly lays its axes out | A worker request before the draw |
| 2026-11-19 | A diagnostic's medians and MADs are selected on an analysis worker; columns handed as read | The distributions table selected two medians a column on the page's thread (55 to 65 ms at Suo), and every builder copied each column twice or more | Selection on the page in slices |
| 2026-11-19 | A diagnostic's CSV is the app's one CSV rule | `tableCsv` restated the quoting and wrote `NaN` and `Infinity` | Its own rule |
| 2026-11-19 | Generic Compute code reads a method's declaration, never its name (`cellTotals`, the obsm input from a result, the first method that writes a layout) | `CELL_TOTALS = {method: 'qc-metrics'}`, `other.method === 'neighbors'` and `EMBEDDING_METHOD = 'umap'` would each leave out a second method that sums totals, reads the components or writes a layout | Names kept with a test that lists them |
| 2026-11-19 | A diagnostic's preview is as wide as the panel at every sidebar width; the bar plot's line axis keeps its room with Plotly's `automargin`, its title and ticks in the theme's tokens | At 280 px the preview was drawn 260 px wide in about 215 px and scrolled, PCA's cumulative axis off the side | A least width kept with a scroll |

### Measurements that justify it

**The median** (Suo, Node, load 72): `fillObsValues('total_counts')` over every
cell into a shared float64 target 36.3 ms (worst 41.9); the median of those
totals 6.8 ms. Suo's stored `total_counts` median is 136 over 561,947 cells.

**The price a Prepare form asks on every change** (Chromium, Suo served from
this machine, first ask then 30 more; load 8.8–9.0): QC metrics first 357 ms,
then a median of 8.3 ms (90th percentile 12.3 ms, one of 30 at 630 ms); QC flags
7.7 ms; gene selection 7.1 ms; PCA with gene selection first 14.0 ms. The first
price of an opening waits for the matrix's facts (84 ms, then held), the keys the
file stores (272 ms, once an opening) and the computed store's first filing of
the opening (632 ms).

**The first diagnostic's open** (QC metrics' 561,947-value histogram at 260 ×
180): Plotly's load 230 ms, the diagnostic read and built 63 ms, drawn 57 ms;
again with Plotly loaded 49 + 13 ms. `compute.result` with its tables 61 ms. The
plot panel added no measurable time to the analyses (every difference within the
spread of five runs); a scatter of 562,000 points drawn as one image costs 632
ms (890 with a continuous colour), what the density path took to draw a 500-point
sample.

**A diagnostic of every cell** (2026-11-19, Chromium; QC metrics' scatter
`counts-genes-mt` at 561,947 cells drawn by the scatter plot type with the
point layer in a 900 × 600 host): before, one long task each draw (545, 531,
466 ms; frames blocking 497, 484, 419 ms) and 931 to 985 ms to the image (load
2.6 to 2.9); after, warm, no long task and 489 to 619 ms to the image (load 4
to 8.2); the first draw of that size in a page one task of 67 ms (the new code's
first compilation). Opening a QC metrics result's details at Suo, choosing
another metric, then Total counts against genes, with QC flags landing beside
the open details (`compute-never-blocking.spec`, alone, on the GPU): no task
over 50 ms. The scatter step had one task of 62 to 78 ms, which was the page's
`:has()` selectors restyling about 146 elements for each label Plotly measured
({doc}`35_decisions_interface`); after, the step's longest task 36 to 39 ms. The
plotting library's first plot of a page evaluates the vendored bundle once
(about 50 ms in one task) whatever it draws.

**The agents' tools** (counts of the generated list; no timing):

| Tool | Projected | Measured | After two options' words moved |
| --- | --- | --- | --- |
| `compute_qc_metrics` | about 1,450 | 1,556 | 1,556 |
| `compute_qc_flags` | about 1,500 | 1,711 | 1,711 |
| `compute_highly_variable_genes` | about 1,950 | 2,193 | 2,119 |
| `compute_pca` | about 1,650 | 1,925 | 1,816 |
| `compute_price` | +66 | 1,342 | 1,342 |
| `compute_result` | +95 | 952 | 952 |
| Compute's tools | about 17,700 | 18,816 | 18,633 |
| The whole list | about 228,800 | 230,450 | 230,267 |

Compute's tools went from 11,327 characters at the end of wave 0 to 18,633, 8.80
% over the other 189 tools (an agent's request carries about 7,300 characters,
roughly 1,800 tokens, more). The tools are larger than projected mostly because
each carries the shared `cells` schema (about 370 characters) and the generated
description says every key a method writes. The instructions grew by 358
characters on each surface.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Taking the median through `prepares` | Its step would go out of date (Decisions) |
| A key with the rule in it (`normalized@median:2471.5`) | Two rules giving one total give the same values |
| Reusing `arrayChoices` for the new kinds | A row that did not offer a kind drew another kind's arrays silently |
| The reason of a disabled select choice in a second line beside the select | The option's label carries it to the eye and to a screen reader |
| Classifying a method's summary numbers by a declaration | The tables cannot be declared, so a second rule would stand beside the name rule |
| Shortening the words of data-chosen options to reach 18,000 | They say what null reads, which a call depends on |

### Known limits and open items

- The first price of an opening waits for the computed store's first filing
  (about 0.6 s on Suo); the fix is the store's (file it when the reader opens the
  dataset, or answer `record` from the catalog before the folder is held).
- A chip of a gene family no gene matches is counted 0 but not disabled: QC
  metrics' `qc_vars` choices declare no `unusable`.
- While a ruled-out flag is held, turning another flag on is refused; the status
  line says why, and the person turns the ruled-out flag off first.
- The table-column rule is by name: a future diagnostic whose column is one
  cell's value must be named as one (`min`, `max`, `median`, `mad`, `lower`,
  `upper`, a quantile).
- Journal entries' labels ("Deleted step 9 "…"") are recorded from the
  person's label; they reach no agent's result (a move answers with the entry's
  id).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The target | `data/expression-transform.js`, `app/state/managers/expression-values.js`, `app/state/domains/expression.js`, `app/actions/definitions/mapping.js` | `expression-transform`, browser `expression-values.spec` |
| The form's controls | `app/analysis/ui/components/render-options-form.js`, `option-schema.js` | `analysis-options-schema-contract`, browser `compute-option-kinds.spec` |
| The row, the lists, the line | `app/compute/ui/family-row.js`, `app/compute/candidates.js`, `app/compute/price.js` | `compute-run-contract`, browser `compute-rows.spec` |
| Diagnostics | `app/compute/diagnostics.js` (`diagnosticOf`, `DIAGNOSTIC_BUILDERS`, `rankedGenes`), `app/compute/ui/computed-list.js`, `app/analysis/ui/components/plot-panel.js`, `app/analysis/ui/components/modal.js` (`offerPanes`), `app/analysis/plots/point-layer.js`, `point-layout.js` (`scatterExtent`, `plotlyScaleColor`, `hoverIndex`), `point-raster-worker.js` | `compute-diagnostics-contract` (every diagnostic of every recipe and flavour from reads that answer only what is declared), `plot-panel-contract`, `plot-types-contract` (each plot type with no drawing option against the figures `main`'s plot types drew, `tests/fixtures/plot-figures.json`), `plotly-point-layer-contract`, browser `compute-rows.spec`, `compute-never-blocking.spec` (opening, a metric and a landing beside the open details hold no task over 50 ms at Suo) |
| The agents | `app/agent/bridge/data-guard.js` (`SINGLE_CELL_STATISTICS`, `stepAsSent`, `SAID_FOR_THE_READER`), `app/history/describe.js` (`trackerAsSent`), `app/agent/bridge/mcp-tools.js`, `app/agent/instructions.js` | `compute-tools-budget`, `agent-data-guard` (every history read, the search, the diff, the methods text, the report and a replay's report send none of the withheld numbers under the switch and hold them with it off), browser `expression-values.spec` (a median target read through the tool call), `compute-rows.spec` |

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
