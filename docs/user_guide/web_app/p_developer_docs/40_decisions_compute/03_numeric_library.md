# Decision record: Compute, the numeric library and the kernels

## At a glance

- **What it is.** `numerics/` is the app's own numeric code: pure functions over typed arrays, importable from any
  worker and from Node. That covers the elementary functions (`det-math.js`, ported from FreeBSD's msun, with `sin`
  and `cos`), the linear algebra, the special functions, order statistics, the FFT and the convolution on a grid,
  the space tree and its Barnes-Hut sums, and the programs that kernels are written as. The embedding methods'
  references were measured before their code.
- **Where it lives.** `numerics/det-math.js`, `numerics/linalg/`, `numerics/special.js`, `numerics/fft.js`,
  `numerics/space-tree.js`, `numerics/programs/` (`index.js` loads every program); the reference generators in
  `scripts/`. The engine that runs a program is {doc}`05_engine_and_worker_gang`.
- **What binds it.** The same recipe gives the same values in every engine and on any number of cores
  (2026-11-11). CPU only, on every core; no WebGPU (2026-11-11). The kernels use their own elementary functions
  (2026-11-15), and the app's statistics use det-math too (2026-11-17).
- **Numbers now.** det-math's functions agree with msun on 8,000,000 inputs a function (0 differ), with a worst
  error of 0.75 units in the last place. `log1p` costs 21.6 / 41.3 / 18.0 ns a call in Chromium / Firefox / WebKit,
  against 12.5 / 18.8 / 9.9 for `Math`'s.
- **Related.** The neighbor search's programs: {doc}`04_neighbor_search`.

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
  included) and `powerOfTwo` (2^k exactly for every integer k);
  `tablePow`, a table-driven power to float32 accuracy for a hot loop;
  `log1pFloat32`, `log1p` rounded to a float32, to the bit: the logarithm by
  `tablePow`'s table with a proven bound on its error, and `log1p` itself where
  a border of rounding lies within the bound (every logged count takes it:
  `expression-values.js`, `pass/values.js`, PCA); and
  `expOfNonPositive`, `exp`'s bits for an argument at or below 0 at close to
  `Math.exp`'s cost (any other argument is answered by `exp` itself), for a hot
  loop such as the density plot's Gaussian kernel. det-math's `exp` costs about
  three times `Math.exp` in a loop because it reads the high word of a double it
  has just written; `expOfNonPositive` compares `x` with the doubles whose high
  words `exp` tests, takes the power of two from `TWO_POW`, and folds `exp`'s
  one-step reduction into the general one ({doc}`../37_decisions_analysis` has the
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
  `trigammaInverse`. They have one copy: every caller imports `special.js`, limma's
  among them (`numerics/linear-models/`,
  {ref}`compute-record-quality-graph-tools`).
- **Order statistics** once, for the kernels and the analyses
  (`order-stats.js`): the median selected in place (`medianInPlace`, Hoare's
  selection; the even case as numpy and R average) or, of values that lie with
  the workers that made them, counted there (`programs/walk-median.js`: a call
  settles seven more bits of the two middle values), the median absolute
  deviation unscaled (`madOf`, scipy's `median_abs_deviation`) and scaled
  (`scaledMadOf`, each deviation divided by `Φ⁻¹(3/4)` before the median, as
  statsmodels does), numpy's linear quantile and percentile (`quantileLinear`,
  `percentileLinear`: R's type 7 with numpy's `_lerp`), and the order of keys
  from largest to smallest with NaN last and ties to the smaller position
  (`rankDescending`). The analyses' order statistics (signature scores,
  limma's `fitFDist` and spline knots, TMM's quartiles, pseudobulk's prior
  variance) read them; limma's `rMedian` and `rQuantile7` are gone.
- **The numbers' order** (`numeric-order.js`: the analyses' ranks, quantiles
  and sorted copies) sorts the 32-bit keys of float32 values through the app's
  one radix sort of 32-bit keys (`utils/radix-order.js`, which orders the
  cells' integer keys too) and the 64-bit keys of other values by its own
  `radixSort64` ({doc}`../37_decisions_analysis`, the analyses' orders).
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
- **The graph's weights** (`programs/neighbor-weights.js`, kernel `umap`):
  UMAP's fuzzy simplicial set from the neighbor lists, exactly symmetric with
  ascending columns (`obsp['connectivities']`), and the lists as scanpy's
  matrix of distances (`obsp['distances']`: a row holds the cell's neighbors
  nearest first, distances not squared). The program's other kernels
  (Palantir's adaptive kernel, plain distances) are
  {ref}`compute-record-trajectory-numerics`'s.
- **The UMAP layout** (`programs/umap-layout.js`) in 2 or 3 dimensions: a
  start it is handed (by default the latent space's first principal
  components about their mean, as many as the cells spread along,
  `programs/latent-start.js`, {ref}`compute-record-embeddings`; a spectral or a PAGA start,
  {ref}`compute-record-trajectory-numerics`), each dimension stretched to
  [0, 10], then epochs. An epoch reads every position from the snapshot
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
  gene's sums over every slot (`geneSums`), `distinct` each slot's next place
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

**State a unit owns.** One rule of that guide a program meets first where no
memory is shared. A state buffer declared `owned: { by, row }` is cut into a
part a unit, and each worker holds only its own units' parts of it. So:

- only a call that owns the buffer (`owns`) writes it, each unit its own part;
  any other write is refused (`owned-write-not-owning`), by the guard in one
  thread and by a gang on handed-over buffers;
- a unit indexes it at `i − c.from[name]`, which is 0 where the buffer is whole
  (one thread, shared memory, the first worker of a step that gathers it);
- a buffer is declared owned only in the shapes where its owning calls alone
  write it. The matrix passes are the example: by genes, a cell's totals are
  owned by its row unit and gathered at the end; by cells, the grains write
  them, so the same buffers are plain state and nothing is gathered
  (`programs/matrix-totals.js`, `qc-pass.js`, `gene-score.js`,
  `highly-expressed.js`).

{ref}`compute-record-engine` has how the engine lays it out and what it holds.

#### limma, TMM and log-CPM in `numerics/linear-models/`

**limma, TMM and log-CPM have one implementation, in `numerics/linear-models/`.**

limma's `lmFit` of one coefficient or several, `duplicateCorrelation` and `eBayes(trend = TRUE)` (with `fitFDist` and its natural
spline of `Amean`), edgeR's TMM factors and `cpm(log = TRUE, prior.count = 2)`, and limma-trend on counts in the two
steps every caller takes (`limma-trend.js`: `tmmLogCpm`, TMM then log-CPM; `limmaTrend`, `lmFit` then `eBayes`) live in
the numeric library, once. Pseudobulk differential expression (on the page) fits with them; condition enrichment's
test, edgeR's quasi-likelihood test (below), takes TMM and `fitFDist` from the same modules. They work in
arrays the caller hands, so a kernel can call them (a unit makes nothing: the engine's rule 9), with limma's and
edgeR's arithmetic in their order:

- **One flat work** of `limmaWorkLength(genes, samples, columns)` values (as `symmetricEigen` takes
  `symmetricEigenWorkLength`): its front (where a median is selected and a covariate sorted, since `order-stats.js`
  reads from index 0), the fit's three numbers (`dfPrior`, `dfPooled`, `splineDf`), a row of `genes` values for each
  per-gene answer (`coefficient`, `stdevUnscaled`, `sigma`, `dfResidual`, `Amean`, `t`, `pValue`, `dfTotal`, `s2Post`,
  `s2Prior`), then scratch that `lmFit` and `eBayes` take in turn. TMM takes `tmmWorkLength(rows, samples)` and two
  Uint32 arrays for its ranks' order (below); log-CPM two values a sample; limma-trend's two steps one work of the
  largest (`limmaTrendWorkLength`). A work for more rows, samples or columns serves fewer, and nothing in it is read
  before it is written.
- **The factorizations.** The `Map` cache became two QR slots in the work: genes observed on every sample share one
  factorization; a gene missing samples is factorized in a second slot, kept while the next gene misses the same
  samples. A factorization is a function of the observed rows only, so this is the same bits as the cache (and as a
  fit of the gene alone, which the contract file checks gene by gene).
- **The QR.** R's `dqrdc2` rule moved an aliased column's storage to the end; it now moves its position in a pivot,
  the columns staying where they lie (column-major by original index). The same reflections in the same order.
- **The B-splines.** `splines::splineDesign`'s Cox–de Boor recursion, memoised by a `Map` of string keys, became a
  table built an order at a time: each entry the expression the recursion takes for it, so the same values.
- **The ranks TMM trims by.** `numeric-order.js` `ascendingOrderInto(values, valuesAt, count, order, keys)`: the
  radix order `ascendingOrder` gives, in arrays the caller hands (each value's 64-bit key sorted a word at a time by
  the app's one radix sort of 32-bit keys, `utils/radix-order.js` `sortRangeCarried`: the low words, then the high
  words carried in their order). A comparison sort in place (`order-stats.js` `orderByKey`) made TMM twice as slow
  at condition enrichment's size (below). Then `ranksWithTies(values, order, from, count, ranks, ranksAt)`: the
  block walk from an ascending order, average ranks
  `(i + j + 1) / 2`, the tie term in the order the values first occur. Past 2^53, where the order of the additions
  decides the rounding, the walk marks each block's first position in `ranks` (its first place, negated) and sums
  again in position order, so it makes nothing. The analyses' `math-utils.js` `computeRanksWithTies` keeps its
  tabulated path (few distinct values: ranks from counts, the analyses' `DistinctValueIndex`) and takes this walk for
  its sorted path, so there is one walk.
- **log-CPM row by row.** Each sample's prior and its library's logarithm are made once into two values a sample
  of work, and the matrix walked row by row (a sample at a time strode the matrix and took twice as long at 56,000
  rows).
- **`eBayes` is limma-trend's.** No caller asks for the flat prior; it is taken where the covariate has fewer than
  two distinct values, as limma takes it.
- **Refusals are codes.** What a fit refuses of its data (no residual degrees of freedom, no finite residual
  standard deviation, no variance to estimate the prior from, the prior's degrees of freedom not a number, every
  interior knot of the trend on one boundary; a count that is not a count, a library not above 0) is a
  `KernelRefusal` (`LIMMA_REFUSALS`, `TMM_REFUSALS`) with its facts. A kernel's code is its method's fingerprint, and
  the words "genes" and "samples" are pseudobulk's, not condition enrichment's; pseudobulk words each code as it
  always has.

**Two steps, one between them.** Pseudobulk leaves a unit short of measured cells out of a gene's fit and fits only
the genes some cell of the compared samples expresses: between `tmmLogCpm` (on every gene) and `limmaTrend` (on the
genes fit), in one work allocated for the run. A single composed entry (`limmaTrendOfCounts`, as the design had it)
would have had no caller but condition enrichment's program, which no longer fits limma-trend, and pseudobulk could
not call it; the two steps are what pseudobulk runs. Where pseudobulk fits every gene on every sample, the
two give its numbers to the bit (the contract file holds it).

#### The correctly rounded logarithm

`det-math.js` holds the app's elementary functions as msun writes them: the same bits in every engine, each within one
unit in the last place. A statistic held to a reference's last bit needs more where the reference's platform rounds its
logarithm correctly and the statistic cancels: the labeling agreement's mutual information. `logRounded` is the double
nearest the true logarithm, for every double, from the module's own arithmetic (never `Math.log`). `log` and every
caller of it are unchanged: every kernel program's and every Compute method's examples give the same bytes before and
after (247 program runs and 60 method runs, each output's SHA-256 and the summary compared).

- *Two steps (Ziv's).* With `x = 2^k·m`, `√2/2 ≤ m < √2` (as `log` cuts it), the logarithm is
  `k·ln 2 + 2·atanh((m − 1)/(m + 1))`. The first step estimates it in double-double arithmetic: the quotient corrected by
  its remainder, the series `2s + 2s·z·Σ zⁿ/(2n + 3)` (z = s², |s| ≤ 0.1716) to 22 terms, the first nine in
  double-doubles and the rest in doubles, ln 2 as a double-double. Its error is under 2⁻¹⁰² of the logarithm (the
  series' truncation under 2⁻¹⁰⁵, each double-double product within a few units of 2⁻¹⁰⁶, ln 2 within 2⁻¹⁰⁸ times
  k); measured, under 2⁻¹⁰³·⁵ on 241,101 values (below). Where the estimate widened by 2⁻⁹⁶ of itself (the bound with a
  margin of 2⁶) rounds to one double, that is the answer.
- *Elsewhere*, within about 2⁻⁴³ of a unit of a point halfway between two doubles, the answer is one of the two doubles
  the widened estimate rounds to, and the logarithm is computed in whole numbers (BigInt fixed point, 256 fraction bits,
  doubled until decided): ln 2 as 2·atanh(1/3) and log m as 2·atanh of the exact quotient, each series' truncations
  bounding the integer within `(|k| + 1)·bits` units; the side of the halfway point is known once the integer is
  farther from it than that. It always ends: the logarithm of a double other than 1 is irrational, never a halfway
  point. The doubles nearest 1 (`1 + j·2⁻⁵²` for small j) are such cases by construction (`f − f²/2` lands on a halfway
  point and only `f³/3` decides), as are the published hard cases.
- *Why not a table.* A table-driven reduction (glibc's, CORE-MATH's) would need two double-double steps instead of nine
  and 128 double-double constants; at the few thousand logarithms a statistic takes, the plain series costs well under a
  millisecond, and its constants are made at load from exact remainders, with nothing typed in.
- *Validation* (`tests/numerics-det-math.test.mjs`, against `tests/helpers/exact-functions.mjs`, the logarithm in
  1,200-bit integers, the nearest double decided exactly): 9,400 values (doubles over the whole range, a quarter
  subnormal; counts to 3 million and their products; the 800 doubles around 1; every power of two and the double below
  it; the arguments of `log`'s msun vectors) and the 128 inputs of CORE-MATH's list of hard cases for `log`
  (`src/binary64/log/log.wc`) whose logarithm lies nearest a halfway point (each within 2⁻⁵⁷ of a unit of it, the
  hardest 2⁻⁶²; `tests/fixtures/numerics/log-hard-cases.json`). `log` is not the nearest on 22 of the 9,400, and the
  estimate alone (no second step) would be wrong on 56 of the 128. Offline, on all 134,939 of CORE-MATH's hard cases
  and 106,162 more draws: the nearest double on every one; the second step taken on 65,718 of the hard cases and 247 of
  the draws (every one of those within 1e-13 of 1); the integer step alone, handed each value's two neighbouring pairs, the
  nearest on 6,000 of 6,000.
- *Cost* (Node, this machine, load 24–26): `log` 17–20 ns, `logRounded` 330–340 ns on whole numbers to 3 million;
  the second step 3 µs near 1. The labeling agreement takes `2·(table entries above 0) + (categories of both) + 3`
  logarithms, at most 2,296 at Suo's 69 × 16. The whole program at Suo's shape (561,947 cells, 69 categories against
  16, every entry above 0), in one thread, load 10–17: 6.0 ms median before, 6.5 ms with `logRounded`. Its prior rates
  stand (the score phase's share moves by half a millisecond; a first run's own rates replace them). A hot loop over
  cells takes `log`.
- *Fingerprints.* `det-math.js` is in the closures of the kept kinds of converted stores (`store`) and of gene indexes and of 14 Compute methods'
  kinds, so adding `logRounded` there moves those code fingerprints once (what browsers kept of them is made again);
  every value they make is unchanged.

#### A NaN in an output

Every NaN of a float output is the quiet NaN (`0x7ff8000000000000`, as float32 `0x7fc00000`) in every engine,
whatever made it and whatever bits it had. A NaN's bits otherwise depend on the engine. The NaN of 0 / 0, 0 · ∞,
∞ − ∞ or the square root of a negative takes its sign from the processor: negative on x86 (`0xfff8000000000000`,
as float32 `0xffc00000`), positive on arm64. A file can hold any NaN: numpy on x86 writes the negative one for
0 / 0, and R's NA is a NaN with a payload (1954). An engine stores a NaN it reads or makes into a typed array as it
is or as the quiet NaN, by how far it has compiled the code: Chromium keeps a NaN's bits, Firefox stores the quiet
NaN at every tier, WebKit the quiet NaN at first and the bits once it optimizes. V8 and JavaScriptCore store an
invalid operation's NaN as made, SpiderMonkey as the quiet NaN until its optimizing compiler takes the loop
(Measurements). A result is held by its bytes (the determinism witness hashes each output; a kept store's digests
are sums of its pages, {ref}`compute-record-store`), so a NaN's bits are part of the result, and the comparison
sees them.

- *At the hand-out.* The gang's first member copies each piece of an output it hands out, and of an output stream
  it hands on, and makes each NaN of the copy the quiet NaN (`engine/handoff.js` `outputPiece`, `quietNaNs`; a loop
  of one element type each, the NaN a module's constant). `runInline` does the same to what it returns. The
  quieting runs in that member's worker, a piece at a time while the receiver takes the pieces before, never on the
  page; the run's own memory is not touched. Its cost is in Measurements. A program writes no NaN of its own:
  qc-pass's shares of a cell with no count are 0 / 0, a gene's mean of no cell is a sum over 0 cells, and a kernel
  copies a NaN it reads as it is.
- *Where a value is read.* No reader makes a NaN quiet. A pass over every decoded float array, or a test in a loop
  that already reads each value, would cost every dataset, most of which hold no NaN (Measurements); the hand-out
  pays only for what a computation makes.
- *det-math.* `pow`'s `(x − x) / (x − x)` and the `x − x` of `sin` and `cos` at an infinity answer the quiet NaN, as
  the logarithms already did: the page's statistics call det-math outside the engine.
- *The constant.* A module that writes the NaN in a hot function holds it in a constant of its own
  (`const QUIET_NAN = NaN`). In V8 a function that reads the global `NaN`, even on a path it never takes, ran slower:
  `sin` by 12 % in Node, a loop of shares that never took the branch 3.7 times in Chromium; with a module's constant
  each ran as fast as without the read. A constant imported from another module was as slow as the global, so each
  module has its own.
- *graph-eigen.* A segment of one vertex with no edge and no weight of its own has strength 0, and its trivial vector
  is `0 · 1/√0`, 0 · ∞: a NaN. `graph-order` puts such a vertex in no segment (a graph of weights has no weight of 0,
  `graph-input`), so no run makes that segment; one example of the program did. The example leaves that vertex out of
  every segment, as `graph-order` does, and the examples' maker refuses a component of one vertex with nothing.
- *Held by tests.* `compareProgram` (`tests/helpers/compare-program.mjs`, `assertQuietNaNs`) holds every NaN of every
  output of each program's examples to the quiet NaN, `compute-kernel-examples` every NaN of each method kernel's
  elements (made on the page, where the literal is written), and `numerics-det-math` each NaN det-math answers. The
  examples of `latent-columns` and `rows-gather` copy NaNs of every sign and payload (the negative NaN, R's NA,
  another payload, a signalling NaN of either sign), so the determinism specs compare their bytes in the three
  engines: on the engine before the hand-out, Chromium's differ from Firefox's (Measurements).

#### The perplexity search, one home; the local inverse Simpson index

**The perplexity's search, one home; the local inverse Simpson index (`lisi`).**

**The search, split out.** t-SNE's affinities searched each cell's Gaussian precision inline in
`neighbor-weights.js`. The local inverse Simpson index (LISI) needs the same search with another cost and another
stop, so it moved into `numerics/perplexity.js`: `perplexityPrecision(values, first, end, squared, target, search,
found)` answers a row's `β` and leaves the sum of its weights, the nearest cost, the entropy, the evaluations and the
side a missed target ended on in a `found` of five float64 values the caller hands (a unit makes nothing). The cost
is the value or its square (`squared`): t-SNE weighs `exp(−β d²)`, harmony's LISI `exp(−β d)`; handing the squaring
search `√d` would weigh the plain distance alike, so one search serves both, the cost its argument (held by a test on
values whose squares float32 holds exactly: the two searches find the same bits). How it steps is a row of
`PERPLEXITY_SEARCHES`, each a reference's own:

- `openTSNE`: 200 evaluations at most, 1e-8, Newton's step inside the bisection's bracket (t-SNE, unchanged; its
  recipe records `perplexity_steps` and `perplexity_tolerance` from this row).
- `harmony`: scib's `compute_simpson` (MIT, read): from 1, doubled or halved until bracketed, then bisected, to
  1e-5 or 51 evaluations (the first and 50 more), no Newton step. Taking Newton's step here would land on another `β`
  within the tolerance and part from harmony's numbers by up to what the tolerance allows; scib's own steps keep the
  same `β`, evaluation for evaluation (the test counts them).

The heap sort that puts a row in ascending column order (`sortByColumn`) moved with it: both callers read a row that
way before searching it, so a cell's weights are those of its neighbours however the row is stored. Its sift is now
a function of the module; it was a closure made each time a row was sorted.

The exponent is taken past the nearest cost, `exp(−β (c − c₀))`, for both: the entropy is the same function of `β`
(the shift divides out), so the search steps as scib's does, and the nearest weighs 1 where `exp(−β c)` would
underflow to a sum of 0 (scib then answers an entropy of 0, and its −1, by underflow alone). The weights use
`det-math.js`'s `expOfNonPositive` (the arguments are never above 0): the same bits as `exp`. The search's last
evaluation's sum is the sum the weights are divided by, so t-SNE no longer computes it a second time.

**t-SNE's bytes did not move.** Every example of `neighbor-graph-weights` (in one thread and on gangs of three over
both transports), the embedding references' graphs (Pancreas and the planted set) at eight perplexities from 0.5 to
200, and the hand cases of `numerics-graph`: 57 runs, each output's SHA-256 and the summary the same before and after
At Suo (561,947 cells, its 90 nearest in scanvi, 50.6 M entries) P's bytes are the same and
the affinities take 3.45–3.53 s before (median 3.47 s) and 2.82–2.93 s after (median 2.91 s) on 10 workers sharing
memory, alone, load 6.5–10.6: the sum no longer computed twice and `expOfNonPositive` in place of `exp`.

**The LISI** (`numerics/programs/lisi.js`). For each cell, its neighbours' weights `p_j = exp(−β d_j) / Σ exp(−β d_k)`
by harmony's search at `log(perplexity)`; for each labeling, a category's mass `Σ p_j` over its neighbours, the
Simpson index `Σ mass²` over the categories (ascending), and LISI its inverse, float32. The batch field and the
labels share one search (iLISI and cLISI: the search is the cost, each labeling one more pass over the weights).
Inputs: a graph of distances as t-SNE's affinities read one (`neighborsIndptr`, `neighborsIndices`,
`neighborsDistances`: rows in any order, the entries before the last row pointer), `batch` and `labels` (codes, a
cell each; `labels` empty where the run has none), each an input of its own because the method fills each from a
labeling column of its own. Params `perplexity`, `batchClasses`, `labelClasses` (null for none). Outputs `batchLisi`
and `labelLisi`. (A first form took any number of labelings in one labeling-major input; the reader fills a
column into an input whole, and the engine's contract holds an input of several values a cell to rows of a cell, so
two named inputs it is.)

- *scib's marks.* A cell whose weights have an entropy of exactly 0 (all of it on one neighbour: a row of one) gets
  −1, scib's mark. scib reaches it on a cell of one neighbour only where its rounding makes `log(exp(−βd)) + βd`
  exactly 0; here the entropy of one weight is 0 by construction. A cell with no neighbour, or none of whose weighed
  neighbours is of a category, has none (NaN).
- *A neighbour of no category* weighs in no category, and the masses are renormalised over the neighbours that have
  one (only where some has none), so the index stays between 1 and the count of categories. scib has no missing
  labels and harmonypy refuses a labeling with them; summed over every neighbour, as scib's arithmetic would, a cell
  whose weight lies mostly on such neighbours would get a LISI above the categories' count. Where every neighbour has a
  category the masses are used as they are: scib's arithmetic bit for bit. The program counts the cells valued for
  each labeling (`batchValued`, `labelValued`) and refuses a run of two cells or more in which no cell has an index of
  a labeling that has a category (`lisi-none`): a median of no cell says nothing.
- *Memory.* A row is sorted in the worker's scratch: a row lists each other cell once at most, so scratch of `n`
  columns, distances and weights holds any (16 bytes a cell a worker: 9 MB a worker at Suo), and nothing of the
  size of the graph is made beside the input. A row that lists more than `n − 1` cells is refused (it is no graph of
  distances). Units are 1,024 rows; their writes are the cells' LISI only, so nothing of the sort crosses workers.
- *Validation.* harmonypy 2.1.0's `compute_lisi` (GPL, run as a black box in `palantir-ref`; it refuses missing
  labels) equals scib's arithmetic written out in numpy on the exact 90 nearest cells within 4.4e-15 relative on
  every cell of three sets (a planted set of 1,800 cells, Pancreas's 3,696 in its PCA with a planted batch, its
  clusters and coarse clusters, and 20,000 of Suo's cells in scanvi with sample_ID and cell_type): seven labelings,
  54,688 cell values. The program, handed the same neighbours with their distances in float32 (as every graph of
  distances is), gives scib's arithmetic on those float32 distances rounded to float32, **bit for bit on every cell**
  of the seven labelings. Against harmonypy itself (float64 distances) every cell is within the bar set from
  harmony's own arithmetic: the spread of the LISI over the precisions whose entropy is within scib's 1e-5 of the
  target, at the float64 distances and at their float32 roundings, plus half a float32 step; the largest difference
  is 1.2e-5 relative (Suo, sample_ID), the bars' median 1.3e-15 to 3.5e-5 by labeling. The cells that part from
  harmonypy by more than float32's rounding are those whose search stops a step apart because their float32
  distances move the entropy across the tolerance's edge. In `numerics-graph-references`, the same arithmetic written
  out in the test (scib's code as scib states it) on four planted graphs and seven labelings (one graph's with cells
  of no category among the neighbours); in `numerics-graph`, by hand cases, the order of a row and the labelings
  beside it, and the refusals.
- *At Suo* (scanvi's 90 nearest, perplexity 30, sample_ID's 25 and cell_type's 69, both labelings in one run; Node,
  inputs handed over ports as the page hands them, alone, load 7.0–7.8): 2.01–2.15 s (median 2.07 s) on 10 workers
  sharing memory, 4.16–4.29 s (median 4.22 s) on 4 handed over; 15.6 s on one worker (load 6.5–8.0). Harmony's search takes 20.7 evaluations a cell
  (t-SNE's Newton steps 7.8). Median iLISI 4.077, cLISI 1.026 (the prototype measured before the build: 4.08 and 1.03). Counted memory 0.55
  GiB shared on 10 workers, 1.74 GiB handed over on 4, 0.47 GiB on one: under the memory bars of 3 GiB shared and 5 GiB handed over. The prototype
  took 9 s a labeling on one thread for the Simpson index alone, after a 4 s weights kernel. The prototype's 6.44 GB was the neighbour search at 90 (its arenas), the batch-mixing
  method's to bound (a search in blocks); the LISI's step holds the graph it reads and a few MB a worker.
- *The price.* Before this machine has run it, a run is priced at 20 evaluations a cell (Pancreas 17.4, the planted set
  18.4, Suo's 20,000 19.9, Suo 20.7) plus one pass a labeling and the weights, at rates measured at Suo in Node:
  17.5 ns a count shared, 14.5 handed over.
- *Tried and dropped.* A sorted copy of each row in state the size of the graph (t-SNE's way, which needs it for its
  union): 0.4 GB more at Suo, and on handed-over buffers sent to every member; a row needs it only while its unit
  runs, so scratch of `n` serves. Category masses summed in the order the row meets them: deterministic too, but the
  categories' order is the Simpson sum's natural one and costs a few comparisons a row.

(compute-record-embeddings-groundwork)=
#### The embeddings' groundwork: measured first, the trigonometry and the FFT, the space tree and the references

t-SNE, ForceAtlas2 and the embedding density stand on four pieces built
before them: measurements of each method's prototype, which set the methods'
constants and bars; `sin` and `cos` of the library's own and a fast Fourier
transform with the convolution on a grid (t-SNE's repulsion, the density);
the space tree and its Barnes-Hut sums (ForceAtlas2's repulsion); and the
references the three are validated against. This part records those four.

##### What was measured before the code

Each method was prototyped before it was built: in Node 26 (V8, as Chromium)
on worker threads over shared memory, as a throwaway that is not kept, and the
neighbour search at large k through the product in Chromium. Each prototype
was checked before its numbers were used: its FFT against a direct transform
(5.0·10⁻¹⁴), its ForceAtlas2 step at θ = 0 against every pair (8.0·10⁻¹⁰), its
t-SNE repulsion against the exact gradient (the error falling as the cube of
the box width), its KL by iteration against openTSNE's from the same start (4
to 5 digits). The numbers are in Measurements; what they settled:

- **t-SNE's neighbours cost more than its layout at Suo.** The neighbour step
  at k = 91 (3 × perplexity 30, the cell counted) took 38.0 s against 5.1 s at
  k = 15 and holds 1.6–1.7 GiB counted, with a recall of 0.99998 against a bar
  of 0.95, where the layout's 750 iterations took 33 s. The step is a
  neighbors step of its own, kept and reused when only the layout's options
  change, and the search joins fewer of each list's columns as k grows,
  keeping the recall bar, with k = 15's results unchanged
  ({ref}`compute-record-embeddings`: 20 s at k = 91).
- **t-SNE follows openTSNE.** openTSNE's learning rate is `n / exaggeration`
  in each phase (n/12 for the 250 exaggerated iterations, then n), its
  momentum 0.8 in both phases, each step clipped to norm 5. A prototype with
  exactly that matched openTSNE's KL and kept share from the same affinities
  and start; n/12 kept after the exaggeration would not. Its grid is
  openTSNE's rule (at least 50 boxes, one box a unit of span, 3 interpolation
  points a box, a length of factors 2, 3 and 5), whose gradient error (3.4·10⁻²,
  Z within 4.9·10⁻³) is what openTSNE's results rest on. Its attraction runs in
  a locality order of the cells: 25.0 ms an iteration at Suo against 48.8–55.3
  ms in the stored order.
- **ForceAtlas2's θ is measured on each node's cell side,** and at θ 1.2 it
  costs local structure on Pancreas: the share of the 15 nearest latent
  neighbours kept is 0.2560 at 1.2, 0.2587 at 0.8, 0.2595 at 0.5 and 0.2593 with
  the exact sum. `fa2_modified` at its θ 1.2 keeps 0.2605 to 0.2611, but its
  exact repulsion keeps 0.2592 (the references, below): its higher share at
  θ 1.2 comes from its own approximation, not from a difference in the update
  rule. The bar is therefore `fa2_modified`'s exact-repulsion run less a
  margin from its spread over starts, and the default θ the largest that meets
  it; the docs give both numbers. Its shape settles by 500 iterations (scanpy's)
  while its scale keeps growing, so its diagnostic is the mean step relative to
  the layout's size.
- **The density's grid follows the data.** A grid of one size gives an error
  that grows with the cells (the kernel narrows as n^(−1/(d+4))); a fixed count
  of grid points per kernel width holds it at every size. At 4 points per
  kernel width the largest error was 0.0056 (Pancreas) and 0.0061 (Suo) on the
  [0, 1] scale, rank correlation at least 0.99997; the method takes 5, since 4
  swaps the order of a small crowded group's cells
  ({ref}`compute-record-embeddings`), sums the Gaussian out to 4 widths and
  pads nothing, which changes no value.
- **WebAssembly against JavaScript.** On t-SNE's attraction, one thread in
  V8, WebAssembly was 1.5 to 1.75 times faster and SIMD added nothing (the loop
  gathers a neighbour's position; the kernel's `1/(1 + d²)` is scalar). One
  thread in one engine does not decide the kernel language: the layout is
  built in JavaScript, and the attraction in WebAssembly is measured on 8
  workers in the three engines, end to end, by the rule of the engine
  ({ref}`compute-record-engine`). The neighbour search stays WebAssembly.

##### `sin` and `cos`

`numerics/det-math.js` has FreeBSD msun's `s_sin.c`, `s_cos.c`, `k_sin.c`,
`k_cos.c`, `e_rem_pio2.c` and `k_rem_pio2.c` (release 14.1.0), ported
statement for statement like the library's other functions. An argument up to
about π/4 goes to the kernel polynomials; up to about 2²⁰ · π/2 it is reduced
by π/2 in up to three parts of 33 bits (as many as the cancellation needs);
beyond, by Payne and Hanek's method with the bits of 2/π a double's exponent
reaches (`IPIO2`, the first 66 words of msun's table: a double's reduction
never needs more). Both are right for every double, the same bits in every
engine. msun's kernels are exported too, for an angle already in [−π/4, π/4]
held as a head and a tail (`sinOfReduced`, `cosOfReduced`): the FFT's twiddles
are such angles. No kernel calls `Math.sin` or `Math.cos`
({ref}`compute-record-engine`).

##### The FFT

`numerics/fft.js` is Stockham's self-sorting form, radices 8, 4, 2, 3 and 5,
for every length whose prime factors are 2, 3 and 5: complex (`fft`), a block
of sequences side by side (`fftColumns`), and real (`realFft`,
`realFftInverse`, in FFTW's in-place layout), unnormalised both ways. A
transform reads a table its caller holds (the radices and the twiddles, made
once a length: `fftTableInto`, `realFftTableInto`) and works in a scratch its
caller hands, so a transform makes nothing.

- **The twiddles** are computed one by one, never by a recurrence, from the
  octant: each root `e^(−2πi m/n)` is brought to an angle in [0, π/4] by integer
  arithmetic on `8m` against `n`, so its symmetries (conjugate, negative, a
  quarter turn) hold bit for bit and 1, 0, ±1/2, √2/2 and √3/2 are exact or
  correctly rounded. The angle `(a/n)·π/4` is formed to about 100 bits (the
  quotient's remainder by Dekker's exact product, π/4 as a head and a tail)
  and handed to msun's kernels with its tail: within 0.73 units in the last
  place of the true roots.
- **A block of columns** is transformed with the same expressions, in the same
  order, as one sequence: the column passes of a grid run a block of
  `CONVOLUTION_BLOCK` (16) columns side by side, the inner loop over contiguous
  values, and each column's bits are those of its transform alone, so a gang
  that cuts a grid's columns differently gets the same bytes.
- **The radices**: the power of two of a length takes the fewest passes of 8s
  and 4s (radix 2 only for a single factor 2), then a pass of 3 or 5 a factor.

##### The convolution on a grid

The linear convolution of real fields on a 2D or 3D grid with a kernel even
in each axis and 0 beyond a radius: t-SNE's repulsion (every iteration, 4
fields, the whole kernel) and the embedding density (once a group, 1 field, a
narrow Gaussian). Its passes (`CONVOLUTION_PASSES`): the kernel's rows
mirrored and transformed, its middle axis (3D) and its first axis, keeping the
real part of half the frequencies an axis (an even kernel's spectrum is real
and even); the signal's rows padded and transformed, the middle axis (3D), the
first axis transformed, multiplied by the spectrum and transformed back in one
item, the middle axis back (3D), the rows back over the fields.
`numerics/programs/grid-convolution.js` makes them a program's calls, said
once, which a program that convolves spreads into its own;
`GRID_CONVOLUTION` is the convolution alone, a program whose examples the
comparison runs across gangs, transports and engines.

- **Each item writes one contiguous range after the previous item's.** A
  transpose between the passes is unavoidable; it is done in the reads (each
  item gathers what it reads), never in the writes, so a unit's writes are one
  range on either transport and the handed-over transport sends whole ranges.
  The kernel's spectrum is stored at half its frequencies on each axis but the
  last, mirrored when read.
- **The padded length** is the least even length of factors 2, 3 and 5 at or
  above `m + r` (`convolutionLength`): the circular convolution there is the
  linear one, and the last axis's real transform is of even length. A narrow
  kernel pads by its radius only, not by the grid: the density in 3D at 128
  points an axis and a radius of 12 is a 144³ grid, not 256³ (8.4 times less
  memory).
- **Only what the output needs.** A signal's rows beyond its `m` points are
  zero, so the forward passes transform only the rows that hold points and pad
  each line as it is read; the backward passes keep only the `m` points an
  axis.
- **One geometry a call.** A call's points and radius may change from one call
  to the next (t-SNE's grid follows the embedding's span), up to the largest
  the run's shape was made for; a call's arguments are its geometry, and the
  tables are made again only where the padded lengths changed.
- **No plain 2D or 3D spectrum** is kept beside the passes: a spectrum laid
  out row-major has no caller.

##### The space tree and its Barnes-Hut sums

ForceAtlas2's repulsion pushes every pair of cells apart,
`k_r (deg_i + 1)(deg_j + 1) / d`: n² terms an iteration summed directly. The
space tree sums it in about n log n. It is a quadtree in 2D and an octree in
3D, made again from each iteration's positions, and a cell far enough away
stands in for all its points at their centre of mass (Barnes and Hut 1986).
`numerics/space-tree.js` has the tree and the sum;
`numerics/programs/space-tree.js` has the tree as a program's calls, which a
layout spreads into its own (`SPACE_TREE` is the tree and its sums alone, a
program whose examples the comparison runs).

- **An order of (code, row).** A point's Morton code is its cell 16 halvings
  (2D) or 10 halvings (3D) below the box of the placed points
  (`TREE_LEVELS`), the box a cube at the least corner as wide as the widest
  extent. The codes fill 32 bits, so every engine compares them exactly. Points
  are ordered by code, and equal codes by the smaller row: a total order, so
  the sort has one answer however a gang cuts it.
- **Nodes are runs of the order, found from the codes alone.** A node is the
  run of points that share their codes' first levels; a node with one child is
  that child, so every inner node has at least two children, there are at most
  one fewer inner nodes than leaves, and at most one leaf a point. A leaf holds
  `TREE_LEAF_POINTS` (16) points or fewer, or points that share every level.
- **Where a node lies, so that each unit says what it writes before it runs.**
  The engine moves what a unit declares between workers that share no memory,
  and a pool sized from the data cannot be declared (the prototype's, sized by a
  count one top level short, dropped writes past its end silently and made a
  cycle). The order is cut into 64 ranges: one call counts the nodes that start
  in each range; the next writes them behind one another at the places the
  counts give, which reach every unit as its call's arguments (`nodesOfRange`);
  a node that ends past its range lies in that range's own `levels` slots at
  the front, and those nodes nest, one a level, so one unit sums the front at
  the end (`sumTopNodes`).
- **The room is a node for every two points, and a tree that needs more takes
  larger leaves.** `2 · rows` nodes hold any tree, and trees of cells take a
  tenth of that: 0.19 to 0.25 nodes a point. Handed over, every worker holds the
  nodes, so the room is half a node a point (512 more for small sets; `nodesRoom`).
  The count comes before a node is written: where it is over the room, the nodes
  are counted again with leaves twice as large (`buildTree`). On each level the
  inner nodes lie apart, each of more points than a leaf holds, so larger leaves
  end in a tree that fits, however the points lie (`treeNodesMost`, tested), and
  the work states how many counts that is at most. The nearest a search answers do
  not follow the leaves; a sum over larger leaves is nearer the exact one.
- **A tree that is searched weighs nothing.** Only a tree that is summed over
  (`weighed`) has its points' masses, its nodes' sums and 64-bit points; the
  search reads links, boxes and 32-bit points, the positions' own type.
- **A walk with no stack** (`barnesHutSums`). Each node links to its first
  child and to the node after its subtree; the walk goes down, or past.
- **θ on the cell side, and never for a node that holds the point.** A node
  stands for its points when the side of the least cell they share is under θ
  times the distance to their centre of mass. With the side as the size, a
  point inside a cell can be farther than `side / θ` from the cell's centre of
  mass whenever θ is past `1/√2` (2D) or `1/√3` (3D), so the size rule alone
  would let the point push itself through its own cell: a node that holds the
  point is always opened. Gephi's ForceAtlas2 sizes a region from its centre
  of mass, which at θ 1.2 never accepts a region that holds the point.
- **At one place.** Two points at one place push nothing (no force at distance
  0, as fa2). A leaf whose points are all at one place has side 0: any other
  point may use it whole, exactly, and a point inside it skips it, since every
  term would be 0. Duplicated cells cost one visit each, not a pair each.
- **Sums in one order, relative to the box's corner.** A leaf sums its points
  in order and an inner node its children in order; mass times offset from the
  corner keeps the digits of a layout far from the origin.
- **The sort is counted, moved and sorted in fixed pieces.** The codes are
  counted by their first 10 bits; the rows go to 32 sorting units cut between
  those cells, each unit's share of the rows, and each unit sorts its rows in
  place with `order-stats.js` `orderByKey` (it makes nothing). Each row's place
  in the order is found by 16 ranges of rows, each scanning the order.
- **An integer a call is handed is made an integer at entry.** The plan's
  numbers come from `Float64Array` answers, and an argument list that also
  holds the box's coordinates keeps every element a double: a walk whose root
  and bounds were arguments indexed with doubles. `barnesHutSums` and
  `nodesOfRange` take each such argument as `x | 0` at entry (the engine's
  rule, `numerics/engine/README.md`, "What a unit is handed").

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
| 2026-12-03 | t-SNE takes openTSNE's learning rate, `n / exaggeration` in each phase, and its momentum, 0.8 in both phases | It is what openTSNE runs; a prototype with it matched openTSNE's KL and kept share from the same affinities and start | scanpy's learning rate of 1,000; n/12 throughout; momentum 0.5 then 0.8 |
| 2026-12-03 | t-SNE's grid is openTSNE's rule, 750 iterations, the attraction in a locality order | openTSNE's results rest on that grid's accuracy (gradient error 3.4·10⁻², Z within 4.9·10⁻³); the locality order halves the attraction at Suo | A grid of fixed size; the stored order |
| 2026-12-03 | t-SNE's neighbours are a neighbors step of their own, and the search's trees and rounds scale with k | At Suo the neighbour step at k = 91 took longer than the layout, at a recall far over the bar | A search inside the t-SNE program |
| 2026-12-03 | ForceAtlas2's bar is `fa2_modified`'s exact-repulsion run less a margin from its spread; the default θ the largest that meets it | `fa2_modified`'s θ 1.2 is lifted by its own approximation; its exact repulsion keeps 0.2592, and Cellucid's exact sum 0.2593 | A bar from `fa2_modified` at θ 1.2 |
| 2026-12-03 | ForceAtlas2 runs 500 iterations; its diagnostic is the mean step relative to the layout's size | The shape settles by 500 (0.2–0.35% a 100 iterations) while the scale never does | A raw step size |
| 2026-12-03 | The density's grid is a count of points per kernel width (5; measured here at 4), recorded in the recipe | A grid of one size errs more as the cells grow; points per width hold the error at every size | A grid of one size; a cap |
| 2026-12-03 | The kernels are written in JavaScript; the attraction in WebAssembly is measured on 8 workers in three engines before it is chosen | WebAssembly was faster for one kernel on one thread in one engine, which does not answer the engine's rule; SIMD added nothing | Choosing from one engine's single thread |
| 2026-12-03 | `sin` and `cos` are msun's, with Payne and Hanek's reduction | The FFT's twiddles and any angle in a kernel must have the same bits in every engine; `Math.sin` is within one ulp, not fixed | `Math.sin`, `Math.cos` |
| 2026-12-03 | Twiddles are computed one by one from the octant, at about 100 bits, never by a recurrence | Within 0.73 ulp of the true roots, symmetries exact; a plain double angle gave up to 1.89 | A recurrence; a double angle |
| 2026-12-03 | Stockham, not an in-place digit-reversed Cooley–Tukey | No permutation pass; every pass reads at a stride and writes in order; one code for a sequence and a block of columns. The cost is a second buffer the caller hands | Cooley–Tukey with a digit reversal |
| 2026-12-03 | The convolution's transpose is done in the reads, and each item writes one range after the previous item's | A unit's writes are one range on either transport, and the handed-over transport sends whole ranges | Transposing in the writes |
| 2026-12-03 | A narrow kernel pads by its radius, not by the grid | 144³ instead of 256³ for the 3D density at 128 points and a radius of 12: 8.4 times less memory | Padding to twice the grid |
| 2026-12-03 | The space tree's nodes lie at places counted per range of the order | A unit must declare what it writes before it runs, and a pool written before it is known to fit can overflow (a prototype's did, and cycled) | A pool sized from the data |
| 2026-12-03 | θ is on the cell side, and a node that holds the point never stands for it | Past `1/√2` (2D) or `1/√3` (3D) the size rule alone lets a point push itself through its own cell | θ on the size alone |
| 2026-12-03 | Leaves of at most 16 points | The fastest at every dimension and θ measured (2–5% under 8, 6–11% under 4), half 8's nodes, the same error | Leaves of 4 or 8 |
| 2026-12-03 | An integer handed as a call's argument is made an integer at entry (`\| 0`) | An argument list that holds a coordinate keeps every element a double; the walk indexed with doubles took 692 ms a snapshot on one member, 354 ms with integers | |
| 2026-12-23 | Half a node a point is the room for a space tree's nodes, counted before any is written; one that needs more is counted again with leaves twice as large. A searched tree has no masses and no sums, and its points and boxes are 32-bit | The room was two nodes a point, which any tree fits: 160 bytes a cell in 2D with the boxes, on every worker where no memory is shared, for trees that fill a tenth of it | Two nodes a point; a box tree cut at fixed runs of the order (no count at all, the same answers, and 1.2 to 2.4 times slower for the 6 nearest) |
| 2026-12-23 | The median of a walk's values is counted by the workers that hold them, by the bits that still tell the middle ones apart; the answer is the two values a sort would put there | Selected in one array, the distances to the 30 nearest of 1.14 million cells took one worker 0.45 s while 13 waited, a third of the run, and without shared memory every one of them had to be sent there | A histogram of equal steps between the least and the greatest (how many calls it takes depends on the values: a far cell leaves the rest in one step); a sample's median (another number than the reference's) |
| 2026-12-20 | det-math's NaN answers are the literal NaN, never the NaN an invalid operation makes; each module that writes the NaN in a hot function holds it in a constant of its own | On x86 the NaN of 0 / 0 is negative, and each engine stores it as made or as the quiet NaN by how far it has compiled the code; the page's statistics call det-math outside the engine, where no hand-out makes their NaN quiet | The global `NaN` in a hot function, or a NaN constant imported from another module |
| 2026-12-21 | Every NaN of a float output is the quiet NaN in every engine, made as the gang's first member copies each piece it hands out (`engine/handoff.js` `outputPiece`) and by `runInline` as it returns; no program writes a NaN of its own (the owner's decision) | A result is its bytes (the witness's digests, a kept store's sums), and a NaN's bits differed between engines: an invalid operation's on x86, and a file's (numpy's negative NaN, R's NA) copied by a kernel, kept by Chromium and made quiet by Firefox. One place, in a worker, piece by piece as the receiver takes them, pays only for what a computation makes (Measurements) | A NaN a file holds kept as read, its bits a documented limit (the earlier decision); the literal NaN written in each program where a number has none (qc-pass's sums of a cell with no count: Firefox +1.3 % by cells, and a file's NaN still passed through; Tried and reverted); the arena's outputs made quiet before the first piece goes, which makes the first piece wait for the whole pass; a pass over every decoded float array, or a test in the readers' loops |
| 2026-12-23 | A logged value kept as float32 is made by a table's logarithm whose bounds round to one float32, else by `log1p` (`log1pFloat32`); every place that rounded `log1p` to a float32 calls it | Every run on raw counts logs each stored entry, and det-math's `log1p` writes a double and reads its high word back three times: it was a third of the workers' time in a gene signature and in differential expression of a dataset of counts. The result is the same bits by proof, not by trial: what `1 + x` loses (2^−53), what `t` loses (2^−53), the polynomial's rest (5.8e-16), the table's logarithm (1.1e-16) and two sums come to under 1.1e-15, of a logarithm of 0.0155 or more, so to a relative 1e-13; `log1p` is within one unit in the last place; both lie inside 1 ∓ 2^−40, nine times as wide, and where its two ends round to one float32 all between them do. The comparison of every float32 and of every border of rounding found none that differs (Measurements) | The mantissa by a multiplication in `log1p` itself (the same bits, a third faster); a table of each cell's first counts (as fast, and 16 bytes a cell in every worker); a WebAssembly kernel (two copies of the arithmetic to keep) |

#### limma, TMM and log-CPM in `numerics/linear-models/`

Before any edit, a witness of every output of pseudobulk was taken from `gw/w3-int` at
eb0d9c7dfd, each number as its 64 bits: the R fixture's seven cases (counts and not, paired and not, column sums and
stored totals, missing units, unexpressed genes, a shoved knot, an infinite prior, two genes), each also as values
that are not counts in both fold-change modes and with the pairing flipped, and each through the whole differential
expression analysis with and without a gene list; one-gene fits; the prior's edges (a knot shoved off either
boundary, a covariate with one distinct value, one gene with a variance); six seeded synthetic matrices (up to 6,000 genes, so
TMM ranks past the tabulation bound, missing units in random patterns, paired designs aliased by them) in 12
combinations each; Suo's two most widespread cell types (LYVE1+ macrophages, monocytes) by `sample_ID` (5,103 genes,
50 units; counts and not, paired and not, column sums and stored totals, minimum 10 and 200 cells); the six data
refusals in pseudobulk's words; and the analyses' ranks (tabulated, sorted, signed zeros, blocks past 2^53) with
Kruskal–Wallis. After the move: 169 of 169 outputs the same bytes, on every branch of the fit (a probe counted each: the partial
slot 18,305 times, extrapolation 10, a knot shoved low 12 and high 1, the flat prior 1, one gene with a variance 1). A change of 2^-50 relative in R's mean moved 59 of
them, so the witness sees a last bit. The R-pinned tests (edgeR 4.10.7, limma 3.68.5, 1e-6) pass with their
expectations unchanged.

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
| `log1pFloat32` against `fround(log1p)` (2026-12-23) | 0 of 1,895,010,197 differ: each of the 1,124,073,472 finite float32 values from 1/64 up; the five doubles around each border between two neighbouring float32 logarithms from 0.0155 to 88.73; each count to 600 in a cell of each total to 60,000 at seven targets, the factor a float32 as the app makes it. In Chromium, Firefox and WebKit 12,000,000 each, 0 differ |
| Cost of a logged count, ns a call, `fround(log1p)` / `log1pFloat32` / `Math` (Xeon Gold 6142, 2026-12-23, the median of 8) | Chromium 59.6 / 22.7 / 28.1, Firefox 67.0 / 44.5 / 30.0, WebKit 53.5 / 14.0 / 42.0 |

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
phase's work, measured in Chromium, {ref}`compute-record-engine`):

| Program | Phase: ns a count, shared / handed over |
| --- | --- |
| `neighbor-weights` (kernel `umap`) | `sigma` 950 / 1,500, `inCount` 6.5 / 7.9, `inFill` 4.2 / 7.7, `degree` 95 / 100, `fill` 100 / 200, `distances` 23 / 30 |
| `latent-start` (the start of UMAP, t-SNE and ForceAtlas2) | `sums` and `centre` 5.6 / 6, `moments` 3.2 / 3.7, `solve` 98 / 110, `project` 8.7 / 11 |
| `umap-layout` | `epoch` 120 / 200 |
| `leiden` | `finish` 11 / 11; `iterate` by the resolutions run at once ({ref}`compute-record-clustering-scores`) |
| `neighbor-search`, `neighbor-exact` | {ref}`compute-record-neighbors` |

Earlier ({doc}`ledger`), on shared memory as the slowest of the three engines: `sigma` 740,
`epoch` 120, `iterate` 430.

The latent start's `sums` (a row's values read for whether they are finite, then added) are
its rate measured at Suo, 5.45 to 6.60 ns a value shared and 5.81 to 6.40 handed over
(2026-12-10, eight runs; 3.2 and 3.7 before, the products' rate). Its `centre` adds the
ranges' sums, 875 counts at Suo in 0.15 to 0.9 ms, less than the engine's own part of a run,
so it has no rate of its own and is priced at the sums'. In the same runs `moments` measured
2.6 shared and 2.8 handed, `project` 3.5 and 4.5, `solve` 132 and 64 on one worker: each
step's price within 2 times its time, so those stay.

**A graph's entries are counted as it is expected to hold them.** Two cells
that list each other share one edge, so a graph of `n · k` listed neighbours
holds fewer than its room for `2 · n · k`: 0.75 to 0.81 of it at k 14, 0.74 to
0.80 at 29 and 0.73 to 0.77 at 89 (the PBMC, Pancreas, Lung (He), Suo).
`neighbor-weights` says 0.76 (`expected` of its `indices` and `data`), so a
layout, a clustering or an order made in the same run is priced at the graph it
will read, as one that reads a stored graph is at its exact length. The rates
measured on a graph made in the same run are of such counts (`tsne-layout`,
`graph-order`, `graph-trim`, `shortest-paths`).

**The time of an epoch is the machine's, not the dataset's.** One worker's
nanoseconds for an entry the graph holds, of a gang of 14 on eight cores of an
EPYC 9745 (Chromium, 2026-12-22, median of three runs, the gang's crowding
taken out):

| | The PBMC, 11,769 cells | Lung (He), 71,650 | Suo, 560,646 |
| --- | --- | --- | --- |
| Shared memory | 120 | 122 | 129 |
| Handed over | 167 | 180 | 219 |

The graph of 10,000 cells copied side by side to 56 times its size, so that
every cell's work is the same, takes 1.2 times as long an entry (Node, one
thread, on the EPYC and on a Xeon alike): what the processor's cache costs. A Xeon Gold 6248R takes 190
to 260, and an M1 Pro took about 70 shared and 125 handed over. The rates stated
lie between them: no one number is within a factor of 1.5 of all three. Handed
over, an entry also grows with the cells, whose positions every worker is sent
after each epoch.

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
| resolution 2 | 0.63642 | 0.62326 |

Earlier ({doc}`ledger`): 0.63719 at resolution 2 when the program was first built (2026-11-15); the
program as it is now gives 0.63642, the method's own figure ({ref}`compute-record-methods`).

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

#### The embeddings' groundwork

Unless a line says otherwise: the M1 Pro laptop, Node 26 (V8, as Chromium) or
Playwright's Chromium, each run alone among heavy jobs, the one-minute load
beside it (a run's own 8 threads add about 8 to it).

**The neighbour search at k = 91** (Suo, every cell, shared memory, the
stored 24-column latent, 8 workers; seeds 0, 1 and 2; load 7.5–13.9):

| k | median | recall (mean) | edges | counted | browser resident peak |
| --- | --- | --- | --- | --- | --- |
| 15 | 5.06 s | 0.9899–0.9909 | 6.29 M | 0.45 GiB | 1.76–2.05 GiB |
| 91 | 38.0 s | 0.99998–0.99999 | 39.37 M | 1.59–1.70 GiB | 3.07–3.33 GiB |

The price was within 2× (0.78–0.87 of the time at k = 91), memory within 2×
of the model; 0.80 µs an edge at k = 15, 0.97 µs at k = 91.

**t-SNE's prototype against openTSNE at the same settings** (exact KL with all
n² pairs; the share of each cell's 15 nearest latent neighbours among its 15
nearest in 2D):

| Dataset | Run | Exact KL | 15-NN kept |
| --- | --- | --- | --- |
| Pancreas (3,696; P 456 k) | prototype (openTSNE's P and start, seed 0) | 1.33378 | 0.42015 |
| | openTSNE FFT, 5 seeds | 1.33110–1.35279 (mean 1.33923) | 0.41977–0.42224 (mean 0.42088) |
| Suo, 50,000 cells (P 6.66 M) | prototype | 2.50004 | 0.30396 |
| | openTSNE FFT, 5 seeds | 2.50409–2.50480 (mean 2.50441) | 0.30339–0.30398 (mean 0.30368) |

At Suo, the KL with the interpolated Z: prototype 4.39738 (locality order),
openTSNE from the same P and start 4.39769.

**The interpolated repulsion against the exact one** (Pancreas's final
embedding, all n² pairs): openTSNE's grid (125 boxes, an FFT of 750) Z within
4.9·10⁻³, gradient error 3.4·10⁻² (per cell: median 2.4·10⁻², 99th percentile
0.35); 2 boxes a unit 3.9·10⁻³; 3 boxes a unit 1.1·10⁻³. The error falls as the
box width cubed (8.5 times for a halving), as 3-point interpolation should.
The grid follows the layout's span, not n: at Suo it grew from 50 boxes in the
exaggerated phase to 216 (an FFT of 1,296) at iteration 750.

**t-SNE's prototype at Suo** (8 workers, 750 iterations, an iteration's mean):
32.8 s in a locality order (attraction 25.0 ms, repulsion 17.1 ms, update 1.5
ms; load 6.9 → 8.7); 53.7–58.9 s in the stored order (attraction 48.8–55.3 ms;
load 7.4 → 16.2). openTSNE 1.0.4 took 648 s at Suo on one core (asked for 8
threads, its macOS wheel's optimiser ran on one), and 53.5–57.3 s at 50,000
cells against the prototype's 66.5 s on one thread.

**ForceAtlas2's prototype** (Pancreas 2D, 500 iterations from the latent's
first principal components; the kept share as above):

| Run | 15-NN kept |
| --- | --- |
| prototype θ 1.2 / 0.8 / 0.5 | 0.2560 / 0.2587 / 0.2595 |
| prototype, exact sum | 0.2593 |
| `fa2_modified` θ 1.2, from the same start | 0.2605 |
| `fa2_modified` θ 1.2, four starts jittered by 10⁻³ of the spread | 0.2609–0.2611 |
| the stored UMAP, for scale | 0.2810 |

At Suo (8 workers, 500 iterations): 2D θ 1.2 42.1–44.4 s (repulsion 55.5–59.0
ms an iteration, the sort 14.6–15.1 ms), 3D θ 1.2 53.9–60.5 s, 2D θ 0.8 65.1 s
(loads 16 to 52 through these runs). The shape change a 100 iterations fell to
0.0035 (Pancreas) and 0.0023 (Suo) at 400 → 500; the mean step relative to the
RMS radius was 9.7·10⁻⁴ at 500 at Suo. `fa2_modified` at Suo took about 21 s an
iteration on one thread (about 2.9 hours for 500).

**The density against exact `gaussian_kde`** (the binned method: whitened by
the kernel's covariance, linear binning, the sampled Gaussian, multilinear
read-back, the same min–max scaling; the worst group of Pancreas's 8):

| Embedding | Points a width | Grid | Whole: ρ / largest error | By group: ρ / largest error |
| --- | --- | --- | --- | --- |
| Pancreas 2D | 2 / 3 / 4 / 6 | 48 / 71 / 94 / 140 | 0.99952 / 0.0218 … 0.99997 / 0.0056 at 4 | 0.99845 / 0.0296 … 0.99976 / 0.0091 at 4 |
| Pancreas 3D | 4 | 107 | 0.99997 / 0.0062 | 0.99951 / 0.0117 |
| Suo 2D (exact at 2,000 cells) | 4 | 186 | 0.99998 / 0.0061 | |

At a fixed grid Pancreas 2D erred 0.045 at 32 points, 0.0099 at 64 and 0.0028
at 128, and Suo needed twice Pancreas's grid for the same error.

**WebAssembly on t-SNE's attraction** (one thread, V8, median of 7, the same
bits as JavaScript; load 26–30): at 50,000 cells 1.99 ns an entry in
JavaScript, 1.34 in WebAssembly, 1.35 with SIMD; at Suo (78.5 M entries,
stored order) 4.45, 2.55 and 2.54.

**`sin`, `cos`** (load 5.4 to 8.0): 0 of 2,000,000 inputs a function differ
from msun's C (built without fused operations), drawn over every binade to
2¹⁰²⁴, near multiples of π/2 and at every branch's edge. Against the truth in
integers (6,000 draws each, the hardest reductions among them): worst `sin`
0.685 ulp, `cos` 0.637. A call (2²⁰ arguments in [−10, 10]): `sin` 36.7 ns
against `Math.sin`'s 28.0, `cos` 41.6 against 35.3. The twiddles: within 0.73
ulp of the true roots (every m of lengths up to 30,000).

**One transform**, median µs, complex / real: 128: 1.25 / 0.60; 256: 2.57 /
1.37; 512: 5.25 / 2.75; 1,000: 10.6 / 6.54; 1,024: 9.84 / 5.57; 2,048: 20.5 /
12.7. **The radices**, timed interleaved: a pass of radix 2 always loses;
radix 8 and 4 cost about the same a stage; without the copy back the fewest
passes are best or equal at every length measured (512: 8·8·8 3.50 µs a
column, 8·4·4·4 3.66, 4·4·4·4·2 3.96; 1,024: 8·8·4·4 7.85, 4⁵ 7.94, 8·8·8·2 9.16;
2,048: 8·8·8·4 18.5, 4⁵·2 20.6).

**t-SNE's convolution** (4 fields, the whole kernel, padded 2m an axis; one
kernel spectrum and one convolution, ms):

| Grid | One thread | 8 workers, shared | 8 workers, handed over |
| --- | --- | --- | --- |
| 128² | 1.16 | 0.38 | 4.11 |
| 256² | 4.32 | 2.52 | 5.96 |
| 512² | 19.2 | 5.71 | 9.28 |
| 768² | 46.9 | 11.4 | 18.3 |
| 1,024² | 83.7 | 16.2 | 28.4 |

At 1,024² it holds 44.6 MB. **The density's convolution in 3D** (1 field):
64³ with the whole kernel (128³ padded) 46.8 ms on one thread, 8.93 on 8
shared; 128³ with a radius of 12 (144³ padded, 60 MB) 108 ms, 37.2 on 8 shared,
47.9 handed over. The rates (`CONVOLUTION_RATES`): one thread 5–11 ns a count,
a gang of 8 about 2 times that a worker on shared memory and 3.3 times on
handed-over buffers.

**The space tree** (Suo, 561,947 cells, the prototype's ForceAtlas2 layouts at
iteration 500; 8 Node threads through the engine, shared memory; median of 3
runs of 12 snapshots, ms a snapshot, build + walk; load 7.3–10.6):

| Dimensions | θ | Leaves of 4 | 8 | 16 | Work a point (4 / 8 / 16) |
| --- | --- | --- | --- | --- | --- |
| 2D | 0.8 | 28.8 + 77.2 | 24.6 + 74.2 | 22.2 + 72.3 | 185 / 190 / 205 |
| 2D | 1.2 | 27.8 + 41.6 | 25.2 + 41.1 | 22.8 + 40.2 | 95 / 96 / 102 |
| 3D | 0.8 | 34.7 + 177.8 | 31.8 + 172.9 | 28.8 + 167.5 | 357 / 365 / 392 |
| 3D | 1.2 | 37.5 + 79.7 | 34.1 + 79.9 | 32.7 + 79.5 | 159 / 161 / 170 |

The error against the exact sum (2,000 points, masses `deg + 1`) does not
depend on the leaf size: relative RMS in 2D 0.00345 at θ 0.5, 0.0171 at 0.8,
0.0561 at 1.2; in 3D 0.0063, 0.0238 and 0.0845. The build's parts (2D, θ 1.2,
leaves of 16): extent 0.8, codes 4.2, scatter 0.8, sort 9.3, places 3.5, count
0.7, nodes 3.5, front 0.1 ms; a radix sort over a range would make the sort
about 1 ms. Against the prototype at the same load, the walk is faster (42.3–42.6
against 55.9–60.4 ms: no stack, the size tested before the containment, slots
read by literal offsets, integer indices) and the build slower (35.2–36.5
against 21.1–22.8: the comparison sort and each row's place, which the prototype
never needed). Handed over (load 15.8–16.7): 2D 86.9 + 87.3 ms, 3D 83.4 + 124.8
ms. The rates (`TREE_RATES`) are the means of 2D and 3D above on shared memory;
handed over, of ForceAtlas2's own runs ({doc}`18_embeddings`). With its
arguments as doubles the walk on one member took 692 ms a snapshot; the same
function on plain arrays with integer arguments about 330 ms and with doubles
890–906 ms; one shared arena, separate shared buffers and plain arrays all
walked in 306–323 ms, so the arena was not the cause. With `| 0` at entry the
walk took 354 ms on one member and 40 ms on 8 workers (from 94).

#### A NaN in an output

How a NaN lands in a `Float64Array`, by how it was made, in Playwright's Chromium, Firefox and WebKit on an AMD EPYC
9745 (x86): at a function's first call and after 200,000 calls, in a page and in a worker alike ("negative" is
`0xfff8000000000000`, "quiet" `0x7ff8000000000000`; a `Float32Array` alike, `0xffc00000` and `0x7fc00000`):

| Made by | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| 0 / 0, and (0 / 0) · 100 | negative, negative | quiet, negative | negative, negative |
| the literal `NaN`, `Number.NaN`, `z < 1 ? NaN : z` | quiet, quiet | quiet, quiet | quiet, quiet |
| `Math.sqrt(-1)` | negative, negative | negative, negative | negative, negative |
| `Infinity - Infinity` | negative, quiet | negative, quiet | negative, negative |

The gate's two differences, read bit by bit: qc-pass's "no cell" `meanCounts` and `pctDropout` (five genes, each 0 /
0) were five negative NaN in Chromium and WebKit and, in Firefox, two quiet then three negative, in both passes (one
worker and eight): the first row of the table, within one loop. graph-eigen's "each segment its own pairs" `vectors`
(1,047 float32) differed in one element, the first column of vertex 109 (the segment of one vertex with nothing):
`0xffc00000` in Chromium, `0x7fc00000` in Firefox and WebKit; no finite element differed. A third, latent: qc-pass's
"a shuffled scope, an empty cell" shares of its empty cell were negative in all three, alike by the chance of their
tiers. In Node, over every program's examples (337 runs, each kernel's examples with its WebAssembly twin), the 83
method kernel examples and the 18,211 analysis values (1,150 NaN): before, graph-eigen's one element, qc-pass's
`pctTop0` to `pctTop3`, `pctFamily0`, `meanCounts` and `pctDropout`, and the three columns qc-metrics takes from it
were the negative NaN; after, every NaN is the quiet NaN. After, in the three engines, no output of either program
differs.

With NaNs of every sign and payload in the examples of `latent-columns` and `rows-gather` (the negative NaN, R's NA,
another payload, a signalling NaN of either sign), on the engine before the hand-out: Chromium's `latent` and `rows`
differed from Firefox's, its `rows` from WebKit's, and in WebKit `latent-columns` gave other bytes on one worker than
on eight; in Node, `compareProgram` found `0xffc00000` in `latent` and `0xfff8000000000000` in `rows`. With the
hand-out, the three engines give one result on shared memory and on handed-over buffers.

What the hand-out costs: a worker sends one array to the page over a port, its pieces made by `outputPiece` or
copied as they are, the two interleaved in one page (31 rounds after 3 warm ones; the median of each round's
difference, its quartiles in brackets; ms; Firefox's and WebKit's clocks count whole milliseconds here):

| Array | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| float32, 10,000,000, no NaN | +4.8 [1.7, 5.8] | +6 [4, 7] | +3 [0, 4] |
| float32, 10,000,000, one in seven a NaN | +19.8 [17.4, 20.4] | +17 [16, 19] | +16 [16, 18] |
| float64, 5,000,000, no NaN | +0.4 [−2.5, 3.0] | +2 [1, 4] | +1 [0, 1] |
| float64, 5,000,000, one in seven a NaN | +8.7 [6.0, 9.1] | +7 [6, 10] | +7 [6, 8] |

As copied, such an array takes 5 to 11 ms from the worker to the page in Chromium and WebKit and 37 to 44 ms in
Firefox. About half a nanosecond a float32 value and a quarter of one a float64 value with no NaN, and 1.5 to 2 a
value where NaNs lie scattered: a branch the processor cannot foretell.

A NaN a file holds, read from a typed array and stored again (the same machine and counts of calls; "as read" is the
negative NaN, and alike a NaN with a payload, `0x7ff8000000000001`, and a signalling one, `0x7ff0000000000001`):

| Passed on as | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| a copy, `· 1`, `+ 0.5` (float64 and float32) | as read, as read | quiet, quiet | quiet, as read |
| `TypedArray.prototype.set` | as read, as read | as read, as read | as read, as read |

What making such a NaN quiet would cost, ms per 100 M values (100 chunks of 1,000,000, one value in 100,003 the
negative NaN; medians of 21 rounds of each round's paired difference; the same machine, loaded). A pass of its own
over a reader's zero-copy view (`if (x !== x) v[i] = QUIET_NAN`), where HDF5, Zarr and R values become typed
arrays:

| | Node | Chromium | Firefox | WebKit |
| --- | --- | --- | --- | --- |
| the pass, float32 / float64 | 110 / 109 | 62 / 60 | 89 / 71 | 50 / 42 |
| for scale: inflating float32 / copying it | 984 / 11 | 835 / 10 | 680 / 11 | 1,068 / 10 |

A test added to a loop that already reads each value (the matrix pass's canonical entries, a dense matrix's pass
block, the obs and obsm fills, R's byte swap), in one or two forms each, cost from nothing to 39 % of that loop by engine
and form, and no form was free in all three engines; identical hot loops differed by up to 18 % between two copies
of the code, so in these loops code layout and tier decisions weigh as much as the work. At the output, only a
numeric column of the computed store (`ValueFacts.add`) reads its values one by one; arrays, frames, sparse
matrices and `uns` values are stored with no value read.

What the quiet NaN costs. det-math's functions, before and after, 2^21 calls each (ms): in Node, medians of five
pairs of medians of 9, `exp` 50.7 against 50.7, `log1p` 86.4 against 86.2, `pow` 232.6 against 232.6, `sin` 46.3
against 46.6, `cos` 46.4 against 46.5, and `log`, `log2`, `log10`, `expm1` and `cbrt` within 0.3 %; in the browsers,
medians of 5:

| Function | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| `exp` | 54.7 → 54.4 | 49.0 → 48.8 | 32.1 → 32.3 |
| `log1p` | 87.7 → 87.8 | 77.1 → 76.9 | 72.0 → 72.0 |
| `pow` | 229.4 → 229.7 | 309.8 → 309.1 | 216.2 → 216.0 |
| `sin` | 42.3 → 42.5 | 59.5 → 56.5 | 21.1 → 20.9 |
| `cos` | 42.3 → 42.5 | 59.1 → 56.5 | 25.1 → 24.9 |

With the global `NaN` in `sin` and `cos` instead of the constant, Node took 41.7 ms against 37.3 for `sin` (medians
of 7); `Number.NaN` 38.1, a constant imported from another module 41.8, the module's own constant 37.6.

A loop of 2,000,000 shares (`part / whole · 100`, ms, medians of 5), as it was and with a branch that answers 0 / 0
as the quiet NaN, written as the global `NaN` or as the module's constant, by the share of rows with no count,
scattered at random:

| Rows of no count | Chromium: as it was / global / constant | Firefox | WebKit |
| --- | --- | --- | --- |
| 0 | 2.30 / 8.44 / 2.36 | 2.32 / 2.32 / 2.44 | 2.30 / 2.32 / 2.34 |
| 0.5 % | 2.29 / 2.49 / 2.49 | 2.34 / 2.42 / 2.54 | 2.30 / 2.36 / 2.34 |
| 14 % | 2.27 / 5.19 / 5.19 | 2.34 / 4.60 / 5.04 | 2.30 / 3.94 / 4.46 |

Before the hand-out, qc-pass wrote the quiet NaN into the sums it divides, where a cell's largest values are summed,
and the loop that divides stayed as it was (Tried and reverted). In the browsers, 400,000 cells, shares of the top 1, 2, 5 and 50 and two families, on an EPYC 9745, the paired difference of
a run by cells / by genes (one in seven: 11 rounds; none: 7, and Firefox against the rewrite 21):

| Cells of no count | Against | Chromium | Firefox | WebKit |
| --- | --- | --- | --- | --- |
| one in seven | the NaN as 0 / 0 makes it | +1.6 % / −0.7 % | +1.3 % / +0.5 % | −2.4 % / 0.0 % |
| one in seven | the shares written again afterwards | −2.3 % / −1.2 % | +0.7 % / −0.6 % | −1.4 % / −0.1 % |
| none | the shares written again afterwards | −1.8 % / +1.0 % | −0.4 % / +1.4 % | +1.8 % / −1.4 % |

Only Firefox's +1.3 % (2 to 3 ms) has both quartiles above 0 among the costs.

The form before it wrote the empty cells' shares again after the loops that divide, at scope rows the loop over the
rows noted. That form against the NaN as 0 / 0 makes it, one thread in Node on an EPYC 9745 (the same matrices; 15
rounds, each version in a process of its own, each round's figure the median of 11 runs; "paired" is the median of
each round's difference; "the rewrite" is the pass that wrote the shares again, timed inside the phase in a copy of
its own):

| Cells of no count | By cells: the run | paired | the rewrite | By genes: the run | paired | the rewrite |
| --- | --- | --- | --- | --- | --- | --- |
| one in seven (12 genes) | 178.3 → 179.3 | +0.6 % | 0.84 | 105.8 → 108.4 | +1.9 % | 0.85 |
| one in 200 (30 genes) | 398.4 → 398.8 | −0.2 % | 0.21 | 156.2 → 155.8 | −0.3 % | 0.21 |
| none (60 genes) | 1,340.6 → 1,338.2 | +0.3 % | not run | 466.0 → 467.8 | +0.3 % | not run |

In the browsers, the same matrices, each version in a module worker of its own (15 rounds, each the median of five
runs after a warm one, the cases' order turned each round; by cells / by genes, ms, then the paired difference):

| Cells of no count | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| one in seven | 186.1 → 186.6, +0.2 % / 111.2 → 111.9, +1.1 % | 200.4 → 200.5, −0.2 % / 115.7 → 117.6, +2.1 % | 163.7 → 167.9, +0.7 % / 145.4 → 152.7, +0.5 % |
| one in 200 | 409.8 → 409.6, −0.1 % / 152.8 → 151.1, −1.0 % | 420.3 → 419.4, −0.2 % / 159.7 → 158.9, −0.6 % | 310.2 → 315.7, −0.5 % / 181.0 → 186.2, +0.7 % |
| none | 1,298.5 → 1,296.2, +0.6 % / 425.7 → 423.2, −0.3 % | 1,322.2 → 1,321.3, +0.7 % / 453.3 → 452.3, −0.1 % | 894.5 → 893.3, −0.2 % / 385.2 → 395.1, +1.2 % |
| the rewrite, one in seven | 0.75 / 0.77 ms | 1.88 / 1.86 ms | 1.14 / 1.16 ms |

A run's median moves by about 2 % from one round to the next here, so only a paired difference whose quartiles are
both above 0 is a cost: with one cell in seven of no count, by genes, Firefox's 2.4 ms (quartiles +1.5 and +4.1) and
Node's 2.0 ms (+1.8 and +3.2). The rest is within the noise. The first form of the fix found those cells by reading
every cell's total again after the medians, and cost Firefox 1.4 to 3.3 % at one in seven (Tried and reverted).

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
| A plain double angle for the twiddles | Up to 1.89 units in the last place |
| Floating-point indices in the FFT's passes (the lengths as read from a `Float64Array`) | 2.2 times slower in V8 than the same passes with integers made once a transform |
| A finer cut of the tree's walk (units of 512, 2,048 and 8,782 positions) | No difference beyond noise in 2D; 3D 15–25% faster with 2,048 or 512 than 8,782: kept at 2,048 |
| A merge sort over units, and a Karras-style tree with a node at each split | Each round of merges sends the whole order on handed-over buffers, and finding a node's first split costs a search a position |
| The walk with the node's places as named module constants | The same bits, 10% slower in V8 (a function reads a module's `const` through its scope); the hot loop writes the places as numbers, with a comment naming them |
| Testing "does the node hold the point" before the size | The same bits, about 15% slower (402 against 351 ms on one thread, 2D θ 1.2) |
| A branch in qc-pass's loops that divide (a share of 0 / 0 answered as the quiet NaN) | With one cell in seven of no count, scattered, the place phase 4.0 ms slower by cells (58.8 against 54.8 ms, Node) |
| The shares of a cell with no count written in the rows' loop that counts it, the loops that divide run before it | 6.4 ms slower there (61.2 ms) |
| The shares of the cells with no count written again after the medians, those cells found by a second read of every cell's total | That read was most of the cost: with one cell in seven of no count, Firefox 1.4 to 3.3 % slower (its rewrite 3.1 ms, against 1.9 ms now), the others 0.7 to 2.0 %; the loop over the rows notes those cells instead |
| The shares of the cells with no count written again after the loops that divide, at scope rows the loop over the rows noted in the medians' scratch | A pass of its own over scattered cells, 0.75 to 1.9 ms with one cell in seven; written where the sums are made there is no pass, and such a cell's sums are not made at all |
| qc-pass's quiet NaN written where a cell's largest values are summed and where its families' logarithms are taken, and a gene's mean and dropout of no cell answered by a test of the count | The hand-out makes every output's NaN quiet in one place, a file's NaN too, which no program's own NaN reached; this cost Firefox +1.3 % by cells with one cell in seven of no count (Measurements) |
| A cell's shares divided by the quiet NaN where it has no count, so that none is written again | WebKit 4.3 % slower by cells where no cell lacks a count, the commonest case, and Firefox 2.5 to 3.3 % slower with one in seven |
| The global `NaN` written in a hot function, or a NaN constant imported from another module | `sin` 12 % slower in Node; a loop of shares that never took the branch 3.7 times slower in Chromium (Measurements) |

#### limma, TMM and log-CPM in `numerics/linear-models/`

Moving the analyses' whole `computeRanksWithTies` into `numerics/` with its tabulated path:
that path is built on `DistinctValueIndex` and `MAX_TABULATED_DISTINCT_VALUES`, which the analyses' marker kernels,
rank-sum tests and density tables share, and its index makes 8,192-slot tables a call. The sorted path's walk moved;
the tabulated shortcut (exactly the same ranks, the tie term in the same order) stays with the index it is built on.
Calling `limmaTrendOfCounts` from pseudobulk: it would need a mask of missing units and a list of rows to fit, which
condition enrichment has no use for; pseudobulk composes the same three functions instead.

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

#### The embeddings' groundwork

- FFT lengths are products of 2, 3 and 5; a caller pads to one
  (`fftLengthAtLeast`, `convolutionLength`). No length is refused for its size.
- On handed-over buffers each pass of a convolution sends the grid it wrote to
  every member (an all-to-all, as any distributed transform); on shared memory
  nothing is sent.
- A leaf at the space tree's deepest level holds every point of its cell.
  Distinct points there (closer than the box over 2¹⁶ in 2D, 2¹⁰ in 3D) are
  summed pair by pair: many cells piled into one deepest cell without being at
  one place cost their count squared. Duplicates at one place cost one visit
  each.
- The tree's local sort was a comparison sort, 9–12 ms of a 22–37 ms build at
  Suo; it is now the one radix sort over a range, 3.0–3.2 ms
  ({ref}`compute-record-embeddings`).
- The sorting units are cut between the cells of the codes' first 10 bits; if
  most points fall in one such cell (a far outlier stretching the box), one
  unit sorts most of them alone: the same result, slower.
- The prototypes ran in V8 only and on shared memory only; Firefox and
  WebKit, handed-over buffers and the methods' memory are measured on the
  methods themselves.

#### limma, TMM and log-CPM in `numerics/linear-models/`

limma ≥ 3.61's `fitFDistUnequalDF1` (a weighted lowess trend, taken when genes have unequal residual
degrees of freedom) is not replicated: such fits keep `fitFDist`, as before.

#### The correctly rounded logarithm

None: correctly rounded for every double. Agreement with scikit-learn's bits rests on the platform
that made the reference rounding its logarithm correctly, as Apple's did on every value checked.

#### A NaN in an output

- **A NaN's sign and payload are not kept.** Every NaN of an output is the quiet NaN, so R's NA comes back from every
  browser as NaN: R's `is.na()` finds it, as it finds every NaN, and `is.nan()` is then `TRUE` where it is `FALSE`
  for R's NA. A value missing in a file and a value that has none in a result are one NaN in a result.
- `compareProgram` and the kernel examples' test see a NaN made by an operation only on x86 (arm64's is positive);
  the NaNs the examples of `latent-columns` and `rows-gather` copy are seen on every machine.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The elementary functions | `numerics/det-math.js` | `numerics-det-math` (reference vectors from `scripts/generate-det-math-reference.mjs`; truth in integers, `tests/helpers/exact-functions.mjs`) |
| The eigen solver, the QR decomposition | `numerics/linalg/sym-eigen.js`, `householder-qr.js` | `numerics-linalg` |
| The special functions | `numerics/special.js` | `numerics-special` (SciPy reference from `scripts/generate-special-reference.py`; R's own values written in the test) |
| Order statistics | `numerics/order-stats.js`, `numerics/programs/walk-median.js` | `numerics-order-stats` |
| The local regression | `numerics/loess.js` | `numerics-loess` (`tests/fixtures/numerics/loess-reference.json`, from `scripts/generate-loess-reference.py`) |
| The expression transform's arithmetic | `numerics/expression-values.js`; `data/expression-transform.js` (the setting) | `expression-transform` (and `scripts/measure-transform-inline.mjs` over every count) |
| The graph's weights | `numerics/programs/neighbor-weights.js`, `graph-input.js` | `numerics-graph` (fixture `tests/fixtures/numerics/graph-reference.json`, from `scripts/generate-numerics-fixtures.py`) |
| The layout | `numerics/programs/umap-layout.js` | `numerics-umap` (`tests/helpers/layout-quality.mjs`) |
| Leiden | `numerics/programs/leiden.js` | `numerics-leiden` (`tests/helpers/cluster-quality.mjs`) |
| Every program, every executor | `numerics/programs/index.js` (`loadProgram`, `loadPrograms`) | `numerics-programs` (each program's first example under the cut that leads each way it is read, and the program's first cut held resident), `numerics-programs-sweep` (every other example and cut); browser `compute-determinism-programs-*.spec` with `node scripts/compare-determinism.mjs` |
| `sin`, `cos` | `numerics/det-math.js` (`sin`, `cos`, `sinOfReduced`, `cosOfReduced`); `scripts/generate-det-math-reference.mjs` | `numerics-det-math` |
| A NaN in an output | `numerics/engine/handoff.js` (`outputPiece`, `quietNaNs`), its calls in `engine/member.js` and `engine/inline.js`; `numerics/det-math.js` (`QUIET_NAN`) | `tests/helpers/compare-program.mjs` (`assertQuietNaNs`, for every program's examples; `latent-columns` and `rows-gather` hold NaNs of every sign and payload), `compute-kernel-examples`, `numerics-det-math`; browser `compute-determinism-programs-*.spec` with `node scripts/compare-determinism.mjs` |
| The FFT, the convolution | `numerics/fft.js`, `numerics/programs/grid-convolution.js` | `numerics-fft`; the program `grid-convolution`'s examples in `numerics-programs` and browser `compute-determinism-*.spec` |
| The space tree | `numerics/space-tree.js`, `numerics/programs/space-tree.js` | `numerics-space-tree`; the program `space-tree`'s examples in `numerics-programs` and browser `compute-determinism-*.spec` |

#### The linear models, the perplexity search and LISI

| What | Code | Tests |
| --- | --- | --- |
| Linear models | `numerics/linear-models/` (`limma.js`, `block-correlation.js`, `edger.js`, `limma-trend.js`), `numerics/numeric-order.js` (`ascendingOrderInto`, `ranksWithTies`) | `numerics-linear-models`, the R-pinned pseudobulk tests |
| The perplexity search and LISI | `numerics/perplexity.js`, `numerics/programs/lisi.js`, `numerics/programs/neighbor-weights.js` | `numerics-graph`, `numerics-graph-references`, `numerics-programs` |

