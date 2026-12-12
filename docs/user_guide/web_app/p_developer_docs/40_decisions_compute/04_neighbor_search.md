# Decision record: Compute, the neighbor search

## At a glance

- **What it is.** The k nearest other cells of every cell of a latent space, by Euclidean distance. Two programs:
  `neighbor-search` (approximate: a random-projection forest, then rounds of neighbor-of-neighbor joins, then its
  own recall) and `neighbor-exact` (every pair, below 5,600 cells: `EXACT_BELOW_CELLS`).
- **Where it lives.** `numerics/programs/neighbor-search.js`, `neighbor-exact.js`; the kernels in
  `scripts/wasm-numerics/neighbors.c`, built into `assets/wasm/numerics.wasm` by `scripts/build-wasm-numerics.mjs`;
  the method in `app/compute/kernels/neighbors.js`.
- **What binds it.** The search's kernels are WebAssembly with SIMD, one source for both transports (2026-11-12).
  The cells are reordered by one tree before anything else (2026-11-12). The search keeps `kappa` columns and
  returns k (2026-11-15). The forest grows with the cells, in batches of 16 trees (2026-11-15).
- **Numbers now.** Under Measurements: recall and time by the columns searched, k, `kappa` and trees, on the
  561,947-cell dataset.
- **Related.** The method's options and recipe: {doc}`01_methods_and_registry`. The engine:
  {doc}`05_engine_and_worker_gang`.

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
| `join`, the columns of a list a round joins, and the reverse neighbours a cell keeps | `round(√(floor · kappa))`, the floor being `kappa`'s own value at k under it: every column while k is within the floor, fewer past it | the same |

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

#### The neighbour search at many neighbours

t-SNE reads 91 neighbours a cell at the default perplexity, where the search
was built for 15. At Suo the search at k = 91 took 38.0 s against 5.1 s at
k = 15, recall 0.99998, and almost all of the growth was the rounds' joins
(3.3 s then 36.9 s on 8 Node workers): a round compared every cell with what
each of its κ neighbours and κ reverse neighbours brought of their κ and κ,
`(2κ)²` candidates, 81 times as many at κ = 90 as at κ = 20 for 4.5 times the
output.

A round now joins the nearest `join` of each list and keeps `join` reverse
neighbours a cell, `join = round(√(floor · kappa))`, the geometric mean of the
columns searched and the rule's own floor (20 at 24 dimensions, 30 at 50, more
above 2²⁰ cells at 50; `neighborSearchParams`). While k is within the floor,
`join = kappa`: every column is joined and the search is the one before, so
k = 15's results are the same bytes. Past it the candidates `(2·join)²` grow in
proportion to `kappa`, as the cell's list does, with no step. The nearest
`join` stand for Dong et al.'s sample of a list, taken by distance rather than
drawn. The kernels (`neighbors.c` and its twin) take `join` as one argument.
The recipe records it (`columns_joined`, "Neighbors joined a round") beside
`columns_searched`, for `neighbors`, `palantir` and `palantir-diffmap`, and the
price's model of a round's work follows it (`8·n·d·join^1.5`, equal to the one
before while `join = kappa`).

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-12 | The search's kernels are WebAssembly with SIMD, one source for both transports | A prototype in JavaScript was 2.2 to 2.9 times slower end to end at 561,947 cells (the distance kernel alone about 5 times). A shared `WebAssembly.Memory` can be made on a page that is not isolated in all three engines, so the kernels are built once, against a shared memory | A JavaScript search; a second build for pages without shared memory |
| 2026-11-12 | The cells are reordered by one tree before anything else | Without the reorder a prototype took 6.2 s instead of 2.8 s at the same recall | Searching in the file's order |
| 2026-11-15 | The search keeps `kappa` columns and returns k | Recall follows `kappa`, not k. At 50 dimensions and k = 15, `kappa` 15 / 20 / 24 / 30 gives a mean recall of 0.876 / 0.936 / 0.959 / 0.980 and a 1st percentile of 0.533 / 0.667 / 0.733 / 0.867; at 24 dimensions `kappa` = k misses the 1st percentile at k = 14 (0.786) | Searching at k (what pynndescent does: 0.92 / 0.57 on the same 50-dimension latent) |
| 2026-12-03 | A round joins `round(√(floor · kappa))` of each list | At k = 91 (t-SNE's neighbours) a round compared `(2κ)²` candidates a cell, 81 times κ = 20's for 4.5 times the output; the geometric mean grows them as the output does, keeps k = 15 byte for byte and holds the bar ({ref}`compute-record-embeddings`) | Joining every column searched |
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

#### The neighbour search at many neighbours

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | A round of the search joins `round(√(floor · kappa))` of each list | The join's candidates grew as `kappa`² for a recall far over the bar; the geometric mean grows them in proportion to the output, keeps k = 15 byte for byte and holds the recall bar at every k measured | Capping only the reverse lists; half the columns searched (0.958 / 0.817 at 50 dimensions and k = 61); a fixed width (20 misses the bar at k = 91); fewer trees at large k |
| 2026-12-09 | `neighbor-search`'s `init` counts a leaf's cell as a distance and a place in a list (`d + kappa`), and the programs' rates are the page's: `init` 0.36 ns; `graph-order`'s `components` 2.2 (t-SNE's graph at Suo, the engine's parts taken out; it was 9.8) | `init`'s time over a count without `kappa` rose 2.7 times from k 15 to 91; `components` was priced at about 4 times its time | A rate a k |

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
of a phase's stated work, shared / handed over): `neighbor-search`: `finite` 3.3 / 5.7,
`orderTop` 0.74 / 0.74, `orderSub` 1.9 / 2, `permute` 2.1 / 2.7, `trees` 0.66 / 0.77,
`init` 0.36 / 0.34, `reverse` 3.2 / 3.5, `join` 0.76 / 0.75, `settle` 2.9 / 5.9, `recall`
0.081 / 0.073, `remap` 25 / 50; `neighbor-exact`: `finite` 3.3 / 4.2, `search` 0.29 / 0.29.
The query phases' are on {doc}`22_reference_mapping`. `init` counts `trees · n · leafSize ·
(d + kappa)` (a leaf's cell is a distance and its place in a list of `kappa`): at Suo
(24 dimensions) it took 0.347 to 0.375 ns at k 15, 30, 60 and 91, where its time over
the count without `kappa` rose from 0.65 to 1.76 with k (2026-12-09). `recall` is flat in
k there: 247 to 272 ms at k 15 to 91. Earlier ({doc}`ledger`), as the slowest of the
three engines ran each phase on shared memory: `init` 0.63, `join` 1.8, `recall` 0.14. How true the stated work is,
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

**Ten million cells in the other engines, and at 50 dimensions** (2026-12-10, the same
prototypes' kernels, each run alone through the spike harness
`.cellucid-maintenance/compute-spikes/scale/` with its memory guard: shared memory, 8
workers, k = 15, UMAP 20 epochs, latents planted in memory; records `results/ten.jsonl`,
`ten50.jsonl`, `ten75.jsonl`). These measure the kernels the product's search and layout
grew from, comparable with the table above, not with the product's budgets. The footprint
is the browser's peak, as macOS counts it:

| Engine, cells × dimensions | Search | Weights | UMAP, 20 epochs | Leiden | Chain | Footprint | Longest frame | Load at start |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Firefox 159, 10M × 24 | 127.4 s | 18.0 s | 82.1 s | 214.8 s | 445 s | 12,576 MiB | 25 ms (the search) | 12.6 |
| Chromium 158, 10M × 50 | 248.6 s | 13.5 s | 70.9 s | 187.6 s | 529 s | 8,491 MiB | 16.7 ms | 8.4 |
| WebKit 27.2, 10M × 24 | — | — | — | — | page lost at 147 s | 9,097 MiB | — | 6.1 |
| WebKit 27.2, 7.5M × 24 | 73.2 s | 7.8 s | 39.6 s | 127.7 s | 251 s | 8,955 MiB | 52.3 ms, once in the search; 18.7 after | 2.6 |

WebKit lost its page during the search at 10 million cells ("execution context destroyed")
near 9.1 GB, with 43 % of the memory free and no line of the system's memory killer in its
log; at 7.5 million it held. No frame passed 50 ms but WebKit's one at 7.5 million.

A 32-bit WebAssembly memory (4 GiB) holds the search to about 7.7 million
cells at 24 dimensions and k = 15 (5.9 million at 50 dimensions, about 4.5
million at k = 30).

#### The neighbour search at many neighbours

**The search at many neighbours** (Node, 8 workers, shared; recall against an
exact search of 2,000 cells; loads 12–38):

| d | k | `kappa` | `join` | s | Distances a cell | Recall mean / 1st percentile |
| --- | --- | --- | --- | --- | --- | --- |
| 24 | 15 | 20 | 20 | 4.8–5.6 | 969 | 0.9922 / 0.857 |
| 24 | 61 | 60 | 60 (before) | 24.3 | 3,900 | 0.9999 / 1.000 |
| 24 | 61 | 60 | 35 | 10.1 | 1,899 | 0.9967 / 0.967 |
| 24 | 91 | 90 | 90 (before) | 42.4 | 6,373 | 0.99999 / 1.000 |
| 24 | 91 | 90 | 42 | 13.0 | 2,295 | 0.9973 / 0.978 |
| 50 | 91 | 90 | 90 (before) | 62.6 | 9,708 | 0.9996 / 0.989 |
| 50 | 91 | 90 | 52 | 42.9 | 4,925 | 0.9916 / 0.944 |

Through the product (Chromium, alone, Suo's stored latent, 8 workers, shared;
the median of seeds 0–2; load 6.7–18.7): k = 15 4.78 → 5.03 s (the same lists,
the time the load's), k = 31 8.51 → 7.67 s, k = 61 19.90 → 15.03 s, k = 91
35.75 → 20.07 s (recall 0.9971 / 0.978; counted 1.70 GiB). At k = 91 UMAP's
weights now hold half of the step (umap-learn's bisection, whose arithmetic
k = 15's results keep). The longest frame stayed 17 ms.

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

#### The neighbour search at many neighbours

| What | Why it went |
| --- | --- |
| Capping only the search's reverse lists at large k | 22–28 s at k = 91; the join still brought every column |
| Half the columns searched as the join's width | 0.958 / 0.817 at 50 dimensions and k = 61, a hair over the bar |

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

#### The neighbour search at many neighbours

- The search's join rule is measured at 24 and 50 dimensions on Suo's cells, at
  k up to 91.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The two programs, the rule, the switch, the bar | `numerics/programs/neighbor-search.js`, `neighbor-exact.js` | `numerics-neighbors` (the exact search against brute force, every row of the approximate search, the recall it reports, the rule never falling with the cells), `numerics-programs` |
| The kernels and their twin | `scripts/wasm-numerics/neighbors.c`, `tests/helpers/neighbors-twin.mjs`, `assets/wasm/numerics.wasm`, `numerics64.wasm` | `numerics-neighbors` (the 64-bit module against the 32-bit one, the modules against a rebuild), `numerics-programs` (the binaries against the twin) |
| The build | `scripts/build-wasm-numerics.mjs`, `scripts/lib/wasm-toolchain.mjs` | `wasm-codecs-contract`, `numerics-neighbors`; `node scripts/build-wasm-numerics.mjs --check` |
| The method on a latent of the reference size | `app/compute/kernels/neighbors.js` | `compute-validation-neighbors` |

#### The neighbour search at many neighbours

| What | Code | Tests |
| --- | --- | --- |
| The search's join | `numerics/programs/neighbor-search.js` (`neighborSearchParams`), `scripts/wasm-numerics/neighbors.c`, `tests/helpers/neighbors-twin.mjs` | `numerics-neighbors`, `numerics-programs` |

