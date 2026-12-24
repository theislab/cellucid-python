# Decision record: Compute, the superseded measurements

A measurement that a later one on newer code replaced is kept here as it stood, so nothing measured is
lost; its page holds the final number and one line of the trail. Each entry gives the text as it stood and
what stands in its place on the page now.

## Methods and the registry

From {doc}`01_methods_and_registry`.

% ledger: 01_methods_and_registry.md
### The agents' tools, wave 0 and wave 1

Two bullets measured the Compute tools' size at wave 0 and after wave 1. The page keeps the trail, and `compute-tools-budget.test.mjs` the current figure.

````{admonition} As it stood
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
````

````{admonition} On the page now
- **The agents' tools.** `compute-tools-budget.test.mjs` states what Compute's tools take now, in characters of
  compact JSON, and holds them to it: the ceiling is
  raised on purpose, in the change that adds a method or an option, by what that change measured. The
  trail: 11,016 characters for ten tools at wave 0 (10,957 before UMAP's `alpha`), 11,327 with the
  registry's vocabulary, 18,633 for fourteen after wave 1 ({ref}`compute-record-prepare-ui`), 29,085 for
  21 after the trajectory, 54,559 for 34 after wave 3, 58,351 for 36 after wave 4
  ({ref}`compute-record-pictures-cards`), 59,645 with size factors (`compute_normalize_total`, 1,258), 59,772
  with reference mapping's neighbours left to Automatic, 59,828 for 37 with its list of labelings, 66,776 for 40 before
  ligand and receptor inference (`compute_liana`, 2,865), 74,150 for 43 with Harmony (`compute_harmony`, 2,065) and
  cell type prediction (`compute_celltypist`, 2,177); {doc}`ledger` keeps the wave 0 figures tool by tool.
````

## Frames

From {doc}`06_frames`.

% ledger: 06_frames.md
### The page's longest frame: the four series before the latest

The scale spec's frames were measured in five series as the code changed on 2026-11-15 and 16; the page keeps the latest and one line of the trail.

````{admonition} As it stood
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
````

````{admonition} On the page now
Earlier series, on the code of their day, are in {doc}`ledger`: served from this machine's sources
(2026-11-15), Firefox's search had one frame of 67 ms on shared memory and WebKit's Leiden 189 ms on
handed-over buffers; with a gang's messages through the page and the rule on the longest interval, WebKit's
Leiden reached 217 ms; with them over ports between the members, Firefox's search on handed-over buffers
183 ms; and before the card and the graph frame were cured, Chromium's landing of neighbors took 350 ms on
shared memory and 250 ms on handed-over buffers.
````

## Run, queue and price

From {doc}`11_run_queue_and_price`.

% ledger: 11_run_queue_and_price.md
### Seconds a step: the fourth and the third series, and the runs after the rates were restated

The scale spec's times were measured in five series; the page keeps the latest, and the budget misses of the day, which name each earlier run that missed.

````{admonition} As it stood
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
````

````{admonition} On the page now
Earlier series, on the code of their day, are in {doc}`ledger`: Chromium's neighbors on handed-over
buffers took 8.2 s in the third series, 11.9 and 10.3 s in the fourth (2026-11-15, the page served from
the sources) and 8.9 s after the rates were restated, against a budget of 8 s; Firefox's UMAP on
handed-over buffers took 77.6 s in the third series and 68.1 s in the fourth.
````

% ledger: 11_run_queue_and_price.md
### Peak memory of the browser's processes: the first to the fourth series

The table held every series; the page keeps the latest and the range of the earlier ones.

````{admonition} As it stood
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
````

````{admonition} On the page now
| | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| Shared, latest series | 1.53 | 2.25 | 2.47 (2.74 in the second run) |
| Handed, latest series | 4.03 | 4.00 | 3.18 (4.71 in the second run) |

The first to the fourth series, on the code of their day ({doc}`ledger`), peaked at 1.68 to 2.69 on shared
memory and 3.08 to 4.78 on handed-over buffers.
````

## Budgets and acceptance

From {doc}`02_budgets_and_acceptance`.

% ledger: 02_budgets_and_acceptance.md
### The quality rows counted over the memory bar on handed-over buffers

Counted again on 2026-12-09, after two snapshots are held as a pair and a graph read by rows by its rows.

````{admonition} As it stood
- *Handed over, label propagation (6.51 GiB), batch mixing's neighbors (7.86)
  and condition enrichment's (5.05) count over 5 GiB*: each handed member holds
  the whole arena, the known regression on handed-over neighbour searches.
````

````{admonition} On the page now
- *Handed over, batch mixing's neighbors count 7.48 GiB, over 5 GiB, by design*: each
  handed member holds every buffer but a pair's partner, its own parts of owned state and a
  graph held by rows whole ({doc}`05_engine_and_worker_gang`). Label propagation (3.86 GiB) and condition
  enrichment (4.93) are under the bar since 2026-12-09. Earlier ({doc}`ledger`): 6.51,
  7.86 and 5.05 GiB.
````

## Engine and worker gang

From {doc}`05_engine_and_worker_gang`.

% ledger: 05_engine_and_worker_gang.md
### A first computation's price, and the rates that missed on a fresh page

The pool's start is priced from the page's own starts since 2026-12-09, and the rates named here are stated again from the page; `recall`'s miss was not seen again (0.077 ns a count measured at Suo against 0.081 stated).

````{admonition} As it stood
- **Older programs' stated rates miss on a fresh page**: `graph-eigen` handed
  over (the diffusion map on 2 handed-over workers priced 3.06 times its time),
  `graph-order`'s `components` (about 4 times) and `neighbor-search`'s `recall`
  (0.05 times). They are written down for the known regressions.
- **The first computation on a page** takes 150 to 200 ms more than the same
  one later, outside every phase, and no term of the price counts it (priced
  0.42 to 0.56 of its time). It is older than the price by runs: on the tree
  before the embeddings, a UMAP first took 516 ms against 349 next, priced
  0.59.
````

````{admonition} On the page now
- **The first computation on a page** waits for the pool's workers to start, one a
  frame, and the price counts that start ({doc}`11_run_queue_and_price`). The stated
  rates that missed on a fresh page (`graph-eigen` handed over, `graph-order`'s
  `components`) are stated again from the page. Earlier ({doc}`ledger`): a first
  computation was priced at 0.42 to 0.56 of its time, a diffusion map on 2
  handed-over workers at 3.06 times.
````

## Numeric library

From {doc}`03_numeric_library`.

% ledger: 03_numeric_library.md
### Leiden's modularity at resolution 2 on the planted reference

The program's first build measured 0.63719; the program as it is now gives 0.63642 at resolution 2 (0.88259 and 0.76846 at 0.5 and 1 unchanged), the number the methods' page states. Measured again on the integration tree, 2026-12-09.

````{admonition} As it stood
| resolution 2 | 0.63719 | 0.62326 |
````

````{admonition} On the page now
| resolution 2 | 0.63642 | 0.62326 |

Earlier ({doc}`ledger`): 0.63719 at resolution 2 when the program was first built (2026-11-15); the
program as it is now gives 0.63642, the method's own figure ({ref}`compute-record-methods`).
````

% ledger: 03_numeric_library.md
### The programs' stated rates, as the slowest engine on shared memory

The rates have been stated again since, for each transport, as one worker of a full gang in Chromium; the page holds the programs' rates of today.

````{admonition} As it stood
**The rates the programs state** (what a price is made of before this
machine has run a program: one worker's nanoseconds for one count of a
phase's work, as the slowest of the three engines ran it on shared memory at
this size, at a load of 10 to 30, so they lean high):

| Program | Phase: ns a count |
| --- | --- |
| `neighbor-weights` (kernel `umap`) | `sigma` 740, `inCount` 6.9, `inFill` 6.7, `degree` 76, `fill` 120, `distances` 17 |
| `umap-layout` | `moments` 3, `project` 5.2 (the start's phases, now `latent-start`'s), `epoch` 120 |
| `leiden` | `iterate` 430, `finish` 11 |
| `neighbor-search`, `neighbor-exact` | {ref}`compute-record-neighbors` |
````

````{admonition} On the page now
Earlier ({doc}`ledger`), on shared memory as the slowest of the three engines: `sigma` 740,
`epoch` 120, `iterate` 430.
````

## Neighbor search

From {doc}`04_neighbor_search`.

% ledger: 04_neighbor_search.md
### The two searches' stated rates, as the slowest engine on shared memory

Stated again since for each transport, in Chromium; `init`'s count holds `kappa` since 2026-12-09, so its two rates are not of one count.

````{admonition} As it stood
**The rates the two programs state** (one worker's nanoseconds for one count
of a phase's stated work, as the slowest of the three engines ran each phase
on shared memory at 561,947 cells and 24 dimensions, load 6 to 11):
`neighbor-search`: `finite` 3.3, `orderTop` 0.95, `orderSub` 1.8, `permute`
3.8, `trees` 0.71, `init` 0.63, `reverse` 4.7, `join` 1.8, `recall` 0.14,
`remap` 16; `neighbor-exact`: `search` 0.29. How true the stated work is,
````

````{admonition} On the page now
k there: 247 to 272 ms at k 15 to 91. Earlier ({doc}`ledger`), as the slowest of the
three engines ran each phase on shared memory: `init` 0.63, `join` 1.8, `recall` 0.14. How true the stated work is,
````

## Trajectory methods

From {doc}`16_trajectory_methods`.

% ledger: 16_trajectory_methods.md
### Palantir's budget at Suo, from these runs

The budget was first 1.6 × the median of the runs above (44 s, 78 s with the maps made first); it was set again from runs from Run to landed through the product, which `compute-scale.spec` holds (`palantir` 29 s, `palantirWithMaps` 64 s in Chromium).

````{admonition} As it stood
part 0.13 s; the longest frame 18–24 ms. The budget (1.6 × the median) is
**44 s**, and 78 s with the diffusion maps made first. The price before a
run was 55.6–55.7 s, 2.0× the median, most of it the shortest paths' rate
stated when the search was JavaScript. Both were set again from runs from Run
to landed through the product (29 s and 64 s; the trajectory at Suo, below). On Pancreas from the root (cell 92,
````

````{admonition} On the page now
part 0.13 s; the longest frame 18–24 ms. The budget is **29 s**, and **64 s**
with the diffusion maps made first, set from runs from Run to landed through
the product (the trajectory at Suo, below). Earlier ({doc}`ledger`): 44 s and
78 s, 1.6 × the median of these runs; the price before a run was 55.6–55.7 s,
2.0× the median, most of it the shortest paths' rate stated when the search
was JavaScript. On Pancreas from the root (cell 92,
````

## Embeddings

From {doc}`18_embeddings`.

% ledger: 18_embeddings.md
### ForceAtlas2 in 3D at Suo, as first measured

The budget's three runs, and the runs of 2026-12-09, took about twice as long: 142.23 s (the median) and 136.6 s.

````{admonition} As it stood
| 3D | 74.7, 75.6, 76.6 | 75.6 | 126.5 (stated rates), 74.7, 75.1 | 515 MB | 17 ms |

The movement in the last iteration was 9.40·10⁻⁴ (2D) and 9.38·10⁻⁴ (3D) in every
repeat. 3D in the page is well under the Node measurement at the same θ (130.6 s
at a higher load), so the first 3D price, from stated rates, was 1.69× the time.
````

````{admonition} On the page now
The movement in the last iteration was 9.40·10⁻⁴ in every repeat. In 3D the method takes
142.23 s, the median the budget is set from ({ref}`compute-record-budgets`), and 136.6 s
for a price of 125.7 on 2026-12-09 (load 10.8): its walks make twice the 2D visits.
Earlier ({doc}`ledger`): 75.6 s in 3D, on the build these 2D runs were made with.
````

% ledger: 18_embeddings.md
### ForceAtlas2's walk, priced in 2D visits' time

The 3D fit was of layouts from the file's graph and a two-column start, in units of a 2D visit's time; since 2026-12-09 the visits are counted in both layouts, from the page's own 15 neighbors, and a 3D visit's time apart.

````{admonition} As it stood
Pancreas. ForceAtlas2's walk is priced by a cost a vertex that follows the
layout's size: `142 θ^−1.7` (2D) and `143 θ^−2.1` (3D) visits on a large layout,
`rows / (rows + 2,900)` (2D) and `rows / (rows + 1,850)` (3D) of it on a smaller
one, since the visits level off with the layout (2D at θ 0.7: 131 at Pancreas,
````

````{admonition} On the page now
Pancreas. ForceAtlas2's walk is priced by its visits a vertex (`visitsOf`, fitted
to the runs' own `visits`), which follow the layout's size: `142 θ^−1.7` (2D) and
`251 θ^−2.1` (3D) on a large layout, `rows / (rows + 2,900)` (2D) and
`rows / (rows + 7,740)` (3D) of it on a smaller one, times a visit's time in 2D
visits (`VISIT_TIME`: 1 in 2D, 1.1 in 3D). A run is measured at the visits its
walks made, so one rate (`repel`, 5.5 ns shared and 5.6 handed over) holds both layouts. The visits level off
with the layout (2D at θ 0.7: 131 at Pancreas,
````

## Quality and graph tools

From {doc}`20_quality_and_graph_tools`.

% ledger: 20_quality_and_graph_tools.md
### Batch mixing's and condition enrichment's counts on handed-over buffers

Counted again after two snapshots are held as a pair and a graph read by rows by its rows (2026-12-09), on 8 workers.

````{admonition} As it stood
- Batch mixing's neighbour search handed over holds the whole arena in each member (6.30 GiB at k = 91, 5.05 GiB at
  31 at Suo, over the 5 GiB bar): the known regression on handed-over neighbour searches.
````

````{admonition} On the page now
- Batch mixing's neighbour search handed over holds nearly the whole arena in each member, so the run counts 7.48 GiB on
  8 workers at k = 91 at Suo, over the 5 GiB bar by design ({doc}`05_engine_and_worker_gang`, Known limits); condition
  enrichment counts 4.93 GiB, under it. Earlier ({doc}`ledger`): 6.30 GiB at k = 91 and 5.05 at 31.
````

## Pictures and figure cards

From {doc}`21_pictures_and_figure_cards`.

% ledger: 21_pictures_and_figure_cards.md
### The pictures still over the frame bar, before the modebar's one style sheet

Measured again on 2026-12-10 in the app's page, by the thread's holds in every engine; the legend was tried and is not the composition bars' cause.

````{admonition} As it stood
- **The composition bars at Suo's 69 × 25** hold 63 ms in Chromium and 73–79 ms in Firefox and WebKit, inside Plotly's
  one draw (a measured row the owner accepted; the fix is a Plotly legend patch, upstream or a source build).
  `analysis-picture.spec` names this one type (`NOT_HELD_AT_SUO`).
- **WebKit's first picture in a page** holds over 50 ms for the bar plot (85 ms: Plotly's first draw in the page) and
  the heatmap (60 ms: Plotly's heatmap code first run inside its margin pass); later pictures are under 50 ms. In the
  known regressions with their causes.
````

````{admonition} On the page now
  changed. The spec is red on these rows. Earlier ({doc}`ledger`), with a sheet a modebar: the bar plot 85 ms and the
  heatmap 60 in WebKit's first pictures.
````

## Reference mapping

From {doc}`22_reference_mapping`.

% ledger: 22_reference_mapping.md
### Reference mapping on Pancreas, when scanpy's five seeds were one placement

scanpy leaves umap-learn's `transform_seed` at 42 whatever the seed; the generator sets it to the run's since 2026-12-10, so the five are five placements. Ours moved with the curve read from the embedding's own record.

````{admonition} As it stood
| | Ours (the query's means, exact search, the reference projected in the run) | scanpy 1.11.5, five seeds | scanpy's vote over exact lists | The reference's ceiling |
| --- | --- | --- | --- | --- |
| Label accuracy | 0.919913 | 0.920455 (every seed) | 0.919913 | — |
| Neighbourhood kept on the placement | 0.329293 | 0.328824 (every seed) | — | 0.294517 |
| Labels around each placed cell | 0.911797 | 0.907468 (every seed) | — | 0.899351 |
````

````{admonition} On the page now
| | Ours (the query's means, exact search, the reference projected in the run) | scanpy 1.11.5, the lowest of five seeds | scanpy's vote over exact lists | The reference's ceiling |
| --- | --- | --- | --- | --- |
| Label accuracy | 0.919913 | 0.920455 (every seed) | 0.919913 | — |
| Neighbourhood kept on the placement | 0.329185 | 0.326118 (to 0.329401) | — | 0.294517 |
| Labels around each placed cell | 0.911255 | 0.904221 (to 0.910173) | — | 0.899351 |

Earlier ({doc}`ledger`): 0.328824 and 0.907468 at every seed, when the five seeds placed the cells alike.
````

% ledger: 22_reference_mapping.md
### The tool `compute_ingest` and the Compute tools, when the method was built

Measured again on the integration branch with every tool of wave 4: `compute_ingest` 2,635 characters, the Compute tools 58,351 for 36 (`tests/fixtures/mcp-tools.json`, the ceiling of `compute-tools-budget`).

````{admonition} As it stood
labels, 100 epochs); the browser's whole run at Suo is the scale row's. The agents' tool `compute_ingest` is 2,629
characters (the Compute tools 58,315 with it).
````

````{admonition} On the page now
labels, 100 epochs); the browser's whole run at Suo is the scale row's. The agents' tool `compute_ingest` was 2,635
characters at wave 4's end (the Compute tools 58,351 with it, the ceiling; {ref}`compute-record-pictures-cards`); the
neighbours left to Automatic and the list of labelings have added 183 to the Compute tools since. Earlier
({doc}`ledger`): 2,629 and 58,315 when the method was built, before wave 4's last tools and fixes.
````
