# Decision record: Compute, the scale budgets and the acceptance walks

## At a glance

- **What it is.** How every Compute step is held at scale (Suo, 561,947 cells, in three engines, on shared memory
  and on handed-over buffers): its time to the price the page said before it, its memory to the model's count, and
  its frames where the page draws on a GPU; the budgets this machine was measured against; and the acceptance
  walks of waves 3 and 4 that run the methods as a person or an agent does. The budgets belong to this machine and
  are recorded, not tested. They are not limits of the product. What was asked of
  Compute, with the evidence for each item and what still waits, is {ref}`compute-record-done-means`.
- **Where it lives.** `tests/browser/compute-scale.spec.mjs`, run only in the set of tests run alone, with
  `tests/browser/helpers/compute-run-measure.mjs` (`timeHeldToPrice`). The walks are `compute-workflow-refine.spec` (workflow 3) and `agent-workflow4.spec` (workflow 4),
  with helpers in `tests/browser/helpers/` (`compute-run-measure.mjs`, `suo-sample.mjs`).
- **What binds it.** A price is within a factor of 2 of the run, or, said "up to", never under it, and what it says most runs take is within the factor; its memory is
  never under what the model counts, and the count is within the planner's room. Times are held to prices by the
  scale spec alone, never by a walk; the seconds are recorded, not judged. Where the page draws on a GPU, its
  longest frame is under 50 ms during any run. A budget in the tables below was about 1.6 times a measured time: the
  prototypes' for the first wave's rows, the median of three runs alone in a fresh browser for the Prepare rows.
- **Numbers now.** The tables of the first part: each row's budget with the median it was set from, as measured.
- **Related.** The frame bar, the GPU the scale spec draws on, and the one Suo opener are in
  {doc}`06_frames`. The price is in {doc}`11_run_queue_and_price`.

(compute-record-budgets)=
## The budgets, and what was measured against them

The scale bar is that dataset at full size, in three engines, on a page that
shares memory with its workers and on one that does not. They are budgets of
this machine, what `compute-scale.spec` measured (which no hosted runner runs, and
which runs only in the set of tests run alone,
{doc}`../38_decisions_testing_and_hosted_runners/03_hosted_runners_and_engines`), not limits of the product:
the spec holds each time to its price, not to these numbers. Seconds; Chromium / Firefox / WebKit.

The first wave's rows were set from prototypes of each kernel measured on
2026-11-12, at about 1.6 times the prototype's time, to hold the noise of a
busy machine and a cold page:

| Step | Shared memory, budget | Handed-over buffers, budget |
| --- | --- | --- |
| Neighbors, `n_neighbors` 15 | 6 / 8 / 6 | 8 / 14 / 14 |
| UMAP in 2 dimensions, 300 epochs | 55 / 65 / 40 | 85 / 110 / 60 |
| Leiden, resolution 1, 2 iterations | 20 / 13 / 12 | 20 / 13 / 12 |
| The chain: neighbors, UMAP, Leiden | 75 / 85 / 55 | 115 / 135 / 85 |
| The model's count for a step's computations | within the planner's room, never over the price | the same |
| The page's longest frame during any run | 50 ms | 50 ms |
| The price said before a run | the run's time within a factor of 2 (an "up to" price: never under it, and what it says most runs take within the factor); its memory never under the count, under twice it | the same |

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

The trajectory's rows are set by the same rule as Prepare's, from Run to the
result landed, reading and storing included: 1.6 times the median of three
runs alone in Chromium on shared memory, rounded up (`compute-scale.spec` "Suo,
shared: the trajectory on the graph the first run made", 2026-11-24, load at
start 6.7 to 8.9). The graph is the one the first run made (neighbors and a
UMAP, then Leiden); DPT's root is the earliest HSC_MPP cell, PAGA groups the
Leiden clusters, Palantir finds its terminal states (1,182 waypoints, 5 states)
and gene trends follow its five fates over every gene. Firefox's and WebKit's
rows are 1.6 times the median of three runs alone at the wave's gate (round
r2, 2026-12-02, load 3 to 11 through the runs), rounded up; the three runs of
each step differ by under 1 %. On handed-over buffers the rows are set by the same
rule in Chromium (`compute-scale.spec` "Suo, handed: the trajectory on the graph the
first run made", 2026-12-10, load at start 1.5 to 5.5, 1.5 to 8.3 through the runs;
the three runs of each step within 8 %; Palantir's three runs at a load of 5.5 to 6.9
at start, in a window whose files are kept on the disk,
{ref}`compute-record-trajectory-numerics`, Known limits). Firefox's and WebKit's
handed rows are set at the next gate. Seconds, the median in brackets:

| Step | Chromium shared | Firefox shared | WebKit shared | Chromium handed |
| --- | --- | --- | --- | --- |
| Diffusion map (15 components) | **21** (12.98) | **22** (13.74) | **16** (9.38) | **30** (18.50) |
| DPT | **2** (1.08) | **2** (0.95) | **2** (1.13) | **2** (1.05) |
| PAGA | **1** (0.55) | **2** (0.65) | **1** (0.59) | **1** (0.50) |
| The chain: neighbors, UMAP, Leiden, diffusion map, DPT, PAGA | **123** (76.41) | **97** (60.23) | **79** (49.16) | **166** (103.18) |
| What the spectral start adds to a UMAP (one epoch from each start) | **11** (6.64) | **11** (6.66) | **10** (5.87) | **15** (9.05) |
| Palantir, its diffusion maps kept | **29** (18.07) | **27** (16.85) | **26** (16.24) | **52** (32.43) |
| Palantir with its diffusion maps made first | **64** (39.68) | **58** (36.17) | **49** (30.25) | **100** (62.44) |
| Gene trends, 5 lineages, 5,103 genes | **6** (3.31) | **8** (4.44) | **9** (5.09) | **7** (3.81) |

Palantir's count is the largest on shared memory, 2.86 GiB (its waypoints' distances held),
under the 3 GiB bar since its first part opens alone and the graph is laid out
by a step of its own; the price was within 0.82 to 1.69 times the time of every
run, and no frame passed 16.7 ms
({ref}`compute-record-trajectory-numerics`, Measurements). Handed over, Palantir
counts 6.96 GiB on 8 workers and the diffusion map 5.39 GiB, both over the then 5 GiB bar:
every member holds the eigen solver's blocks, and Palantir's own buffers, whole (the class of
{doc}`05_engine_and_worker_gang`, Known limits). Palantir's first price is a ceiling, up to
about 122 s in each run; every other handed step's price was within 0.80 to 1.40 times
its time. Palantir's landing holds the page's thread 52 to 96 ms in each of five runs:
the history list measures a row's height and forces a layout of 68 ms there
({doc}`06_frames`).

The embeddings' rows are set by the same rule, from Run to the result landed:
1.6 times the median of three runs alone in Chromium on shared memory, rounded
up (`compute-scale.spec` "Suo, shared: the embeddings", 2026-12-03, load at
start 4.9 to 7.4 and 4.9 to 25.7 through the runs; the three runs of each step
within 10 %). t-SNE runs from Suo's mapped 24-column latent space (`scanvi`)
with its own neighbors made first (91 a cell, for a perplexity of 30), then a
second t-SNE under a name of its own reads them again. The data mapping's graph
is set to none first, since the file's graph records no latent space: neighbors
(15 a cell) are made from the mapped latent space, and ForceAtlas2 lays them out
from that latent's principal components, 500 iterations at θ 0.7, in 2 and then
3 dimensions. The density runs on the stored 2D and 3D UMAPs, over every cell and
by its 69 cell types, on a grid of 5 points to a kernel width. Firefox's and
WebKit's rows are set by the same rule from three runs alone each at the wave's
gate (2026-12-04, load 5.5 to 18.3 through the runs; the three runs of each step
within 6 %, the density's rows under a second within 0.06 s). Seconds, the median
in brackets:

| Step | Chromium shared | Firefox shared | WebKit shared |
| --- | --- | --- | --- |
| t-SNE with its neighbors made first | **113** (70.04) | **114** (70.98) | **87** (53.95) |
| t-SNE reading its neighbors again | **87** (54.01) | **93** (57.59) | **78** (48.37) |
| ForceAtlas2 in 2D | **109** (67.72) | **113** (70.14) | **82** (51.13) |
| ForceAtlas2 in 3D | **228** (142.23) | **250** (155.81) | **163** (101.33) |
| Density in 2D, every cell | **1** (0.22) | **1** (0.32) | **1** (0.36) |
| Density in 2D, by cell type | **1** (0.36) | **1** (0.43) | **1** (0.48) |
| Density in 3D, every cell | **1** (0.43) | **1** (0.57) | **2** (0.71) |
| Density in 3D, by cell type | **6** (3.26) | **9** (5.08) | **12** (7.47) |

t-SNE's count is the largest, 2.45 GiB with its neighbors made first and 2.31
GiB reading them, under the 3 GiB bar; ForceAtlas2's is 0.46 GiB in 2D and 0.50
GiB in 3D, the density's at most 0.12 GiB. No frame passed 17 ms but the
density's by cell type, 33 ms. The price over the time, every run: t-SNE with
its neighbors made first 0.86 to 0.87 (priced from the programs' stated rates),
reading them 1.03 to 1.04; ForceAtlas2 0.93 to 1.02 in 2D and 0.52 to 0.54 in 3D
(0.92 since its walks' visits are counted in 3D too, 2026-12-09, {ref}`compute-record-embeddings`);
the density 0.92 to 1.48; the price of memory 1.00 to 1.31 of what the model
counted (read at each change of the model, so a part held briefly is counted).
ForceAtlas2 in 3D takes twice its 2D time on these neighbors. On the file's own
graph (12,558,296 entries), laid out from its mapped `scanvi` (24 columns) since
a stored graph with no record takes the mapped latent, ForceAtlas2 in 3D took
498 s (priced 282 s, 1.77 times) and UMAP in 3D 252 s (priced 145 s, 1.74
times), at a load of 4.1 to 15.9: no budget is set from them. Before, both read
the file's 2-column `X_pca` and a 3D PCA start was refused
({ref}`compute-record-run`).

On handed-over buffers the embeddings' rows are set by the same rule in Chromium
(2026-12-10; ForceAtlas2 and the density at a load of 5.1 to 5.4 at start, 5.0 to 9.5
through the runs; t-SNE at 4.0 to 5.7 at start, its first run driving the machine into
swap of its own, to a load of 51, so its median does not rest on that run; the three
runs of each step within 9 %). Run again on the final code, every handed embedding row
held, each within 1 % of these. Seconds, the median in brackets:

| Step | Chromium handed |
| --- | --- |
| t-SNE with its neighbors made first | **297** (185.47) |
| t-SNE reading its neighbors again | **229** (142.68) |
| ForceAtlas2 in 2D | **122** (76.15) |
| ForceAtlas2 in 3D | **261** (162.91) |
| Density in 2D, every cell | **1** (0.22) |
| Density in 2D, by cell type | **1** (0.51) |
| Density in 3D, every cell | **1** (0.45) |
| Density in 3D, by cell type | **7** (3.87) |

Handed over, t-SNE counts 7.58 GiB with its neighbors made first and 6.56 GiB reading
them, on 3 workers, over the then 5 GiB bar (the diffusion map's class); ForceAtlas2 2.13 GiB
in 2D and 2.45 in 3D, the density at most 0.71. The price over the time: t-SNE 0.87 to
1.04, ForceAtlas2 1.03 to 1.05 in 2D and 0.84 to 0.85 in 3D, the density 0.85 to 1.34.

Firefox's and WebKit's handed rows of the trajectory and the embeddings are set by the same rule, 1.6 times the
median of the runs alone at the second gate of wave 5 (2026-12-11 and 12), leaving out a run on battery, one the disk
guard stopped and one under another project's CPU-bound jobs where clean runs existed; t-SNE from two runs each.
Seconds, Firefox / WebKit: the diffusion map 53 / 30, DPT 2 / 3, PAGA 2 / 2, the chain 193 / 119, the spectral start
24 / 18, Palantir 55 / 48 and with its diffusion maps made first 134 / 96, gene trends 9 / 9; t-SNE with its neighbors
made first 787 / 540 and reading them 611 / 391, ForceAtlas2 186 / 118 in 2D and 429 / 243 in 3D, the density 1 / 1,
2 / 2, 2 / 2 and 14 / 17. Firefox plans these on one worker ({doc}`05_engine_and_worker_gang`). The save into a folder
has no row in either: it runs only where a page may write a folder.

Wave 3's rows (clustering and scores, quality and the graph tools, the save into
a folder) are set by the same rule on both transports: 1.6 times the median of
three runs alone in Chromium, rounded up, from Run to the result landed (a
step's own time where the run makes its neighbors first: those are a row of
their own), or the plan's earlier budget where it also holds every run, the
lower of the two (`compute-scale.spec`'s wave 3 tests, 2026-12-05,
one-minute load 2.3 to 9.5 through the runs). They run on the machine's ten
cores, Chromium drawing on its GPU, and the frame bar is held on the page's
main-thread frames ({ref}`compute-record-workflow-refine`). Firefox's and
WebKit's rows are set at the wave's gate (below). Seconds, the median in brackets:

| Step | Chromium shared | Chromium handed |
| --- | --- | --- |
| Leiden's ladder of 8 resolutions | **23** (14.21) | **24** (14.51) |
| The cut's search on Mid erythroid (55,096 cells; both ladders) | **5** (3.53) | **5** (4.34) |
| The cut's step (Leiden restricted, shown) | **4** (2.40) | **5** (2.52) |
| A module score of 100 genes | **4** (2.26) | **4** (2.35) |
| The mean, median or mean z-score of 100 genes | **1** (0.14–0.16) | **1** (0.15–0.19) |
| UCell of 100 genes | **5** (2.86) | **6** (3.15) |
| The dendrogram of 69 cell types on `scanvi` | **1** (0.24) | **1** (0.28) |
| Doublets by `sample_ID` (25 samples, every step) | **311** (194.12) | **511** (319.11) |
| Layout quality's neighbors (15, in the latent space) | **8** (4.82) | **10** (6.17) |
| Layout quality, one layout (2D, Split) | **2** (0.79) | **2** (1.00) |
| Layout quality, two layouts (2D against 3D, Split) | **5** (2.73) | **5** (2.99) |
| Label purity of `cell_type` | **3** (1.50) | **3** (1.63) |
| Label propagation of `cell_type`, Mid erythroid unlabeled (11 steps) | **10** (5.88) | **14** (8.63) |
| Label propagation at its most steps (α 0.99, 30) | **21** (12.93) | **26** (17.26) |
| Labeling agreement of `cell_type` with `LVL2` | **1** (0.06) | **1** (0.08) |
| Batch mixing's neighbors (91) | **31** (19.27) | **59** (36.64) |
| Batch mixing (`sample_ID` with `cell_type`) | **7** (5.36) | **7** (5.30) |
| Condition enrichment's neighbors (31) | **12** (7.18) | **16** (9.40) |
| Condition enrichment (`sex` by `sample_ID`, edgeR's QL test) | **11** (6.42) | **11** (6.71) |
| A save into the folder (a graph, a layout, a column) | **5** (4.26) | **5** (4.71) |

Firefox's and WebKit's rows are set by the same rule from three runs alone each at the wave's gate
(2026-12-06 and 07, one-minute load 4.3 to 39.6 through the runs; Firefox's handed condition enrichment from three
runs of its own test once doublets were a test of their own). The save into a folder is Chromium's alone. Handed
over, Firefox and WebKit plan from the memory they assume, so doublets and batch mixing's neighbors run on fewer
workers there than in Chromium. Seconds, the median in brackets:

| Step | Firefox shared | Firefox handed | WebKit shared | WebKit handed |
| --- | --- | --- | --- | --- |
| Leiden's ladder of 8 resolutions | **22** (13.52) | **26** (15.72) | **20** (12.31) | **22** (13.36) |
| The cut's search on Mid erythroid (55,096 cells; both ladders) | **6** (3.60) | **9** (5.28) | **7** (4.08) | **7** (4.24) |
| The cut's step (Leiden restricted, shown) | **4** (2.01) | **4** (2.24) | **4** (2.40) | **4** (2.46) |
| A module score of 100 genes | **6** (3.66) | **7** (4.00) | **8** (4.45) | **8** (4.57) |
| The mean of 100 genes | **1** (0.21) | **1** (0.22) | **1** (0.21) | **1** (0.24) |
| The median of 100 genes | **1** (0.23) | **1** (0.26) | **1** (0.33) | **1** (0.33) |
| The mean z-score of 100 genes | **1** (0.25) | **1** (0.23) | **1** (0.26) | **1** (0.24) |
| UCell of 100 genes | **9** (5.18) | **9** (5.59) | **9** (5.16) | **10** (5.80) |
| The dendrogram of 69 cell types on `scanvi` | **1** (0.37) | **1** (0.43) | **2** (1.08) | **1** (0.44) |
| Doublets by `sample_ID` (25 samples, every step) | **346** (216.15) | **1093** (682.99) | **325** (203.09) | **823** (513.77) |
| Layout quality's neighbors (15, in the latent space) | **10** (5.72) | **14** (8.57) | **8** (4.71) | **12** (7.00) |
| Layout quality, one layout (2D, Split) | **2** (0.98) | **3** (1.86) | **2** (0.78) | **2** (1.20) |
| Layout quality, two layouts (2D against 3D, Split) | **6** (3.54) | **8** (4.73) | **5** (3.08) | **8** (4.63) |
| Label purity of `cell_type` | **3** (1.84) | **4** (2.05) | **3** (1.81) | **4** (1.96) |
| Label propagation of `cell_type`, Mid erythroid unlabeled (11 steps) | **11** (6.66) | **20** (12.16) | **10** (6.23) | **16** (9.73) |
| Label propagation at its most steps (α 0.99, 30) | **23** (13.87) | **43** (26.72) | **20** (12.30) | **35** (21.29) |
| Labeling agreement of `cell_type` with `LVL2` | **1** (0.09) | **1** (0.12) | **1** (0.09) | **1** (0.13) |
| Batch mixing's neighbors (91) | **36** (22.49) | **192** (119.92) | **30** (18.69) | **162** (100.84) |
| Batch mixing (`sample_ID` with `cell_type`) | **13** (7.61) | **15** (9.25) | **11** (6.49) | **12** (6.97) |
| Condition enrichment's neighbors (31) | **14** (8.48) | **18** (10.76) | **12** (7.08) | **16** (9.98) |
| Condition enrichment (`sex` by `sample_ID`, edgeR's QL test) | **11** (6.64) | **13** (7.51) | **14** (8.39) | **16** (9.40) |

The scrub over the ladder (dragged across and back, then the arrow keys) is a
frame row only: no main-thread frame over 50 ms, its frames 17 to 33 ms
apart. The cut's step lands with no main-thread frame over 50 ms either (its
longest 17 ms on both transports, 2026-12-05, alone, load 7.3 to 8.7): the
colours carried onto its new categories were first converted to OKLab again
at each comparison, about 300 ms at Suo's 69 types, and are now converted once
a batch ({ref}`compute-record-clustering-scores`). The cell cycle is refused at Suo (its lists find too few genes) and has
no row. At this gate the counted memory was held to a bar (3 GiB shared, 5 GiB handed); it held on every
row but four handed ones, and the first price was within a factor of 2 of the time on every row;
each miss has its cause, none of them a limit of an engine. The bar is gone since ("Memory over 5 GiB" below):

- *Handed over, batch mixing's neighbors count 7.48 GiB, over 5 GiB, by design*: each
  handed member holds every buffer but a pair's partner, its own parts of owned state and a
  graph held by rows whole ({doc}`05_engine_and_worker_gang`). Label propagation (3.86 GiB) and condition
  enrichment (4.93) are under the bar since 2026-12-09. Earlier ({doc}`ledger`): 6.51,
  7.86 and 5.05 GiB.

Label propagation at Suo on handed-over buffers, three runs alone (2026-12-10, load 3.2
to 6.0 at start, 2.9 to 9.3 through the runs): 11 steps 6.73 to 6.79 s (budget 14), 30
steps 15.03 to 15.16 s (budget 26); priced up to 12.64 s and 15.21 to 15.30 s, 1.86 to
1.88 and 1.01 times the time; 3.85 GiB counted on 8 workers; no main-thread frame over
50 ms in any run.

**Doublets, priced before their genes are chosen** (2026-12-10, alone, on mains power).
The first run of a recipe is priced as a ceiling ({doc}`11_run_queue_and_price`), the row
runs the recipe twice, and the first run is recorded and judged before its repeat starts:

| Doublets | First run: priced up to → took | Memory up to / counted | Repeat: priced → took | Frames over 50 ms |
| --- | --- | --- | --- | --- |
| Chromium, handed | 467 → 325.7 s | 8.14 / 4.92 GiB | 327 → 325.0 s | none |
| Chromium, shared | 226 → 200.5 s | 1.98 / 1.06 GiB | 201 → 197.5 s | none |
| Firefox, handed (three rows) | 1,379 to 1,380 → 689.0 to 692.8 s | 3.95 / 3.43 GiB | 713 to 718 → 1,127.8 to 1,134.6 s | 75 and 58 ms in one row |
| WebKit, handed (two rows) | 1,379 → 537.3 and 538.0 s | 3.95 / 3.43 GiB | 549 and 624 → 708.1 and 780.0 s | 62 to 188 ms in each |

Every first run passes. Firefox's repeats go over their budget (1,093 s) by its driver:
without Playwright the same browser took 539 then 537 s, and WebKit 550 then 544 s, where
through the drivers the wait between requests grows (Firefox 4 to 16–17 ms) with the
host as fast ({doc}`06_frames`, What is the engines' and the driver's). Chromium's
repeat takes the time of its first run. WebKit's frames come as the second part's gang
first writes its 3.4 GB ({doc}`06_frames`). Under other work (a load to 35) the shared first
run took 318 s against 226 priced up to; on a quiet machine the ceiling holds with a
margin of 1.13 there.

Labeling agreement is first priced at 1.53 to 1.72 times its time shared
(95 to 97 ms for 56 to 63) and 1.41 to 1.48 handed (107 to 110 for 72 to 78;
three runs each, 2026-12-06, alone, load 3.3 to 13 and once to 26): 5
to 6 times at first, then 2.1 to 2.3. Of a run that short most of the price
is parts every run has, and three of them were priced from the heavier runs
before it: a fill beside the step's own stream (Doublets' pass order) is no
longer measured, an action's own time is kept by kind of run (agreement's
own is 4 to 6 ms, not the 36 to 64 of the methods before it), and a sizing
is noted without its wait for a field the page did not hold yet (the price's
first sizing waited 46 ms for `LVL2`, which the run then reads held)
({ref}`compute-record-run`).

Leiden's ladder is first priced at 0.72 of its time on both transports (10.8 s
for 15.07 s shared, 14.93 s handed; 0.48 to 0.50 before): `iterate` is stated
for one worker alone and slowed by each other rung beside it
({ref}`compute-record-clustering-scores`). Handed over, doublets' first run
holds no main-thread frame over 50 ms (60 to 94 ms before, in each of three
runs since): a planning works each stream's shares out once, in arrays kept
through the blocks, and a run's ticket is priced once
({ref}`compute-record-engine`).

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

## Workflows 1 and 2, and the embeddings' walk

### What it does now

#### Workflow 1 as an acceptance walk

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
  each file holds each computed step to its price (within twice it, or under an "up to" price), timed from Run to
  the landing on the cores the run may use; it compares times, so it is tagged
  alone and runs only on a machine running nothing else
  (`CELLUCID_BROWSER_SET=alone`, {doc}`../14_testing_ci_and_release_process`),
  never in CI.

#### Workflow 2: the acceptance walk on Pancreas

**What it does.** `tests/browser/compute-workflow-trajectory.spec.mjs` walks
the Pancreas trajectory tutorial as a person does, in each engine, on the
sample opened from the datasets checkout's catalog (served from memory, with
its published preset): the 2D UMAP, colored by `clusters`; DPT from the
earliest Ductal cell, named without a pointer, which computes the diffusion
map first; the same root picked on the plot after a drag that turns the view
and picks nothing, run again beside the first (Keep both) with values equal to
the first's, byte for byte; Palantir from the same root with Alpha, Beta,
Delta and Epsilon named, which computes Palantir's diffusion maps first, then
left to find its terminal states; PAGA by the clusters drawn by Show when
done, its threshold moved to 0.1 (one step), the edges it draws counted and an
SVG exported from the Figure export panel; gene trends of every gene along the
diffusion pseudotime (one lineage) and along Palantir's pseudotime in each
fate; the velocity check; the session and the AnnData copy saved; scanpy
reading the copy and both packages applying the session. A second test checks,
on the file stored in priority order, that each diagnostic draws a group of
its own cells (QC flags per cluster, DPT's pseudotime by group, Palantir's
fates by group); a third walks the trajectory through an agent's tools with a
`view.picture` of each result; a fourth, tagged alone, holds each step to
its price by the scale spec's rule (`timeHeldToPrice`).

**Decisions.**
- *One family, no second harness.* The row run priced and timed, the values
  read by original position, the session saved and the price rule are in
  `tests/browser/helpers/compute-workflow.mjs`; both workflow specs use it.
- *Every bar from a reference or a decision.* The root (561), the cells not
  reached (2), the clusters' order, PAGA's edges at each threshold and
  Palantir's own shares come from the trajectory references
  (`tests/fixtures/compute/trajectory-reference/`); the velocity bars (0.61,
  0.66) are held in one place (`tests/helpers/velocity-check.mjs`
  `VELOCITY_BARS`) that the validation tests, the walk and the tutorial's
  contract read.
- *The velocity check is on the values the page reads*, by original position
  (`cells.values`, the UMAP and its velocity as columns of `obsm`), checked in
  Node by the references' own check; what a diagnostic draws is held beside
  it, so a diagnostic's defect is told apart from a pseudotime's.
- *The gene choice.* The sample keeps only the 3,753 genes its source selected
  as highly variable and stores no selection column, so the walk follows every
  gene (Only the selected genes off), as the tutorial says; the method's
  default (a selection computed first) is walked by the rows' specs.
- *The tutorial is held by a contract* (`tests/compute-tutorial-contract.test.mjs`):
  its bold results are numbers the references hold, its scanpy and Palantir
  lines are lines Compute answers that ran on Pancreas (`method-lines.json`)
  or the lines the walk runs on the copy (`tests/helpers/pancreas-trajectory.mjs`),
  and each call of a notebook's viewer names an action and its parameters.

**Measured** (the walk, 2026-12-01, the same numbers in Chromium, Firefox and
WebKit; load 9 to 28):
- the root: cell 561, scanpy's; 2 cells not reached; the picked root's
  pseudotime equal to the named root's, byte for byte; Palantir's root on its
  own diffusion maps 92, Palantir's own early cell;
- the velocity check on the values the page reads: DPT 0.6372 of 3,669 cells
  (scanpy's from the same root 0.6372; bar 0.61), Palantir 0.7492 of 3,696
  cells (Palantir's own 0.750 to 0.755; bar 0.66); the clusters in order for
  both; each endocrine type's cells led by its own fate;
- the entropy of the fates by cluster: Ductal 1.31, Ngn3 low and high EP 1.31,
  Pre-endocrine 1.30, Epsilon 1.20, Beta 1.05, Delta 0.97, Alpha 0.96;
- PAGA: 8 groups · 10 of 14 edges at 0.10, the reference's counts; the
  figure's SVG the same groups and edges;
- gene trends: Neurog3 peaks at 0.375 of the pseudotime and Ins2 at 0.995 in
  every lineage (0.455 and 0.945 along DPT); each lineage's 20 strongest genes
  beside Palantir's 20 widest trends: Alpha 10, Beta 14, Delta 11, Epsilon 6
  (said, not held: the trends differ by design);
- scanpy on the copy: `sc.tl.dpt` from the written `iroot` and `X_diffmap`
  within 7.9e-8 of the app's (0.66 of a float32's last place at 1), infinity
  where the app's column has no value; `sc.pl.paga` at the written places;
- cellucid-python's apply onto the sample read by anndata equals the copy on
  every element; cellucid-r's onto a SingleCellExperiment and a Seurat object
  writes the values Python writes, byte for byte (25 elements), the PAGA
  included, the diffusion map as `DiffusionMap` (SCE) and `diffmap` (Seurat).

**What the walk found, now fixed.** A diagnostic's groups were read in the
store's order on a priority-ordered file, so Pseudotime by group and Fates by
group misplaced the clusters on Pancreas (`readHandoff` dropped a piece's rows:
{ref}`compute-record-mounted`); Palantir left to find its terminal states
failed at its landing when Show when done colored by an entropy that is NaN
throughout ({ref}`compute-record-run`); the Pseudotime select was cut off at
the sidebar's narrowest with a long computed key (the "Computed" heading,
{ref}`compute-record-trajectory-page`); Palantir's price was three to four times under its time at Pancreas's
size ({ref}`compute-record-trajectory-numerics`). Every check of the walk is
hard, in the three engines.

#### The embeddings' acceptance walk on Pancreas

`compute-workflow-embeddings.spec` walks the three methods on Pancreas as a
person does, in Chromium, Firefox and WebKit: t-SNE from the Neighbors and
embeddings row (its 91 neighbours made first, the row saying "First neighbors"
before Run); PAGA by the clusters, then ForceAtlas2 started from it; the density
by cluster on each; the view colored by a density and exported as SVG (a point a
cell, the colorbar named by the field); undo back past a density step and redo
(nothing runs, the same bytes, no step added); and the steps replayed on 4% of
Suo's cells (22,478) from the State panel, the report offering `cell_type` for
the missing `clusters`, every step then applied. Its bars, each from a
reference: t-SNE's exact KL under openTSNE's affinities and its kept share, the
bars of `compute-validation-tsne` (1.33197 against 1.35145; 0.42065 against
0.41917), the summary's kept share equal to it; ForceAtlas2 from PAGA with every
cell placed, each cluster started at the place PAGA's `pos` gives it (8 groups,
none laid out again) and settled; the density by cluster against the exact
density of the layout's own values (scipy's rule written in the spec, which
matches the references' scipy fixture on Pancreas to 3.0·10⁻⁸), within the
by-group bars. At 4 grid points a width, Delta on the t-SNE gave ρ 0.999300; at
5 every cluster of both layouts passes (Delta 0.99979). The spec opens its
samples through `helpers/datasets-host.mjs` `skipWithoutSample`, as every spec
that opens a sample of the catalog does: a missing sample is a skip on a
machine without it and a failure where siblings are required
(`CELLUCID_REQUIRE_SIBLINGS=1`), and CI's `viewers` job checks every sample of
`SAMPLES` out and runs every such spec (`browser-workflow-sharding-contract`
and `ci-sibling-checkouts-contract` derive both lists). On the walk's 2 workers
(Chromium, after the fresh-page rates) t-SNE with its neighbours took 21.9 s
(priced 18.2 s), ForceAtlas2 from PAGA 1.8 s (priced 1.9 s); before them the
same runs were priced 39.0 s and 10.7 s.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-18 | Workflow 1's price bar is a test of its own, tagged alone | Its walk is held in CI in every engine; the price is a machine's time and is compared only on a machine running nothing else | Comparing the walk's times in CI |

### Measurements that justify it

**Workflow 1** (Chromium, the machine's own ten cores, a fresh browser):
synthetic — 95 cells flagged, equal to the reference's; ARI 1 (bar 1); subspace
≥ 0.9999; Python and R apply equal. PBMC — 1,204 flagged, equal to the
reference's; 4,000 of 4,000 genes shared; ARI 0.805 against a bar of 0.743 (the
reference's Louvain spread); the six canonical populations' markers in their
clusters' top 20; PCA's first variance ratio 0.1393 against ARPACK's 0.13928;
Python and R apply equal.

**The tutorial quotes the reference.** The counts-to-clusters tutorial
({doc}`../../h_analysis/16_tutorial_counts_to_clusters`) walks workflow 1 on the
PBMC and quotes as its results (in bold) only numbers the reference chain holds:
the file's size, the cells each flag marks and keeps, the medians and the
thresholds back from the log1p and logit scales the rule works on, the genes
selected and the first component's share of the variance.
`tests/compute-tutorial-contract.test.mjs` reads the page and fails on a bold
number the reference does not hold. A number of one run that no test holds (the
clusters Leiden found, 24 in the walk where the reference's Louvain labels have
22; a gene family's size) is not quoted.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| Workflow 1 | `tests/fixtures/compute/`, `tests/browser/fixtures/compute-counts*.h5ad` | browser `compute-workflow-counts.spec`; `compute-tutorial-contract` (the tutorial's numbers against the reference) |
| Workflow 2 | `tests/browser/helpers/compute-workflow.mjs`, `tests/helpers/velocity-check.mjs` (`VELOCITY_BARS`), `tests/helpers/pancreas-trajectory.mjs`; the trajectory references `tests/fixtures/compute/trajectory-reference/` | browser `compute-workflow-trajectory.spec`; `compute-tutorial-contract` |
| The embeddings' acceptance walk | `tests/browser/helpers/compute-workflow.mjs`, `tests/browser/helpers/datasets-host.mjs` (`SAMPLES`, `skipWithoutSample`) | browser `compute-workflow-embeddings.spec`; `browser-workflow-sharding-contract`, `ci-sibling-checkouts-contract` |

(compute-record-workflow-refine)=
## Workflow 3 at full size, and wave 3's scale rows

Wave 3's exit: refining an atlas on Suo at full size, walked as a person walks it in three engines, and the scale
rows that hold every wave 3 method at Suo to this machine's budgets. The budgets themselves are in
{ref}`compute-record-budgets`. It stands on {ref}`compute-record-clustering-scores` (the cut),
{ref}`compute-record-quality-graph-tools` (doublets) and {ref}`compute-record-in-place` (the save into the folder).

### What it does now

#### Workflow 3

`tests/browser/compute-workflow-refine.spec.mjs` walks Suo (561,947 cells) colored by `cell_type` in its stored 2-D
UMAP: Draw on the plot, a Cut across a cell type along a line computed to split it (`cutCluster`), its split
`leiden_R` colored; doublets by `sample_ID` from the Prepare row (25 samples, each on its own), each sample's rate read
from `compute.result` with `by` and from the score distribution.
Then the dataset is saved with that state:

- **Chromium** opens Suo from its Zarr folder (the private file system, through the interface a folder of this
  computer has: automation cannot grant a real folder's read-write permission) and saves into it; the question lists
  what the save adds (`obs/leiden_R`, `obs/doublet_score`, `obs/predicted_doublet`, `uns/scrublet` among them) and
  replaces nothing, and the browser's permission is asked once, in the click. The folder is then copied out: every
  file of the folder's own keeps its bytes but the documents a save into it rewrites; anndata reads it with and
  without its consolidated metadata, every column cell by cell as the page computed it; scanpy draws `leiden_R` and
  `doublet_score` on the 2-D UMAP (`sc.pl.embedding(basis='umap_2d', …)`) and the scores by sample
  (`sc.pl.scrublet_score_distribution`, a row a sample). The session, shared with every value before the save,
  is applied by cellucid-python to the store as the datasets checkout holds it, and by cellucid-r to the same cells
  as a SingleCellExperiment and as a Seurat object, each embedding the reduction its key is written as (the latent
  `scanvi` as `scanvi`, which cellucid-r reads for the session under the key the session names); each must write the
  values the folder holds. Then a second cut,
  on the refinement, and a second save: it adds nothing and replaces only what the first wrote (`obs/leiden_R`,
  `uns/leiden_R`, `uns/leiden_R_colors`).
- **Firefox and WebKit** open Suo by its link: the Save dialog's Into the folder is off, its description the
  browser's reason; the `.zarr.zip` copy is read by anndata cell by cell and drawn by scanpy.

The walk runs on the cores the run may use. Doublets search every simulated cell's neighbours in each sample: on the test
device's default four cores (a pool of two) that alone took over ten minutes at Suo; on the machine's ten, 5.2 to
5.5 minutes in the walk. A cut found its split in the first types tried (one miss at most), and doublets called 168
of the 561,947 cells, a threshold found in all 25 samples, the same in three engines.

#### The scale rows

`compute-scale.spec.mjs` holds wave 3's methods at Suo, four tests a transport: the ladder and its scrub, the cut's
search and step, a gene score of 100 genes in each flavour, the dendrogram; doublets, a test of their own; layout quality (one layout, two),
purity, propagation (its usual α, and at α 0.99 its most steps, which the "up to" price is of), agreement, batch mixing
and condition enrichment, each with its own neighbours made first; the save into the folder of a graph, a layout and
a column. Each row holds its time to its first price (`timeHeldToPrice`), its memory price
never under the count and the count within the planner's room, and, where the page draws on a GPU, its main-thread
frames under 50 ms. The cut's sides are a planted line made in the page
from the stored 2-D UMAP (Mid erythroid's centroid, across its principal axis, a band of 10% of its 5-95% extent each
side: 2,856 and 3,574 cells), so the search's work is the same in every run, whatever the view.

### Decisions and why

- **Times are held by the scale spec alone.** The workflow logs its doublets' time: a walk is not run alone, and a
  time held under another job's load would be a flaky bar.
- **An "up to" price is held both ways only against a run of its most work**; a run the data stopped sooner is held
  under it, and to the time the line said most runs take, where it says one. One function holds both judges, the scale spec's and the workflow walks'
  (`compute-run-measure.mjs` `timeHeldToPrice`): a run did its most work when its outcome says it did not converge
  (label spreading, Palantir's refinements; the others have no data-decided work). Propagation at its usual α
  (11 steps, converged) is priced at its 30 and held under it; at α 0.99 it runs its 30 and is held within 2×. The
  ceiling of a run of its most work is the time at the measured rate, with no margin: at the second gate, under other
  projects' work on the machine, Chromium's handed run took 18.69 s against 17.14 s up to, and 15.38 s against 15.57
  on a quiet machine. Workflow 2's Palantir, priced up to 2,851 to 2,928 ms and converged in 1,169 to 1,522 ms, is a
  ceiling and holds.
- **Memory over 5 GiB.** No fixed bar: the model's count is held never over the price and within the room the planner
  had (`measureRun`'s `roomBytes`: 8 GiB in Chromium, 4 GiB in Firefox and WebKit, which report no device memory). A
  count over 5 GiB is reasonable when the price is honest, the run fits without swapping and the size follows from the
  data: batch mixing's 7.48 GiB (each member reads the k = 91 lists of a round anywhere; no swap on a quiet run). The
  diffusion map's 5.39 GiB, t-SNE's 7.58 and Palantir's 6.96 hold copies (the graph as made beside its ordered copy;
  `neighbor-graph-weights`' outputs whole in every member), recorded as known regressions with their fix.
- **t-SNE's test has 25 minutes.** Firefox plans its handed runs on one worker: the test took 878 and 885 s when it
  finished and stopped at 15 minutes in three runs at the second gate; WebKit took 578 to 703 s, Chromium 346 s.
- **Doublets are a test of their own.** Handed over in Firefox, timed through its driver, doublets alone take 680 to 694 s
  (priced 920 to 949 s): with the quality rows after them the test passed its 15 minutes in each of three runs at the
  gate, in condition enrichment, so that row was never measured there.
- **The cut's row uses a planted line**, not the gesture's: the line a walk draws depends on the view, and with it the
  search's work; the walks hold the gesture.
- **Every timed spec sets the cores the run may use** (`os.availableParallelism()`: a Slurm job's or a container's
  cores, never the whole node's), so a price is never held on the test device's four (a pool of two), nor on a
  cluster node's every core with a few to run on: the scale spec, the never-blocking spec and the workflow walks.

### Measurements that justify it

Every row, run, load, price ratio, counted memory and frame is in {ref}`compute-record-budgets` (three runs alone a
row on each transport, Chromium, 2026-12-05). Workflow 3 in each engine, not alone (load 5 to 35): Chromium 8 to 10
minutes (doublets 5.2 to 5.5), WebKit 10.5 and 12.2 (doublets 8.5 and 9.7), Firefox 15.0 and 15.4 (doublets 11.6 and
12.7).

### Known limits and open items

- The miss of the scale rows that is left, traced to its cause ({ref}`compute-record-budgets`): the handed memory of batch
  mixing's neighbours (each handed member holds every buffer but a pair's partner, its own parts of owned state and a
  graph held by rows whole). The
  ladder's first price (half its time), handed doublets' first-run frames (60 to 94 ms) and agreement's first price
  (2.1 to 2.3 times its time, now 1.4 to 1.7) are fixed.
- Firefox's and WebKit's wave 3 budgets were set at the gate from three runs alone each ({ref}`compute-record-budgets`).
  There, the older scale rows held in Chromium on the GPU and on main-thread frames; Firefox's and WebKit's misses are
  the known ones (the WebKit list of {doc}`06_frames`, Firefox's handed PCA price through its driver, and then ForceAtlas2 in 3D's
  price in Firefox, stated again since from Chromium's runs and not yet measured there). WebKit's shared dendrogram and mean z-score took about 0.8 s more in 3 of 10 runs, each right after the
  frame rule raised the gang's workers on shared memory: the start of the added workers, which the price does not
  hold.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| Workflow 3 | `tests/browser/helpers/suo-sample.mjs`, `helpers/private-folder.mjs`, `helpers/drawing-gestures.mjs` (`cutCluster`), `helpers/compute-workflow.mjs` | browser `compute-workflow-refine.spec` (three engines; CI `viewers`, `suo`) |
| The scale rows | `tests/browser/helpers/compute-run-measure.mjs` (`watchFrames`, `runMeasured`), `scripts/lib/browser-launch.mjs` | browser `compute-scale.spec` (alone set), `compute-run-measure-contract` |
| The viewer job's parts | `.github/workflows/test.yml` (`viewers`: `specs`, `files` and `suo`, each in thirds) | `browser-workflow-sharding-contract` |

(compute-record-workflow-agent-atlas)=
## Workflow 4: an agent clusters an atlas and shows it

Wave 4's exit for lane C: the chat's agent runs a standard clustering on its own, shows what it made as figures of its
reply, and those figures live on as a person keeps, exports, shares, applies and replays the work. It stands on the
pictures and figure cards (part 32), the session's `figure` chunk and the export (part 32), the connector's card (part
32) and the three writers' applies.

### What it does now

#### The scripted walk

`tests/browser/agent-workflow4.spec.mjs` opens He (71,650 cells) from the datasets checkout as a host serves it, with
the device's real cores, and asks the chat "Cluster this atlas from its scVI latent, find each cluster's markers and
how the clusters connect; show me." The model is the scripted provider, written as a small state machine over the
turn's own results: neighbors of `scvi`; the graph it made (`obsp['neighbors_2_connectivities']`, read from the
result's `arrays`) named for UMAP, Leiden and PAGA; the clustering's column (from Leiden's result) as Marker genes'
Group by and PAGA's groups; PAGA's element (`uns/paga`) as the diagnostic's target; the figure ids from the Cellucid
notes after each picture. Nothing a result gives is written into the script. Where the device's measured speed makes a
step heavy work, the spec answers the confirm card as a person does ("This chat"); on this machine's ten cores no
step of He's chain is priced over ten seconds, on the test device's default four UMAP is (about 25 s), so the spec
does not count the questions.

The walk holds, in each engine:

1. the nine calls in order, none refused; one step a change (seven: `compute.neighbors`, `compute.umap`,
   `compute.leiden`, `analysis.markers.set`, `analysis.run`, `compute.paga`, `setting.set`), each the agent's, of the
   one turn; the graph of every column of the stored latent (its width read from the store); Leiden's clusters, marker
   rows, PAGA of every cluster with at least one edge;
2. two cards (`f1` the view, `f2` PAGA's connectivity, drawn of groups), each "After step 7" with its picture drawn;
3. the person recolors by `cell_type` in Coloring & filtering: the view's card "Of step 7 · changed since", the
   diagnostic's still "After step 7" (compared at its own result); Show step 7 brings the view's back;
4. a reload: the transcript kept holds both recipes and no picture (no `data:` URI, no PNG or JPEG signature in
   base64); the view's card draws again; the diagnostic's draws again or, when it asked before the page had made PAGA
   again, says "Not made here" and Make draws it;
5. the export: a ZIP of `conversation.md` (two image lines, no `figure:` address, no `data:`) and `figures/f1.jpg`,
   `figures/f2.jpg`, each decoded at its recipe's size and not blank;
6. shared with Conversations, Results Include and Intermediates Include: the file reads back two `figure` chunks
   (`image/jpeg`); another browser context opens He and the file and shows both pictures. Shared with Results Compute
   on open: the other context shows the conversation and both pictures from the file before it computes any result
   again, and keeps them shown while it computes every result again (the layout shown, the clusters colored by, the
   PAGA drawn on the view): each make the load starts finds the history `loading` and both cards showing the file's
   picture (the history's `loading` event and the compute queue's `started`, recorded in the page); the diagnostic's
   card is "After step 7" once it has;
7. the AnnData copy (History ⋯ › Save AnnData with this state…) and the Include session applied by cellucid-python to
   He as anndata reads it (back in its original order) and by cellucid-r to the same cells as a SingleCellExperiment
   and as a Seurat object (every stored embedding a reduction, the stored graph a graph): `obsp` connectivities and
   distances (entries by row then column), `obsm['X_umap_2']`, `obs['leiden']` (labels and category order) and
   `uns['paga']['connectivities']` equal to the copy's in Python, and R's bytes equal to Python's; Python reads the
   session's two figures (`conversations()[…]['figures']`) and the apply writes every computed row;
8. the history saved in this browser as Steps only, Garcia (219,731 cells) opened, and the plan replayed there
   (`history.replay`): every step applied, neighbors of Garcia's own `scvi` (its cells), its UMAP, Leiden, Marker genes,
   PAGA of its own clusters (as many groups as clusters, edges joining them).

#### The live run

`tests/browser/live-agents/workflow4.spec.mjs` sends the same message to Claude Haiku, Sonnet and Opus 5.5 (never
Fable), one model a run, the key routed in flight by `live-harness.mjs` (never in the page). It is judged on behaviour:
the turn ends with no error and a reply; every step of the turn is the agent's; a `compute_neighbors` of `scvi` that
answered; neighbors, UMAP, Leiden and PAGA results ready; Marker genes run; among the figures the reply names at least
one of a view and one of a diagnostic, each shown as a card; every figure id named is one the chat gave. A model that
does not reach the cards fails the run: that is a finding written down, not a run repeated. `openLiveChat` takes the
dataset's address (`url`), so a live spec opens any dataset.

**The runs (2026-12-08, once each).** Every model ran the chain asked for (neighbors of `scvi`, Leiden, Marker genes,
PAGA; none computed a UMAP, He storing its own), every step its own, every figure id it named one the chat gave, and
showed the view as a card; **none pictured a diagnostic** (`analysis_picture` with a result), so each run failed the
spec's "a diagnostic shown as a card". Haiku 5.5: 14 model calls, $0.025 (it also duplicated the clusters' field and
renamed its 22 categories with guesses, unasked); Sonnet 5.5: 11 calls, $0.55; Opus 5.5: 16 calls, $1.10. The chat's
instructions then said "Show the pictures that make your point" and nothing of `analysis_picture` for a computed
result's plots, nor that a computed graph is followed only when shown or named. A first Haiku run met a defect of the
spec (it held an embedding computed, which the message does not ask), and the spec now records every finding of its
one run (soft checks, what the model did printed first).

**After the instruction lines (2026-12-08, once each, Anthropic).** The chat and the connector now say that a computed
result's plots and an analysis's plot are pictured with `analysis_picture`, and every surface that a method left to
Automatic reads the data mapping's graph, so an agent names the graph it made (`app/agent/instructions.js`). Run again
once per model as the verification of those lines ($1.81): every model ran Leiden and PAGA on the graph it computed
(before: the file's own graph for two of them); Opus 5.5 showed a view, an analysis and a diagnostic card (17 calls,
$1.17: the spec passes); Haiku 5.5 (13 calls, $0.036) showed the view only, Sonnet 5.5 (12 calls, $0.61) pictured the
markers analysis and named only a view. That Haiku and Sonnet show no diagnostic card is the wave's finding, written
down, not retried.

### Decisions and why

- **The script names the graph it made.** A computed graph becomes the data mapping's only when none is mapped or with
  `show` (`compute/landing.js`); He stores a graph, so UMAP, Leiden and PAGA with no `graph` follow the file's
  `connectivities`, not the scVI graph the person asked for (the first run of the walk showed it: PAGA's note "The
  neighbor graph has no distances beside it", Leiden 23 clusters on the stored graph, 22 on the scVI graph). An agent
  that reads its results names the graph, as the instructions now say. The graph's own outcome says it too, in `notes`:
  which graph the next steps read, and how to have them read this one. In a script written as scanpy's is
  (neighbors, then UMAP) nothing else would, before the UMAP is seen to be of the old graph.
- **One test, in order.** Each part stands on the one before it (the reload on the chain, the share on the reload's
  state, the replay on the history); the whole walk takes about two minutes in Chromium on this machine, so it is one
  test, not a serial chain of files.
- **Make after the reload is either path.** The page makes the results its restored state needs (the layout, the
  clusters, PAGA for its graph on the view) while the card asks for its picture; which comes first is the machine's.
  Both end "After step 7" with the picture drawn; the walk says which path it took (Firefox and WebKit: "Not made
  here", then Make).
- **The conversation shows before the results are made again.** A load put its file's head back whole before it read
  the rest of the file, where the conversations and the pictures are, so a share computed on open showed its chat only
  once every left-out result was made again: more than the walk's minute on a Xeon 6248R node of the server, whose
  gate run failed there. The rest is read as soon as the head asks for heavy work (`heavy`, a result made again from
  its recipe), and the histories, their conversations and the pictures are shown before that work starts
  (`history.js` `readSaved`, {doc}`../10_sessions_persistence_and_serialization`); a load whose head asks for none
  reads the rest once the head is back, as before, so no load is slower. Nothing shown is then refused: the rest is
  checked whole first, and a load stopped during the work puts back the histories there were.
- **Make draws when the values are here already.** The page had made PAGA by the time the person clicked Make, so
  `compute.make` was refused `already-made` and the card read "Could not draw" (the first runs of the walk). Make's end
  is the values here: the card takes that refusal as done and draws (`figure-card.js`); `agent-figure-cards.spec.mjs`
  holds it (the result made in Computed first, then the card's Make), failing before and passing after.
- **`compute_make` is not reached in workflow 4.** The plan had a share computed on open show "As shared · Make to
  redraw" and the agent make PAGA. The page computes on open every result the state shown needs, and in this chain
  that is all four, so the card is of its step by itself. `compute_make` and the card's Make stay held by
  `agent-figure-cards.spec.mjs` (a diagnostic of a result no state needs) and `compute-history-contract`.
- **The packages' sides compare with each other and with the copy**, as workflow 2 and 3 do: Python against the copy
  the browser wrote, R's bytes against Python's, so a difference is named by element.

### Measurements that justify it

On this machine (M1 Pro, ten cores, the load another project keeps at 6 to 15), the whole walk, with the packages'
applies and the replay on Garcia: Chromium 1.7 min (load 6.8–10.7), Firefox 2.3 min (12.5–9.4), WebKit 2.1 min
(10.3–14.6). He's chain from the question to the reply took about 21 s in Chromium. cellucid-r's apply of the session
to a SingleCellExperiment or a Seurat object of He: 7.6 to 9.4 s each. The same numbers in every engine: on He 22
Leiden clusters of the scVI graph, PAGA 22 groups and 159 edges at 0.01; on Garcia 18 clusters, 18 groups, 133 edges.
Each figure's picture in the share: 50 KB (the view, 930 × 540) and 32 KB (the connectivity, 800 × 600), JPEG.

### Tried and reverted

- **Make refused as `already-made` read as a failure.** The first runs of the walk had the page make PAGA before the
  person clicked Make; the card read "Could not draw". Make's end is the values here, so the card takes that refusal as
  done and draws.
- **A waiting card placed again on every history event only.** It stayed "Not made here" after the page made its
  values with no step; it now waits on the computed data's mounts ({ref}`compute-record-pictures-cards`).

### Known limits and open items

- Haiku 5.5 and Sonnet 5.5 show no diagnostic card in the live run after the instruction lines (Opus 5.5 does). A
  stronger line is the review's to propose; any further live run is the owner's word (cost).
- A model can still leave `graph` unset against the instructions and cluster the file's own graph; the scripted walk
  names it.
- On this machine's ten cores no step of He's chain is priced over ten seconds, so the walk's confirm cards are
  answered where they come and not counted.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The scripted walk | `tests/browser/agent-workflow4.spec.mjs` (He, then Garcia), `tests/browser/helpers/datasets-host.mjs` | the spec itself, in three engines |
| The live run | `tests/browser/live-agents/workflow4.spec.mjs`, `live-harness.mjs` (`openLiveChat`) | run by hand, once per model (`npm run test:live-agents`) |
| The instruction lines | `app/agent/instructions.js` | `agent-bridge`, `compute-methods-contract` (the methods named) |
| The card's Make, the mounts | `app/agent/chat/figure-card.js`, `app/compute/computed-data.js` (`subscribe`) | `agent-figure-cards.spec` |
| The load's order: the conversation before the results made again | `app/history/history.js` (`readSaved`), `app/session/session-serializer.js` (`received`) | `history-v2-core` (a load's order), `history-autosave`, the walk's share computed on open |

(compute-record-done-means)=
## Done means: what was asked of Compute, and what holds it

What Compute was asked to be when it is done, item by item, with the evidence that would fail if the item broke. The last
whole run is wave 5's gate (2026-12-12): every suite of every repository and every spec in three engines whole in its
first round; the fix rounds' specs and the smoke specs in three engines in its second; the contract suite, the docs
build, pytest's core and every scale row and price walk alone in three engines, on the final tree, in its third. The
states, as of 2026-12-12:

- **Held**: its evidence ran in that gate and passed, but for what the row names. It runs again in the next whole run.

| Asked | What holds it | State |
| --- | --- | --- |
| Workflow 1: counts to clusters, from a raw 10x file | `compute-workflow-counts.spec` on planted counts and the 10k PBMCs, saved, read by scanpy and applied by both packages | Held |
| Workflow 2: a trajectory on Pancreas | `compute-workflow-trajectory.spec`: a root named and clicked, Palantir's fates, PAGA drawn and exported, gene trends, checked against the stored velocity; an agent's walk of the same | Held |
| Workflow 3: refine Suo at full size and save into its folder | `compute-workflow-refine.spec`: the cut, doublets by sample, the save (into the folder in Chromium, a copy elsewhere), scanpy and both packages reading it | Held, with two limits: automation cannot grant write permission on a real folder, so that check is by hand; and "read by Seurat" is the AnnData read into R by anndataR as an `.h5ad` and turned into a Seurat object (anndataR 1.2.3 leaves out the arrays of the Zarr format 2 stores Cellucid writes), or the session applied to a Seurat object of the same cells, since Seurat itself reads no AnnData |
| Workflow 4: an agent does it, shown as live figures | `agent-workflow4.spec` with a scripted model: on He, reopened, exported, shared, applied in Python and R and replayed on Garcia | Held. The live walk (`tests/browser/live-agents/workflow4.spec.mjs`, run by hand in Chromium) passed once on each of Haiku, Sonnet and Opus 5.5 on 2026-12-12: each computed neighbors, Leiden and PAGA, ran its methods on the graph it had computed, and showed a view card and a diagnostic card |
| The scale bar, measured in three engines | `compute-scale.spec` (each time held to its price), `compute-never-blocking.spec` | Held where a row exists, but for the rows red by design (Known limits of this page, {doc}`05_engine_and_worker_gang` and {doc}`06_frames`): handed over, the diffusion map, t-SNE and Palantir hold copies handed over (batch mixing's count over 5 GiB is reasonable); Firefox's and WebKit's handed `layoutQualityTwo` is priced under its count; Firefox's handed doublets repeat goes over its budget through the driver; WebKit's frames during handed doublets, Palantir's landing frame in Chromium, and pictures over 50 ms in Firefox and WebKit ({doc}`21_pictures_and_figure_cards`). The trajectory and the embeddings on handed-over buffers hold in Chromium and Firefox; in WebKit their prices and memory hold, and their frames over 50 ms fall with its content process's memory pressure ({doc}`06_frames`). Safari itself is timed by hand: the engine here is Playwright's WebKit. Ten million cells (the prototypes' kernels, {doc}`04_neighbor_search`): Firefox 445 s and Chromium at 50 dimensions 529 s; WebKit loses its page at 10 million near 9.1 GB and holds 7.5 million in 251 s |
| The prices are tests | the scale spec's `timeHeldToPrice`; each step held to its price in the workflow specs' alone runs; `compute-run-contract` | Held for every row that exists, the handed rows of the trajectory and the embeddings among them, each run alone in three engines; the rows red by design are in the row above |
| Every method validated for correctness and quality | a `compute-validation-<method>` test for each of the 28 methods, required by `compute-methods-contract` | Held for all 28 |
| The same result in every engine, at any number of workers, on both transports | the `compute-determinism-*` specs and `scripts/compare-determinism.mjs` | Held on one processor and operating system; another is not run |
| Covered by tests that fail when something is missing | `compute-methods-contract`, `compute-registry-contract` | Held; every format, method and structure has a round-trip case |
| After a long day, memory and storage where the rules say | `compute-long-day.spec`, `kept-catalog-bounds` | Held |
| Nothing that worked before is broken | every suite of every repository, in three engines | Held: every suite whole in the gate's first round, whose only red was the wave's own and was fixed (an empty stream asked for no slots; the options form keeps what a person has open; a check R cannot run reads "not run"); the fixes' specs and the smoke specs again in three engines in its second round. What stays red is in each page's Known limits. The specs run whole again on the final tree before a push |
| The docs, both packages, the changelogs and the shared files agree with the code | `sync-shared-files.mjs --check`, the version sweep, the docs contract tests and the `-W` build | Held: the shared files' check, the version sweep (`VERDICT: OK`), the docs contract tests and the `-W` build ran at the gate; the changelogs and READMEs are written |

The requirements under them:

| Asked | What holds it | State |
| --- | --- | --- |
| A computed array is first class: color, filter, legends, the mapping, views, overlays, figures, agents, history, sessions, AnnData, Python and R | the `compute-first-class*` specs, and a row of their matrix for every structure | Held |
| The existing analyses run on it, differential expression between sub-clusters among them | the same walks ({doc}`19_clustering_and_scores`) | Held, with differential expression between two computed sub-clusters |
| The families of methods asked for; diagnostics a parameter needs; doublets never scored across pooled samples | `METHODS`, each method's `diagnostics`, `compute-validation-scrublet` | Held |
| A scanpy function that writes `obs`, `var`, `obsm`, `obsp` or `uns` is offered unless excluded | the registry, compared with scanpy 1.11.5: size factors are offered now; `tl.marker_gene_overlap` writes nothing, and the record of `tl.filter_rank_genes_groups` cannot be written by anndata, so both are left out ({doc}`15_prepare_methods`). Options scanpy has and Compute does not (DPT's branchings, other metrics and Gaussian weights, other graph layouts) are documented differences | Held |
| The best method with each difference documented; own implementations, on the CPU | the generated method reference; no runtime dependency, `module-layers-contract` | Held |
| Shared memory and handed-over buffers, one algorithm; isolation proven safe | the determinism specs on both; `cross-origin-isolation.spec`, `code-cache.spec` | Held; the live site is isolated only once it is published so |
| No caps, priced before it starts, offering a smaller scope; a share never costs more than a larger one | `compute-run-contract`, `compute-methods-contract`, `compute-status-line.spec` ({doc}`11_run_queue_and_price`) | Held, with the offer of a smaller scope |
| A stored latent space first; the missing steps named, priced and run by one Run; every scope | `compute-resolve-contract`, `compute-history-contract` | Held |
| A result is a cache of its recipe, in storage, removed least used first and made again; seen and cleared in Session › Stored; sized from the browser's quota | `computed-store.spec`, `computed-store-contract`, `kept-stores-dialog.spec` | Held |
| Session files carry finals as values and intermediates as recipes | `computed-session.spec`, `history-share-results.spec` | Held |
| scanpy's keys, the file's own never overwritten; saving into the folder writes only what is new | `compute-registry-contract`, `anndata-in-place.spec`, `anndata-in-place-contract` | Held, the real folder by hand |
| The written AnnData proven by a round-trip matrix; Python and R apply as the browser's copy does | the golden histories and {ref}`compute-record-round-trip` | Held: the goldens, and the matrix in the web app's, Python's and R's suites |
| A notebook pushes an embedding or a graph | `compute-pushes.spec`, `compute-pushes-contract` | Held |
| The history: undone, redone, branched, replayed, described, out of date | `compute-history-contract`, `history-golden-fixture` | Held |
| A row a family and a Computed list, compact, in the background with Cancel | `compute-rows.spec`, `compute-status-line.spec`, `compute-never-blocking.spec` | Held |
| A root by clicking a cell; Leiden by drawing, replayed with no gesture | `compute-cell-pick.spec`, `compute-gestures.spec` | Held |
| PAGA over the embedding, offered only when the dataset has one; figures draw what the screen shows | `paga-overlay.spec`, `figure-export-multiview-parity.spec` | Held, with its absence when the dataset has no embedding |
| Computed arrays in the data mapping | the first-class walks; cellucid-python's data-mapping contract | Held |
| What a person can do, an agent can do; results read as numbers and as pictures; a lean tool list | `compute-methods-contract`, `analysis-picture.spec`, `compute-tools-budget` | Held, but for the pictures over the frame bar ({doc}`21_pictures_and_figure_cards`, Known limits) |
| Live figure cards in the chat and through a connector | `agent-figure-cards.spec`, `relay-view-app.spec` | Held; the connector's card shows once the relay is published |
| Opening is no slower as stored data grows | `kept-catalog-bounds`, `host-pace.spec` | Held by the calls counted; an opening with much kept data was not timed |
| Density ink | `ink-passes.spec`, `ink-look.spec`, `figure-export.spec` ({doc}`../28_decisions_rendering_layers`, {doc}`../36_decisions_figure_export`) | Held |
| No feature state in a link; versions together; the tutorials are the four workflows | `url-state-exact-contract`, the version sweep | Held; the tutorials were read against the interface's words and the specs that walk them, not walked by hand |

## Tests and tooling

### What it does now

- **The full type check covers what Compute added.** `scripts/check-types.mjs`
  `FULLY_CHECKED` lists every module Compute added (96 folders
  and modules with the app's others; 54 on 2026-12-03, from 30), so a diagnostic
  in one fails `npm run check`. The four diagnostics found first were each a type that said something untrue, fixed where
  it was untrue: `parseObsmColumnKey` takes a `Map` (its `instanceof Map` test
  would have treated a `ReadonlyMap` as a list); a `uns` leaf is a list of
  numbers when it is a typed array (`isNumberList`), not whenever
  `ArrayBuffer.isView` holds, which a `DataView` passes; PAGA's
  `[row, column, weight]` entries are typed as triples; and
  `ConnectivityLines.slabs` may be a list as well as an async iterable (every
  reader walks it with `for await`, and a PAGA record's single slab and a dense
  matrix in `graph-lines.js` hand a list), the slab named once
  (`ConnectivitySlab`).
- **CI reads the dataset folders its validation tests read.** The folders a
  test may read are one list, `tests/helpers/dataset-folder.mjs`
  `DATASET_FOLDERS` (Pancreas, `cellucid-datasets/anndata/pancreas.zarr`). The
  Node job's sparse checkout of `cellucid-datasets` holds each of them, and
  `ci-sibling-checkouts-contract` compares the two, so a test that starts
  reading another folder fails until the job checks it out. A test reads one
  through `datasetReader(t, name)` (or `skipAbsentDataset(t, name)`), which
  asks whether the folder itself is there and skips through
  `skipAbsentSibling`, a failure where siblings are required. Before, the job
  checked out only the catalog, the session presets and two scripts: with
  `CELLUCID_REQUIRE_SIBLINGS=1` the 11 tests that read Pancreas died with
  `ENOENT`, and five skipped with a raw `t.skip`.
- **One home for the validation tests' readers, references and statistics.**
  `tests/helpers/dataset-folder.mjs` (a folder on disk as a person picks it,
  `pickedDisk`; a dataset folder open in a reader; what a computation is handed
  of it, `readGraph`, `readRows`, `readCodes`, `readPass`,
  `readVelocityInputs`), `tests/helpers/compute-reads.mjs` (`openReader`,
  `sourceReader`), `tests/helpers/trajectory-reference.mjs` (`referenceArray`,
  `referenceGraph`), `tests/helpers/statistics.mjs` (Pearson's and Spearman's
  correlations over the places both hold a number, and the sine of the largest
  principal angle between two subspaces) and `tests/helpers/palantir-inline.mjs`
  (Palantir's two methods in the test's thread). Six copies of the folder walk,
  two of the matrix pass and eight of the reference loader are gone. The
  statistics helper imports no module of the app, so a measure shares no
  defect with what it measures: its eigenvalue is a small Jacobi of its own.
  The UMAP spectral start's subspace sine was the largest residual of
  umap-learn's basis vectors off Cellucid's span, a lower bound of the largest
  principal angle's sine; it is now the exact sine. The diffusion map's took
  normalised cosines between columns, exact only for orthonormal columns; it
  now orthonormalises first. Every bar holds as before (the diffusion map
  10⁻⁴, UMAP's spectral start 10⁻³, Palantir's diffusion maps within the black
  box's spread).
- **Gene trends along Cellucid's own Palantir.**
  `compute-validation-gene-trends` runs Cellucid's Palantir on Pancreas (its
  diffusion maps of the stored principal components, from the earliest Ductal
  cell, the four endocrine types named), then gene trends along its
  pseudotime and fates, with the checks Palantir's own run is held to: each
  lineage's hormone leads at its end (Gcg, Ins2, Sst, Ghrl), and Neurog3 peaks
  before Ins2 in the Beta lineage and before Gcg in the Alpha lineage. One
  function holds both runs, so the two cannot drift apart.
- **Tests assert facts, not sentences.** The validation tests of DPT, the
  diffusion map, PAGA, Palantir and Palantir's diffusion maps, and the replay
  test of cells and versions, held whole sentences of a note, a refusal, a
  step's line or a replay's reason. They hold the facts: a refusal's code and
  its facts (and that its words name them), a note's count and the number it
  opens with, a line's root, category, field and count, a replay's dataset
  name, a label's category and field and that it names no cell. The words
  belong to the method, and the method lines to
  `compute-method-lines-contract`.
- **A cancel test holds its run, not the run's length.** `compute-rows.spec`'s
  `holdRead(page, read, {step})` holds an adapter method until the walk lets it
  through, with `step` only while the running step is that method. The tests of a run
  under way hold UMAP's claim in the computed store, so the run lasts as long as the
  walk needs and its neighbors step has always landed. Before, 400,000 epochs kept the
  run under way, and under load in Firefox it could end before Cancel.
- **A test on a virtual clock waits for a promise of a phase that passes.** The sparse
  index's test of a cancellation during its second pass waited for the phase by a real
  1 ms poll while the reads ran on the virtual clock, which moves whenever the process is
  idle: the pass could end first (2 of 40 runs), or the poll miss the phase and hang. It
  waits for `onSecondPass`, said before the pass's first read (40 of 40 at load 27 to 34).

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | The folders a test may read are one list held to CI's checkout | A test that read a folder CI did not check out died with `ENOENT` where siblings are required | A raw `t.skip` |
| 2026-12-03 | The statistics a validation measures with import nothing from the app | A measure must share no defect with what it measures | Reusing the product's solver |
| 2026-12-03 | Tests hold a refusal's code and facts, a note's numbers, a line's parts, never whole sentences | Words belong to the method; a test of a sentence fails on a rewording and passes a wrong number in the same words | |

### Measurements that justify it

**Gene trends along Cellucid's own Palantir** (Pancreas, one run): the peaks
of Neurog3, Ins2 and Gcg along Cellucid's Palantir are Alpha 0.363 / 0.862 /
0.938, Beta 0.365 / 0.995 / 0.885, Delta 0.365 / 0.861 / 0.825, Epsilon 0.366 /
0.735 / 0.063; along Palantir's own run, Alpha 0.363 / 0.881 / 0.938, Beta
0.365 / 0.995 / 0.905, Delta 0.365 / 0.798 / 0.816, Epsilon 0.365 / 0.733 /
0.063.

**The statistics helper against closed forms**: a planted angle θ from 10⁻⁶
to π/2 gives sin θ (10⁻⁴ and above to 7 digits; 10⁻⁶ within 0.1%), and random
8-column subspaces give the same sine as the copy it replaced to 7 digits.

### Known limits and open items

- The full type check covers every module Compute added; other modules of the app
  stay outside its list until they are clean.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| Tests and tooling | `scripts/check-types.mjs` (`FULLY_CHECKED`); `tests/helpers/dataset-folder.mjs`, `compute-reads.mjs`, `trajectory-reference.mjs`, `statistics.mjs`, `palantir-inline.mjs` | `ci-sibling-checkouts-contract`, the `compute-validation-*` files |
