# Decision record: Compute, t-SNE, ForceAtlas2 and the embedding density

## At a glance

- **What it is.** Three methods of the Neighbors and embeddings row: t-SNE (`tl.tsne`, openTSNE's FFT layout on its own
  neighbours, ⌊3·perplexity⌋ + 1 a cell), ForceAtlas2 (`tl.draw_graph`, written from the paper, its repulsion summed on
  the space tree), and the embedding density (`tl.embedding_density`, a binned estimate computed by blocks); the
  perplexity kernel, the layouts' shared start, and the references they are validated against.
- **Where it lives.** `app/compute/methods/` and `app/compute/kernels/` (`tsne.js`, `draw-graph.js`,
  `embedding-density.js`, `layout-start.js`); `numerics/programs/` (`tsne-layout.js`, `grid-convolution.js`,
  `forceatlas2.js`, `space-tree.js`, `embedding-density.js`, `kept-share.js`), `numerics/perplexity.js`; the
  references `scripts/generate-embedding-reference.py`. Tests: `compute-validation-tsne`,
  `compute-validation-draw-graph`, `compute-validation-embedding-density`, `numerics-tsne`, `numerics-forceatlas2`.
- **What binds it.** t-SNE's neighbours are a neighbors step of their own (`tsne_neighbors`), made first and reused;
  t-SNE takes openTSNE's learning rate and momentum; ForceAtlas2's bar is `fa2_modified`'s exact-repulsion run less
  two standard deviations, and its default θ (0.7) the largest that meets it; `fa2_modified` (GPL) is run as a black
  box, never read or copied (each 2026-12-03).
- **Numbers now.** On Pancreas t-SNE's exact KL is 1.33197 against openTSNE's bar of 1.35145, its kept share 0.42065
  against 0.41917; ForceAtlas2's bar is 0.25896.
- **Related.** The neighbour search at many neighbours that t-SNE reads: {doc}`04_neighbor_search`. The FFT, the
  convolution on a grid and the space tree: {doc}`03_numeric_library`. The embeddings' acceptance walk:
  {doc}`02_budgets_and_acceptance`.

(compute-record-embeddings)=
## The embeddings: t-SNE, ForceAtlas2 and the embedding density

Three methods of the Neighbors and embeddings row, scanpy's `tl.tsne`,
`tl.draw_graph` (ForceAtlas2) and `tl.embedding_density`, and the numerics
behind them: t-SNE's affinities and the neighbour search at many neighbours,
the t-SNE layout, the ForceAtlas2 layout, and the density. They stand on the
pieces of {ref}`compute-record-embeddings-groundwork` (the FFT and the
convolution on a grid, the space tree, the references and what was measured
before the code).

### What it does now

#### t-SNE, the method

`tsne` (`app/compute/methods/tsne.js`, `kernels/tsne.js`) lays a latent
space's cells out in two dimensions, scanpy's `tl.tsne`, by FIt-SNE (Linderman
et al. 2019) with openTSNE 1.0.4's optimiser and defaults (Kobak and Berens
2019): a start from the latent's first two principal components scaled to a
spread of 10⁻⁴, 250 iterations exaggerated by 12 then 500, momentum 0.8 in
both phases, a learning rate of the placed cells over the exaggeration in
each phase (`learning_rate` null: openTSNE's `auto`). It writes
`obsm['X_tsne']` and scanpy's record `uns['tsne'] = {params}` (`perplexity`,
`early_exaggeration`, `learning_rate`, `metric`, `use_rep`; with a name, both
under it). Two dimensions only.

Its chain: the latent's columns and its start (`latent-start`), openTSNE's
affinities P on its own neighbours' distances (`neighbor-graph-weights`, at
the perplexity the cells hold), P laid out in the graph's locality order
(`graph-order`, `ordered-graph`), the layout (`tsne-layout`), and the kept
share: the layout's 15 nearest cells of each cell, found exactly through the
space tree (`layout-neighbors`, {ref}`compute-record-quality-graph-tools`), and
`kept-share` against each cell's 15 nearest in its neighbours' distances. Its
recipe keeps `kept_neighbors` and records no search of the layout, and its seed
is null at every size: the start is the latent's principal components and the
layout's nearest are exact, so t-SNE draws nothing; the Seed option seeds its
own neighbours' search alone.

**Its own neighbours** (`makes.sets`). A made-first input handed its maker
options only as they were (`pass`: the cells). t-SNE's neighbours need
options derived from its own and from the scope: `n_neighbors =
max(2, min(cells, ⌊3·perplexity⌋ + 1))` and `key_added = 'tsne_neighbors'`.
The registry has `makes.sets(params, cells)`, the maker's options a method
sets; `use_rep`, `n_pcs` and `random_state` are handed on as they are. A
graph whose maker's options are set is never the mapped graph: Automatic reads
the file's own element under the key the maker writes at those options (a
saved AnnData's `tsne_neighbors`) only where its record
(`uns['tsne_neighbors']['params']`) says it was made as the run would make it:
of every cell (the run's scope), at the same `n_neighbors`, latent (the
record's `use_rep`, else scanpy's `X_pca`, against the asked or Automatic
latent), columns (`n_pcs`) and, for an approximate search, seed
(`resolve.js` `ownGraphOf`, `ownGraphDiffers`). Otherwise the plan is refused
(`unusable`) before anything is computed, in words that say what the file's
were made with, what is asked, and what to do: name them under Neighbors to
read them as they are, or compute neighbors under a name of one's own and name
those. The file's key is not taken over, since a key the dataset holds is
never replaced (`keys.js`), and a numbered name would be a second naming rule
beside that one. A record that cannot be read is no match. With no such file
graph, Automatic plans the maker with those options, and the plan finds what
is there by its recipe. A neighbors result of the same recipe here is read again (the plan's
`reuse`); one of other options (another perplexity, latent, seed or scope) is
a new recipe under the same keys, made in its place. So "kept and reused when
only the layout's options change" is the plan's own identity rule, with
nothing of t-SNE in the resolver. Only a graph input may set options: it is
the one kind whose Automatic is found by the key its maker writes. They write
`obsp['tsne_neighbors_distances']`, `obsp['tsne_neighbors_connectivities']`
and `uns['tsne_neighbors']`; the key is not `tsne`, which scanpy's t-SNE
writes its record under. They are never the dataset's graph, as scanpy's
`tl.tsne` keeps none: what a method makes for its own use is under a name of
its own (the registry requires `makes.sets` to set `key_added`, and collects
those names, `methods/index.js` `isOwnResult`), and `landing.js` `lands` never
maps such a graph, whether the mapping names none or the result is shown, on
every landing (a run, a replay, a restored session). Its row still offers
**Use as graph**. Before, on a dataset with no graph mapped, t-SNE's 91
neighbours landed first and became the dataset's graph, and every later
Automatic graph read them (ForceAtlas2 in 3D at Suo then took 164 s, where it took
74 on its own 15 neighbors in that build; today's time is below, in Measurements).

A graph named outright is read as it is; it must have distances beside it
(`no-distances`). A graph of fewer neighbours than the perplexity reads is
read as stored. The summary counts the cells whose search for `β` ran out by
its cause, each with a note: fewer neighbours than the perplexity
(`cells_few_neighbors`), or more neighbours tied at the nearest distance than
the perplexity, copies of a cell (`cells_tied_nearest`).

**Few cells.** openTSNE's rule (`openTSNE/affinity.py`): the neighbours read
are `k = min(cells − 1, ⌊3·perplexity⌋)` (`perplexityNeighbors`, the cell
counted once more), and the perplexity is lowered to `k / 3` only where it is
more than `k` (`perplexityOn`): 25 cells take 8, 40 cells keep 30, and at 30
every scope of 31 cells or more keeps it. The recipe records the perplexity
used (`perplexity_used`); the summary (`perplexity_lowered`), a note and the
step's label say it. A perplexity under a third reads no neighbour (`k = 0`)
and is refused (`no-neighbors-read`); one cell is refused (`too-few-cells`).
This is a rule of the method, not a limit.

**The grid's room.** The layout's buffers hold `boxesMost` boxes an axis, and
the grid follows the layout's span. The room (its powers by det-math's `pow`: it decides `grid_remade`, which the
summary keeps) is `gridRoom(cells, n_iter) =
max(50, ⌈1.5 × 125 × (cells/3,696)^0.11 × √(n_iter/500)⌉)`, rounded up to a
length of 2, 3 and 5: the spans at 500 iterations after the exaggerated ones
(Pancreas 125 boxes, Suo's first 50,000 cells 192, Suo 216) grow about as the
cells to the 0.11 and as the root of the iterations, here with half as much
again. The iterations are in the rule because `n_iter` is an option. It is in
no recipe: no byte depends on it. A layout that outgrows it is refused by its
program (`tsne-grid`, the boxes needed and the iteration) and made again by the
run with room for twice the boxes needed (`kernel.roomFor`, `run.js` `roomOf`),
the asked run and a result made again from its recipe alike. The remade layout
has the same bytes up to the refused iteration, which then fits, so a further
refusal is at a later iteration: the run repeats until it fits, and ends. The
summary counts the remakes (`grid_remade`) and a note says so. The price counts
the room's memory (the convolution's buffers, about 1,584 × boxesMost² bytes)
and prices the convolution at the grid the layout is expected to reach
(`boxesPriced`: the exaggerated iterations at the fewest boxes, then growing as
the root of the iterations to the rule's span without its margin).

**The kept share** ("the share of each cell's 15 nearest latent neighbours
kept") is computed in the run, not on the page: the exact search of the layout
and `numerics/programs/kept-share.js`, whose sums are whole numbers, so the same
bytes on any gang. The latent's 15 nearest are read from the neighbours'
distances (90 a cell by default), so the share is of the neighbours the layout
was made from.

The summary: the cells placed, the iterations, the perplexity used, the final
KL divergence (estimated as openTSNE estimates it, with the interpolated Z), the
kept share, the cells not placed, the cells whose perplexity's search ran out
by cause,
the grid's boxes, the remakes, and the divergence every 50 iterations
(`kl_by_iteration`), which the diagnostic **KL divergence by iteration** draws
(`diagnostics.js` `by-iteration`).

#### t-SNE's affinities: the perplexity kernel

`numerics/programs/neighbor-weights.js` has a fourth row of its kernel table,
`perplexity`: t-SNE's joint affinities P as openTSNE computes them
(`joint_probabilities_nn`, BSD-3, read; written from van der Maaten and
Hinton 2008 and van der Maaten 2014). A cell's conditional `p_j|i ∝ exp(−β
d²)` over its neighbours, `β` so that the entropy (natural log) of `p_·|i` is
`log(perplexity)` within 10⁻⁸, in at most 200 evaluations (openTSNE's
`perplexity_tol` and `max_iter`; recorded from `numerics/perplexity.js`'s
`PERPLEXITY_SEARCHES.openTSNE`, the search the local inverse Simpson index
shares, {ref}`compute-record-quality-graph-tools`). From `β =
1` each step takes Newton's step on the entropy (its slope in `β` is
`−Var(x)/β`, `x = β(d² − d₀²)` under `p`, one more sum beside the two the
entropy needs) where it lands inside the bracket the steps so far have made,
and openTSNE's bisection step where it does not. The pair is `(p_j|i + p_i|j) /
2m`, `m` the cells with a neighbour, so P sums to 1, exactly symmetric by the
table's rule, with ascending columns and no stored zero.

It reads a graph of distances, not the lists: t-SNE's neighbours are a step of
their own, so the affinities read that step's `obsp['tsne_neighbors_distances']`,
made in the same run (rows nearest first) or stored (rows as stored). The
kernel table has a column `reads` (`lists` or `graph`): the lists' kernels run
in `NEIGHBOR_WEIGHTS` as before, the graph's in a second program of the same
module, `NEIGHBOR_GRAPH_WEIGHTS` (`neighbor-graph-weights`), which shares the
union's phases with it. It is a second program because the engine hands a
program every input it declares: graph inputs on the lists' program would have
every caller of the lists state three empty inputs.

- **A row is put in ascending column order before its strengths are
  computed** (a heap sort in place, no scratch row), so the bisection's sums
  run in one order whatever the row's order: a graph made in the run and the
  same graph kept and read back give P bit for bit.
- **The exponent is taken past the nearest neighbour's squared distance**,
  `exp(−β (d² − d₀²))`: it divides out of every `p`, keeps the nearest at 1,
  and the sum never underflows, so a cell far from every other holds its
  perplexity's entropy like any.
- **A cell whose neighbours are all at one distance** has `p = 1/count` at any
  `β` and takes no step. **A perplexity a row cannot hold** (at or above its
  count of neighbours) is computed: `β` runs to its limit and `p` is as near
  uniform as that makes it. A cell whose steps run out is counted by the sign
  of its last gap: below the target at every `β` (`cellsFewNeighbors`: fewer
  neighbours than the perplexity, `β` → 0, `p` as near uniform as it gets), or
  above it (`cellsTiedNearest`: more neighbours tied at the nearest distance
  than the perplexity, or a perplexity under 1, `β` → ∞, `p` as concentrated
  on the nearest as it gets). No byte of P depends on the count.
- **The normaliser is `2m`, not `2n`**: a cell with no neighbour (a latent row
  that is not finite) has no conditional, and P still sums to 1 over the cells
  that have. A pair weight that rounds to 0 in float32 is no entry, the table's
  rule; openTSNE's stored P keeps such pairs as zeros.
- **The kernel takes the perplexity it is given**; the rule on few cells is the
  method's, and it is openTSNE's: openTSNE 1.0.4 lowers a perplexity only when
  it exceeds its neighbour count (at 40 cells it keeps 30 with 39 neighbours).
  The kernel is held to openTSNE's at 25 and 40 cells.

#### The t-SNE layout

`numerics/programs/tsne-layout.js` lays a t-SNE out in two dimensions from a
symmetric P and a start: FIt-SNE for the repulsion, the sparse attraction of
van der Maaten 2014, and openTSNE 1.0.4's optimiser (BSD-3, read; no code
taken). The gradient is openTSNE's, without the factor 4: `g_i = α Σ p_ij w_ij
(y_i − y_j) − (1/Z) Σ w_ij² (y_i − y_j)`. The repulsion and Z come from four
potentials a point (charges 1, y₁, y₂, |y|²) spread by Lagrange's weights onto 3
× 3 nodes of the point's box, convolved with the squared Cauchy kernel on the
grid by the app's FFT (`grid-convolution.js` `convolutionOfGrid`), and read back
with the same weights. Gains (+0.2 where the update and the gradient differ in
sign, else ×0.8 + 0.01), momentum, the update clipped to norm 5, the layout
moved to mean 0 each iteration; gains and update carry across the two phases.

- **The grid** is openTSNE's rule: the layout's square box cut into at least
  50 boxes an axis, none wider than one unit, the count rounded up to a length
  of 2, 3 and 5 so the FFT's length (6 × boxes) is exact; 3 nodes a box.
- **The start** is centred and scaled so its first axis has a standard
  deviation of 10⁻⁴ (openTSNE's rescaling of its PCA start), so any start a
  chain hands works; a start flat in its first axis is scaled by its second,
  and one flat in both is left as it is.
- **The locality order** is the graph's own (`graph-order.js`, breadth-first
  by component, then `ordered-graph.js`): P comes laid out in it, the start
  is read through `perm` and the positions written through `inv`. A test holds
  that the order changes no layout.
- **Determinism.** Two snapshots (the layout an iteration reads, and what its
  step writes); every sum over points a unit's partial merged in unit order
  (Z, the mean, the divergence); the charges spread in the order of a counting
  sort of the points by their box's row (`bin` counts each range of points by
  1,024 bins of the rows, the merge cuts the bins into 32 spread units by
  count, `scatter` places each range's points after the earlier ranges'), so
  each node sums its points in one order and each spread unit writes its own
  rows of the grid. The update, gains and potentials are owned state of the
  unit that moves the point, so on handed-over buffers they never travel.
- **The divergence** `KL(P‖Q) = Σ p log p + Σ p log1p(d²) + (Σ p) log Z` over
  entries between placed points, with the interpolated Z, every 50 iterations
  and on the last layout. openTSNE's callback at "iteration t" evaluates the
  layout before step t, one step earlier; on Pancreas the two series agree to
  2·10⁻³ through iteration 300.
- **Rows with no place** (a start value not finite) are NaN throughout, out of
  the extent, the grid, Z and the placed count, and P's entries to them are left
  out of the attraction and the divergence.
- **The grid's buffers** are made for `boxesMost` boxes (a program's buffers
  are fixed by its shape before its first call); an iteration needing more
  refuses the run by a code (`tsne-grid`), which the method answers with more
  room (above). Widening the boxes past a unit when the span outgrows the
  buffers would degrade by size, so it is not done.

#### The ForceAtlas2 layout

`numerics/programs/forceatlas2.js` is the ForceAtlas2 layout of Jacomy,
Venturini, Heymann and Bastian (2014, PLoS ONE 9(6): e98679), in two or three
dimensions, from a start it is handed, on the neighbour graph's
connectivities. Each iteration reads one snapshot of the positions and writes
the other:

1. the space tree of the snapshot (`programs/space-tree.js`'s calls);
2. `repel`: the Barnes-Hut sum at each placed vertex, θ on the side of the
   least cell a node's points share;
3. `force`: each vertex's force, in the order repulsion (Eq. 2, times
   `k_r (deg + 1)`), gravity to the origin (Eq. 4), attraction `w·d` along its
   graph entries in column order (Eq. 1 and 6); and its swinging and traction
   against the force before (Eq. 8, 12), weighed by `deg + 1`, as two partials
   per unit summed in unit order;
4. the plan sets the global speed;
5. `step`: each vertex moves by `F · s / (1 + √(s (deg + 1) swg))` into the
   other snapshot; the steps' lengths and squared radii are two partials, from
   which the plan makes the movement (the mean step over the layout's root mean
   square radius), one number an iteration.

**From the paper:** linear attraction weighted by the edge (Eq. 1, 6 with δ =
1); repulsion by degree `k_r (deg+1)(deg+1)/d` (Eq. 2); gravity `k_g (deg+1)`
(Eq. 4); swinging, traction and their weighted sums (Eq. 8, 11, 12, 13); the
global speed `τ tra(G)/swg(G)` (Eq. 14) and its rise of at most 50% of the step
before's. The defaults are scanpy's (`scalingRatio` 2, `gravity` 1,
`jitterTolerance` 1).

**Not stated by the paper, chosen by measurement against `fa2_modified`'s
first steps.** The paper prints its local speed with `k_s = 0.1` and a cap
`s(n) < 10/|F(n)|` (Eq. 9, 10), and its section on preventing overlap says the
division by 10 belongs to that mode. Gephi's implementation, which the paper
names as its reference and `fa2_modified` ports, was read as a reference (GPL
code is read, never copied or translated). The rule kept: the first global
speed is 1; τ is scaled by `0.05 √N · tra(G)/N²` (`N` the placed vertices)
within `[√(0.05 √N), 10]`; an efficiency, first 1, multiplies the target speed:
halved (and τ at least itself) where the swinging is over twice the traction,
× 0.7 where it is over the tolerated share of the traction, × 1.3 elsewhere
while the speed is under 1,000, never lowered once at or under 0.05; the local
speed is `s/(1 + √(s · (deg+1) · swg(n)))`. With it the program's exact steps
match `fa2_modified`'s to float32 on the planted set and on Pancreas
(Measurements).

**The tree's order is sorted by a radix sort.** `utils/radix-order.js`
`sortRangeCarried` is the one radix sort of 32-bit keys over a range of arrays
the caller holds, the other half of each pass in arrays the caller names,
making nothing. The tree's sort gathers its unit's codes, sorts them with their
rows, then gathers points and masses; the spare halves lie in the bytes of the
unit's own points (`treeSpareKeys`, `treeSpareOrder`), which the unit writes
after, so no buffer, byte sent or byte held is added. The radix module's
internals take ranges (`largestKey`, `digitBitsOf`, `digitStarts`,
`scatterKeysWithOrder`), so the whole-array sorts and the ranged one are one
implementation.

#### ForceAtlas2, the method

`draw-graph` (`app/compute/methods/draw-graph.js`, `kernels/draw-graph.js`) is
scanpy's `tl.draw_graph(layout='fa')`: a ForceAtlas2 layout of a neighbor graph
in 2 or 3 dimensions, written as `obsm['X_draw_graph_fa']` (`X_draw_graph_fa_3d`
in 3D) with scanpy's record `uns['draw_graph'] = {params: {layout: 'fa',
random_state}}` (`draw_graph_3d` in 3D, so a 3D result never takes the 2D
result's key; a name given is the key of both). With no graph it makes
neighbors first, as UMAP does.

- **The start** (`init_pos`) is UMAP's, said once for both: the programs, the
  recipe, the checks, the steps and the summary in `kernels/layout-start.js`
  (`LAYOUT_STARTS`, `startRecipe`, `checkStart`, `startChain`,
  `startSummary`), the options, inputs, recorded labels, summary rows, notes,
  cites and PAGA lines in `methods/layout-start.js`. `pca` (the default: the
  latent's first principal components), `spectral` (each connected part's
  eigenvectors at its principal components) or `paga` (each cell near its
  group in a PAGA result). A module of its own, so each kernel's code
  fingerprint covers the start and nothing of the other's layout. ForceAtlas2
  runs from the start in its own units (it is not stretched as UMAP's layout
  stretches it), as scanpy's layout starts from the coordinates it is handed.
  The start is an essential option of ForceAtlas2, behind More options in UMAP;
  the seed is shown only where the start draws (spectral and PAGA).
- **The layout**: scanpy's forces as options with scanpy's values
  (`scaling_ratio` 2, `gravity` 1), θ an option at 0.7, 500 iterations
  (`maxiter`); the jitter tolerance (1), the tree's levels (16 in 2D, 10 in
  3D) and its leaf size (16) are recipe constants, recorded. The forces are
  options without `means`, so they stay out of the agent's tool and in
  `compute_options`.
- **The summary**: the cells placed, the iterations, the dimensions, the cells
  not placed, the movement of the last iteration (`movement`), and the movement
  of every tenth iteration and the last (`movement_iterations`,
  `movement_by_iteration`: 50 numbers at the default 500), with the start's
  numbers. The program computes every iteration's movement; the kernel keeps the
  tenth. Every iteration's would be 500 numbers in each step's answer and each
  `compute.result`, about ten times the characters, for a question the final
  movement and its note answer, and the movement falls smoothly, so the plot of
  every tenth reads as the plot of each. The diagnostic **Movement by
  iteration** draws that list with t-SNE's `by-iteration` builder, one bar a
  kept iteration, on a log scale since the list is positive and spans more than
  two powers of ten. A note says a layout still moving more than 1% of its size in
  its last iteration: settled layouts on Pancreas end at 0.6–1.2·10⁻³, so the
  note is about ten times what a settled layout moves.
- **The lines** (`code`): `sc.tl.draw_graph(adata, layout="fa", init_pos=…,
  maxiter=…, random_state=…)`, with the start put where `init_pos` reads it:
  the PCA start as numpy lines that take the same components, the spectral
  start as umap-learn's `spectral_layout` (the closest scanpy's packages have,
  said in a comment), the PAGA start as UMAP's lines say it. A comment says what
  scanpy's call fixes where the recipe differs (θ 1.2) and that scanpy lays
  ForceAtlas2 out in 2 dimensions where the result is 3. A name is given as
  scanpy's `key_added_ext`: a named form may say its scanpy argument
  (`define-method.js` `name.argument`), and the drift test's check that the
  lines say every scanpy option asked reads it.

**PAGA lays its groups out from the float32 a record holds.** `paga` computes
its connectivities in float64; a start that lays a record out reads them as
float32, the precision `data/anndata/paga-record.js` hands any reader. The rule
of a layout of groups reads a pair's connectivity as float32 wherever the pair
comes from (`force-layout.js` `layoutConnectivity`, read by `reachesThreshold`
and `layoutEdges`), so PAGA's `pos`, a start that lays the record PAGA wrote
out itself (a 3D UMAP or ForceAtlas2 from PAGA, a record with no `pos`) and a
stored record lay the groups out alike, and a pair whose float64 connectivity
is at the threshold and whose float32 is under it is no edge of either. Only
`paga`'s `pos` moved (and its `edges` count for such a pair); UMAP's bytes are
unchanged.

#### The embedding density

`embedding-density` (`app/compute/methods/embedding-density.js`,
`kernels/embedding-density.js`, `numerics/programs/embedding-density.js`) is
scanpy's `tl.embedding_density`: scipy's `gaussian_kde` of a group's cells
evaluated at each of them, scaled to [0, 1] by the group's least and largest
value; at 3 dimensions, which scanpy's function does not take (2 components
only), it stands for `scipy.stats.gaussian_kde` scaled to [0, 1], scanpy's
rule, which its lines call: the method's reference follows the recipe's
dimensions (`reference`), so the Computed details read "Density
(sc.tl.embedding_density)" at 2 and "Density (scipy.stats.gaussian_kde)" at 3,
and the methods contract resolves every method's recipes at an embedding of 2
and of 3 dimensions. It reads any dense obsm array of 2 or 3 columns (the input kind
`embedding`, option kind `embedding`; Automatic, `candidates.js`
`automaticEmbedding`: the embedding the view in focus shows, else the data
mapping's default in 2 or 3 dimensions, else its first enabled one, else the
first; a reference, which no view shows, is read by its default), over every cell or within each
category of a labeling (`groupby`, Automatic: none). It writes
`obs['<basis>_density[_<groupby>]']` (float32) and scanpy's record
`uns['<basis>_density[_<groupby>]_params'] = {covariate, components}`
(components counted from 1; `[1, 2, 3]` in 3D), the `X_` prefix left off the
basis as scanpy does. Its title is "density". Grouped, it draws **Density by
group** (`by-group`, DPT's builder made general: its groups are the field of the
one labeling or root input the diagnostic reads, a root's category first only
where there is a root): a box a group, by median, and a table of each group's
cells, mean, median, quartiles and cells with no density (`without_value`, the
count every by-group table now names so; it was `unreached`, a pseudotime's
word). Within a group the density is scaled to [0, 1] (its least and largest
cell are 0 and 1), so a group's range says nothing and its spread does. Over
every cell there is one scale and no plot.

- **The kernel** of a group is scipy's: the cells' covariance (n − 1) times
  Scott's factor `n^(−1/(d+4))` squared. Whitened by the inverse of that
  covariance's Cholesky factor the kernel is the standard normal, which factors
  axis by axis.
- **A binned estimate** (Wand 1994): each group's cells are spread linearly
  onto a grid of 5 nodes to a kernel width (`per_width`) over their whitened
  box; the grid is convolved with the sampled Gaussian one axis at a time out to
  4 widths each side (`cut`), a direct separable convolution, which met the
  error without the FFT; each cell reads its density back by multilinear
  interpolation. The grid's size is a rule of the data; `per_width` and `cut` are
  recorded in the recipe, and nothing refuses or degrades by size.
- **The sampled Gaussian is narrowed** to variance `1 − 2·h²/6` (h = 1/per_width,
  in widths, `sampledVariance`): linear spreading and linear reading each widen
  what is summed by a tent of one node each side, of variance h²/6, so the three
  together have the kernel's own variance and the grid's error falls with h⁴,
  not h².
- **No padding.** A pass along an axis is a linear convolution: a node outside
  the box holds no mass and is never read, so padding changes no value and costs
  ((span + 8)/span)^d.
- **Blocks each pass computes.** The grid is cut into blocks of the kernel's
  reach a side (20 nodes), and the passes run from the last axis to the first.
  What the pass along an axis reads is 0 except within a block, along the axes
  passed before and this one, of a block holding cells; what it writes is read
  later only within a block, along the axes passed after, of one. So each pass
  computes the blocks both hold (`passBlocks`), and the last pass only the blocks
  holding cells. The frames count the blocks with the run's own marking
  (`markBlocks`), so the price counts the convolution's work exactly.
- **Only blocks are held.** Each numbering of a group's blocks (those holding
  cells; then those the k-th pass computes) gives each block a slot of
  `block^d` nodes in a pool (`numberBlocks`); two pools, one numbering read while
  the next is written. A pass's units cut its own numbering's slots, so a unit
  declares and writes exactly the nodes it computes, contiguous, and a
  handed-over call sends those and no other. A block the numbering before does
  not hold is 0 there. A pass numbers its blocks line by line along its axis, so
  a run of blocks along the axis is a run of slots, convolved with a block before
  and after it read once; each block of a pass costs the same, so the count
  (computed nodes × taps) follows the time. The frames carry each numbering's
  block count (`d + 1` numbers a group), so the pools and the work are known
  before the run, which checks its counts against them. Before, the grid was the
  largest group's whitened box, dense, and a convolution call declared as written
  every node of the lines its units cut: on handed-over buffers every member sent
  the group's whole box after each call, three passes a group (at Suo by 69 cell
  types in 3D, boxes of 569 M nodes), and a group whose blocks lie apart paid more
  reading a count than one whose blocks lie together.
- **Sized by what it reads** (`kernel.sizedBy`): the grid's nodes are known once
  a group's covariance and box are. The plan reads the embedding's rows and the
  labeling's codes for the scope's cells where they are in this browser
  (`resolve.js` `sizedOf`) and the kernel makes each group's frame
  (`densityFrames`: cells, nodes a dimension, box corner, mean, whitening), in
  steps of 65,536 rows, one a task (`densityFrameSteps`), handed to the program
  as its params, so the price is exact. Where the embedding is a computed result
  not made in this browser (a session reopened), the plan's sizes are null, a
  price takes each group's grid at a typical spread (`TYPICAL_SPREAD`, 5
  standard deviations each side), and the run sizes it at its turn
  (`sizedPlan`), once it made that result. Where a run makes something first and
  what its method is sized by is here already, the method is also sized before
  anything is made (`run.js` `requires`, `sizedPlan` with `here: true`) and its
  chain laid out at once (`refuseSized`), so a refusal its sizes decide (too few
  pairs, one batch, no samples) is said first; it is sized again at its
  turn, since a field may change meanwhile. Measured from the frames runs make,
  a group's whitened half-width is 1.6–2.4 standard deviations over every cell
  (Pancreas `X_umap`, `X_umap_3d`; Suo 2D and 3D), and by group a median of
  2.4–2.5 at Pancreas by cluster and 6.3–6.8 at Suo by cell type (90th
  percentile 11.5–11.9, most 19–24: scattered types); 5 stands between, so such
  a price is of the order of the grid. The sizing reads a labeling's codes in
  one typed pass on the page's thread (561,947 cells 0.7–1.9 ms, 2.2 million
  2.2–4.7 ms, Node; the two mapped `Int32Array.from` passes it replaced took
  25–85 and 86–253 ms, and 40 and 155 ms in Chromium). One function whitens a cell (`whitened`) for the frames and the
  run, so every cell falls in its group's box. Such an input is never read from
  a step of the same run. A dispatch sizes once: a plan made only to find what
  a run needs first is not sized (the run's turn plans it again, sized then),
  and a chain stops before a later plan whose sizes are not made. Each sizing is
  measured (`resolve.js` `sizingMs`), counted apart from the action's own time,
  and priced as a measured part that grows with the cells (`price.js`
  `noteSized`, `sizingMs`, by the series the kernel names in
  `sizedBy.measured`; before any, a stated time a cell), overlapped with the
  workers' start. Before, a dispatch sized twice (in `requires` and in `plan`),
  each reading the embedding and the codes into the page, and the time was
  counted as the action's own stages, which the price takes as the median of the
  page's latest actions of any method.
- **Edges**, each tested: a cell with a coordinate that is not finite is NaN and
  left out of its group's kernel (scanpy: every cell NaN); a cell of no group is
  NaN (scanpy: 0); a group of at most d cells, or whose remaining variance on a
  direction is under 2⁻⁴⁸ of its own (cells on a line or a plane), has no kernel,
  its cells NaN, counted (`singular`) and said in the notes (scanpy's
  `gaussian_kde` fails); a group whose densities are all one value is NaN
  (scanpy's 0/0); a recipe made again whose embedding is a result no longer
  mounted is refused with why.
- **Phases:** `members` (the taps; the cells with a density sorted by group);
  per group `clear` (the slots holding cells, a piece of them a unit, in the pool
  holding the group before's), `bin` (one unit, the cells in their order),
  `convolve` once per axis (the last axis first; 64 units, a unit writing whole
  lines; batches of 32 lines, an all-zero batch passed over), `read` (64 units
  over the group's cells, the least and largest merged, which the plan keeps);
  then `scale` over row units, handed every group's least and largest as its
  call's arguments (a call a group that wrote them into state was a call's
  messages a group on handed-over buffers, {doc}`05_engine_and_worker_gang`),
  each unit copying them into scratch before its cells. Every sum in one order:
  one result on any gang, transport and engine.

#### The sections side by side

`arrange-sections` (`app/compute/methods/arrange-sections.js`,
`kernels/arrange-sections.js`, `numerics/programs/section-grid.js`) moves the
sections of a spatial dataset, which a file often keeps each at an origin of
its own, into one grid. It is a method and not a setting of the view because
its result is coordinates: a figure, a session, Python, R and a graph of the
places read the same ones.

- **The person names the field.** Which field holds the sections is not
  guessed from boxes that overlap: replicates laid out by hand do not overlap,
  and cell types on one section do. `section_key` is required, and
  `within_key` counts repeated names within a donor.
- **In the order the field lists its categories**, the one order a person sets
  (its legend). It is read when the run is planned and written into the step
  and the recipe as the categories that come first (`section_order`,
  `within_order`: `{field, categories}`, the shortest list that says it, the
  others following as the file stores them; an option of kind `order`). An
  order read again at every repeat would give another grid from the same step.
  The form shows no control of it, because the legend is the one place to set
  it. A renamed category keeps its place: the recipe holds the stored names.
- **One field for every section**, as wide as the widest and as tall as the
  tallest, 5 % of the longer side apart, in the grid of the smallest longer
  side (`gridColumns`). Rows of their own height would pack closer and lose
  the columns.
- **A shift a section, summed as float64** and kept in the record: an image of
  a section follows its cells by it. Nothing is turned or scaled.
- **The result is what its coordinates are** (`data/tissue.js`
  `tissueArray`): a tissue the same way up, its unit as long, until the person
  says otherwise of it.
- **Laid out again, from the same places.** After a run the view shows the
  result, so Automatic would move sections that are laid already. Its option
  says `automatic: { beforeSections: true }`: the embedding they are of, by the
  key (`sectionsOf`), as a correction run again reads what it read before.
- **The stated rates** are of 3,000,000 cells in Node on an EPYC 9745 node, a
  gang of 8, the median of nine runs, the engine's own part taken out. Of 31
  sections: `boxes` 26 (shared) and 32 (handed) ns a cell, `move` 35 and 46;
  `lay` costs less than its call there, so its 10 ns are of 1,000 sections.
  The whole takes 24 and 34 ms.

#### A layout of more dimensions than its latent has columns

A 3D layout of a graph made from a latent of 2 columns came out flat: the third
coordinate 0 for every cell, from a PCA or a spectral start, in UMAP and
ForceAtlas2 alike (and a 2D layout of a latent of one column, in both and in
t-SNE); a density of it was NaN everywhere. `latent-start.js` took
`min(dim, d)` principal components and left the start's other dimensions at 0;
the spectral start mapped each part's eigenvector onto the box its
principal-component starts span, which along a dimension the latent lacks is the
single value 0. Neither layout's forces has a part across a plane every cell
lies in, so no layout left the plane.

- **A PCA start of more dimensions than the latent has columns is refused
  before anything is read**, as umap-learn (`init='pca'`), scanpy's `tl.umap`
  and `tl.tsne`, openTSNE and scikit-learn's TSNE all refuse it (scikit-learn's
  PCA: "n_components=3 must be between 0 and min(n_samples, n_features)=2").
  `latent-start.js` refuses `d < dim` (`latent-too-narrow`, the latent's columns
  and the start's dimensions), and every kernel's `resolve` reaches it through
  the start's shape, so the plan refuses the run in the method's words: UMAP and
  ForceAtlas2 say to start from the spectral layout or PAGA, to make the graph
  from a latent of as many columns, or to lay it out in 2 dimensions
  (`methods/layout-start.js` `START_REFUSALS`, one home for both); t-SNE says to
  read a latent space of 2 columns or more. One home for the rule: the program's
  own refusal, which any later layout that runs it reaches.
- **A spectral start spreads every axis, whatever the latent's width**, as
  umap-learn's and scanpy's do. It takes as many principal components as the
  latent has up to the layout's dimensions, and `spectral-start.js` takes a
  start of `components` columns (1 to `dim`). Along an axis of the start nothing
  changed. Along an axis the latent has no component for, a part laid out
  spectrally spans a box about the latent's centre (0, where every principal
  component is centred) as deep as its widest box along the axes it has, as
  umap-learn sizes a part by its largest extent. A cell of a part too small for a
  spectral layout, or with no edge, keeps its principal-component start, at the
  centre along such an axis.
- A PAGA start was never affected: its places are laid out in the layout's
  dimensions. No recipe key, element or summary changed, and every UMAP,
  ForceAtlas2 and t-SNE example of a latent of as many columns as dimensions
  gives the same bytes.

#### A layout of more dimensions than its latent's cells spread along

A latent may have the columns and not the spread: spatial coordinates stored as
(x, y, 0), a latent made of fewer components than it stores, two columns that are
one direction. A PCA start of 3 dimensions of such a latent took its third
principal component, a direction of no spread, so every cell started at 0 along
it and the layout came out flat; a spectral start sized the missing axis by the
cells' principal-component boxes, of width 0 along it, and left it flat too.

- **The start's rank is counted, and said.** `latent-start.js` computes the
  covariance about the mean in two passes (the sums, the mean, then the centred
  moments), so a latent far from its origin keeps its small directions. The rank
  is the count of eigenvalues above 2⁻⁴⁸ of the rows' mean squared length
  (`numerics/float32-rounding.js` `FLOAT32_ROUNDING_SQUARED`): rounding a row to
  float32 moves it by at most 2⁻²⁴ of its length, so it adds at most that share to
  the variance along any direction. The program answers the rank as an output
  (`rank`) and in its summary.
- **A PCA start past the rank is refused** (`latent-rank`: the latent's columns,
  its rank and the dimensions), once the run has solved the covariance, in the
  layout's words: UMAP and ForceAtlas2 say to start from the spectral layout or
  PAGA, or to lay it out in as many dimensions as the rank (`START_REFUSALS`);
  t-SNE says to read a latent space its cells spread along at least as many
  directions. umap-learn does not refuse it (its `init='pca'` adds noise of 10⁻⁴,
  which spreads the layout along the missing axis by chance), and UMAP's
  `differsFromReference` says so.
- **A spectral start spreads the missing axes**: `latent-start` is told `least: 0`
  for it, and `spectral-start` reads the rank and sizes every axis at or past it as
  an axis the latent has no component for (above). A latent of full rank gives the
  same bytes as before.

#### What an agent reads, and the details

- **t-SNE.** `compute.result` answers the final KL divergence (`kl`), the kept
  share, the perplexity used, the cells not placed, and the divergence every 50
  iterations and the last (`kl_iterations`, `kl_by_iteration`); `tables` holds
  the same series as the plot's table. Its agent tool leaves the learning rate to
  Automatic (a call that names it is still taken, and `compute_options` lists
  it), and says its neighbours, latent space and columns in the words the
  neighbors tool uses, since they are handed to the neighbors made first.
- **ForceAtlas2.** The final movement and every tenth iteration's (above).
- **The density.** Grouped, `compute.result`'s `tables` answers Density by
  group's table; a summary list cannot hold it, since a list is as long as the
  recipe says, never as the data.
- **A summary list a plot of the details draws** (t-SNE's divergence and its
  iterations, ForceAtlas2's movement) is read there, in the plot and its table
  behind Expand, and is no list of its own among the details' numbers: t-SNE's
  details listed "KL divergence: 15 values" beside "KL divergence: 1.337". PCA's
  variance ratio, which its plot reads from its record, keeps its list.
- **A name starts a sentence as it is.** `utils/text-case.js` `upperFirst`
  leaves a first word that holds a capital after its first letter as it is
  written (t-SNE, scVelo, mRNA, `obsm/X_umap`): it wrote "T-SNE" in the method
  list, the notifications and the progress line. Camel-case identifiers made of
  parts (the grid convolution's phase names) use `camelJoined`, the one home of
  an identifier's capital.

#### Saved, applied and read back

- **The golden history's "Embeddings" branch** (`scripts/generate-history-golden.mjs`
  `computeEmbeddings`) starts from the tip of "Trajectory", on the same 400 T and
  NK cells, each method a step run by its own kernels in one thread, every input
  handed over as the page hands it: t-SNE's own neighbours first (a step of
  their own, with the options `resolve.js` `defaultsOf` gives a maker, 31
  neighbours under `tsne_neighbors`); t-SNE of the stored `X_umap` at perplexity
  10 with two exaggerated iterations and two after; the density of
  that t-SNE by `leiden_2`; the density of the stored `X_umap` over every cell;
  ForceAtlas2 (two iterations each) in 2D from the principal components and in 3D from the
  trajectory's PAGA (a start from the components of a latent of 2 columns has no
  third); the density of the 3D layout by `leiden_2` (`components` [1, 2, 3]).
  The golden holds the history's shape and each layout's values, not a converged
  layout: two iterations a phase run each phase's step after a step before it
  (t-SNE's momentum and gains; ForceAtlas2's swinging against the iteration
  before). Each t-SNE iteration convolves openTSNE's grid of at least 50 boxes an
  axis, about 10 ms whatever the cells, and each ForceAtlas2 iteration walks a
  Barnes-Hut tree: at 50 + 100 and 500 iterations the golden's build took 3.3 s
  against 0.8 s before the branch, in each core file that builds it; at two
  iterations a phase it takes about 1.2 s and the file 431 KB. The divergence
  estimate every 50 iterations is held by the program's examples, not the golden.
- **The applies.** `apply.sequence` applies the branch's tip, and that again,
  after the trajectory's: every element of the seven results written (t-SNE's
  neighbours' `obsp` and record, `X_tsne` and `tsne`, `X_draw_graph_fa` and
  `draw_graph`, `X_draw_graph_fa_3d` and `draw_graph_3d`, each density's `obs`
  column and `<key>_params` record), the rest unchanged; the methods paragraph
  and the pseudocode say the same in Python and R. cellucid-python's test has
  scanpy draw the applied object: `sc.pl.tsne`, `sc.pl.draw_graph(layout='fa')`,
  `sc.pl.embedding_density` of each density of a 2D layout, and of the 3D one
  `sc.pl.embedding(..., projection='3d')`.
- **R's names.** A SingleCellExperiment holds t-SNE as scater's reducedDim `TSNE`
  (`reduced_dim_names.json`), ForceAtlas2 as `draw_graph_fa` and
  `draw_graph_fa_3d` (scater runs no ForceAtlas2: the key without `X_`, read back
  under its key by the object's record of what an apply wrote); a Seurat object the
  reductions `tsne`, `draw_graph_fa`, `draw_graph_fa_3d`. A density is a
  `colData` / `meta.data` column, its record and the layouts' in `metadata` /
  `misc`.
- **The drift contract asks it of every method** (`compute-methods-contract`):
  a result of the method itself in the golden (its keys, records and words in the
  methods paragraph and the pseudocode are what the packages write and say of
  it), and a row of the first-class matrix that the method's own action makes. A
  method added later fails both by name.
- **The first-class matrix's embeddings fixture**
  (`compute-embeddings-first-class.h5ad`, `scripts/generate-trajectory-fixtures.py`
  `embeddings_anndata`) is the trajectory's planted path with scanpy's own twin of
  each: `sc.tl.tsne` of `X_pca`, `sc.tl.draw_graph(layout='fa')` from `X_umap`, a
  UMAP in 3D as the stored twin of a 3D layout, and `sc.tl.embedding_density` of
  `X_umap` by `cell_type`. Its rows: `obsm.embedding` made by t-SNE and by
  ForceAtlas2 in 2D, `obs.numbers` made by the density, every walk on both twins,
  reopened with values and from recipes alone, and written by Save AnnData,
  cellucid-python and cellucid-r.
- **scanpy reads the saved Pancreas**
  (`compute-first-class-embeddings.spec`, three engines): t-SNE, ForceAtlas2 in 2D
  and 3D, three densities; scanpy draws `sc.pl.tsne` and `sc.pl.draw_graph`
  colored by a density, `sc.pl.embedding_density` of each density of a 2D layout
  from the keys and the record written, and of the 3D layout's the density plot's
  refusal and a 3D scatter.

#### A null leaf of a record is anndata's null element

scanpy writes `None` in a record (`uns['<key>_params']['covariate']` of a density
over every cell, `uns['pca']['params']['mask_var']` of a PCA of every gene), and
anndata writes it as its null element (`encoding-type: null`, `encoding-version:
0.1.0`, a 0-dimensional boolean array in Zarr), read back as `None`; scanpy's
`pl.embedding_density` reads the key and fails without it (`KeyError:
'covariate'`). The computed store dropped a null leaf and the element writer
wrote none, so no writer could write scanpy's record. Now a null leaf is that
element all the way through: the computed store writes it (`storeUns`, through
the element writer's `nullElement`) and reads it back as null; the element
writer writes `null` so wherever a value holds it (`unsValue`), and
`write/changes.js` `requireUnsValue` takes it; the reader reads the element as
null (`compute-reads.js` `unsValue`), and the mounted view presents a result's
record with its null leaves as that element (`views/mounted.js`
`unsValueNode`). The session carries the record's JSON, null included;
cellucid-python writes `None` and cellucid-r keeps `list(covariate = NULL)` in
`metadata` / `misc`. Records that hold one: QC flags not held per sample
(`params.groupby`), PCA of every gene (`params.mask_var`), the density over every
cell (`covariate`). The density's `components` are integers (an `Int32Array`),
as scanpy writes and reads them; they were float64.

#### The new programs' stated rates

A page that has run nothing prices a chain from what the programs state
({ref}`compute-record-engine`). The rates of this wave's programs are the page's,
taken at Suo in Chromium alone with the engine's parts taken out, and checked at
Pancreas. ForceAtlas2's walk is priced by its visits a vertex (`visitsOf`, fitted
to the runs' own `visits`), which follow the layout's size: `142 θ^−1.7` (2D) and
`251 θ^−2.1` (3D) on a large layout, `rows / (rows + 2,900)` (2D) and
`rows / (rows + 7,740)` (3D) of it on a smaller one, times a visit's time in 2D
visits (`VISIT_TIME`: 1 in 2D, 1.1 in 3D). A run is measured at the visits its
walks made, so one rate (`repel`, 5.5 ns shared and 7.4 handed over) holds both layouts. Handed over, the
rates of the layout and of its tree are from fourteen workers, whose memory they are then waiting for: a first
layout took 1.2 to 1.4 times what the rates of eight said on four datasets of 71,650 to 560,646 cells, and takes
0.95 to 1.08 of what these say (0.67 on the PBMC, where the engine's part a call is most of it; 2D, an EPYC 9745 at
load 50 to 100). Shared memory was within 0.99 to 1.15 and keeps its own. The visits level off
with the layout (2D at θ 0.7: 131 at Pancreas,
167 at 15,000 cells, 221 at 50,000, 267 at 150,000, 262 at Suo); counted as
Suo's at every size, Pancreas's walk was priced 2 to 3 times its time. The
convolution's tables are counted in their values (15 ns a value on one thread)
and made once a grid size, which t-SNE counts where its grid first takes a size.
The density's convolution (30 ms), the perplexity's bisection (8 ms) and the
kept share's count (8 ms) state a warm-up a run.

#### The embedding references

`scripts/generate-embedding-reference.py` writes
`tests/fixtures/compute/embedding-reference/`, the numbers t-SNE, ForceAtlas2
and the embedding density are validated against: Pancreas (its stored
`X_pca`, graph, embeddings and clusters read from the dataset, never copied)
and a planted set of 300 cells with a pair at distance 0 and a group smaller
than the perplexity's neighbours. It has two parts, each run in its own
environment: openTSNE 1.0.4 (exact neighbours, affinities and layouts over five
seeds), scikit-learn's t-SNE at scanpy's settings and scanpy's density rule
(whole and by group, in 2D and 3D) in the references' environment
(`scripts/compute-references.lock`); and `fa2_modified` 0.4's ForceAtlas2, run
as a black box (`--forceatlas2`) in Palantir's (`scripts/palantir-reference.lock`).
`tests/helpers/embedding-reference.mjs` reads them; the measures are in
`tests/helpers/layout-quality.mjs`.

- **Inputs are rounded before they are used.** openTSNE computes P from
  float32 distances and runs from float32 P and a float32 start, so each
  stored result is the result of exactly the stored inputs.
- **Measures have a twin.** The kept share and the KL are computed in the
  generator and in `layout-quality.mjs`; the test holds them to each other
  (the share to the bit, the KL within 10⁻⁹).
- **An affinity of 0 adds 0 to the KL** (the limit of p log p). On the planted
  set 4,100 of 32,584 entries underflow in float32, none in float64.
- **ForceAtlas2 has no seed.** Its spread is over starts jittered as openTSNE
  jitters its own (1% of the first column's standard deviation).
- **The GPL package is run, not read**, in an environment of its own; its
  settings are checked against scanpy's own call. ForceAtlas2's constants come
  from the paper (Jacomy et al. 2014); a constant the paper does not state is
  chosen and measured against the reference's step fixtures.
- **The bars are one-sided**, from the seeds' spread: t-SNE's exact KL no
  higher than openTSNE's mean plus 2 sd, and its kept share no lower than the
  mean less 2 sd, since a two-sided bar would fail a layout for being better.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | t-SNE's neighbours are a neighbors step of their own (`tsne_neighbors`, ⌊3·perplexity⌋ + 1), made first by `makes.sets` and reused by recipe identity | At Suo the neighbour step costs more than the layout; kept, it is paid once while only the layout's options change. The key is not `tsne`, scanpy's t-SNE record | A search inside the t-SNE program; reading the newest neighbors result, as Palantir's maps are found (it would read neighbors of another perplexity) |
| 2026-12-03 | t-SNE's perplexity is lowered to `k / 3` only where it is more than `k = min(cells − 1, ⌊3·perplexity⌋)`, said in the summary, a note and the label | openTSNE's own rule (`check_perplexity`), checked on every dataset of the references (25 cells 8, 40 cells 30). A third of the other cells lowered it on every scope under 91 cells, which openTSNE does not (40 cells: 13 against 30) | A third of the other cells |
| 2026-12-03 | A file's `tsne_neighbors` is read only where its record says it was made as the run would make it; otherwise the run is refused in words | The normal save-and-reopen case would read a graph of another size, latent or scope. A key the dataset holds is never replaced, so the file's key cannot be made again | Making it again under the same key; a numbered name (a second naming rule; on a part of the file's cells it takes one, {doc}`11_run_queue_and_price`) |
| 2026-12-03 | The perplexity's misses are counted by cause (`cells_few_neighbors`, `cells_tied_nearest`) | One count with one note said the wrong cause at 3–4 cells or many copies | One count |
| 2026-12-03 | t-SNE takes openTSNE's learning rate (`n / exaggeration` in each phase) and momentum (0.8 in both phases) | What openTSNE runs, and what its KL and kept share are measured at | scanpy's 1,000 at 1,000; n/12 throughout; momentum 0.5 then 0.8 |
| 2026-12-03 | The grid's room is a rule of the cells and the iterations with a margin, in no recipe; a `tsne-grid` refusal remakes the layout at twice the boxes needed until it fits | A program's buffers are fixed before its first call and the grid follows the layout's span; no byte depends on the room, and each refusal comes at a later iteration, so the run ends. None was needed at any size measured | One remake only (a planted set at a learning rate of 20,000 is refused again after the first); widening boxes past a unit (degrades by size) |
| 2026-12-03 | t-SNE's locality order is the graph's own (`graph-order`) | The z order of a layout is faster (151 against 240 ms a pass at Suo) but needs a 2D layout of the same cells, which a t-SNE run does not have; one home for a locality order | A z order of a stored embedding |
| 2026-12-03 | t-SNE's attraction stays JavaScript | WebAssembly on 8 workers was 1.17× faster in Chromium and slower in Firefox (0.93×) and WebKit (0.94×): not faster end to end in all three engines | A WebAssembly attraction; one for one engine |
| 2026-12-03 | The kept share is computed in the run by a program of whole-number sums | The page holds no layout to search; whole numbers give the same bytes on any gang | A share computed on the page |
| 2026-12-03 | The perplexity's `β` by Newton's step inside the bisection's bracket | 7.7 evaluations a cell against 29.9 on Pancreas, 7.8 against 29.6 at Suo; the affinities at Suo 7.4 s against 15.1 s; another `β` within the same tolerance | The bisection alone |
| 2026-12-03 | A row is sorted by column before its strengths are computed | A graph made in the run and the same graph read back give P bit for bit | Computing in the row's own order (a kept graph read back differed in the last bits) |
| 2026-12-03 | The affinities read a graph of distances, by a second program of the same module | t-SNE's neighbours are stored as a graph; graph inputs on the lists' program would have every caller state three empty inputs | Converting a stored graph to lists (needs a list width before the graph is read) |
| 2026-12-03 | ForceAtlas2's rule is written from the paper, and the constants it leaves open are chosen by measuring against `fa2_modified`'s first steps | The paper is the source; GPL code is read as a reference, never copied. The rule as printed (k_s 0.1, k_smax 10) drifts from `fa2_modified` from the first step (2.1 of the layout's radius) | The paper's local speed as printed; porting `fa2`, `fa2_modified` or Gephi |
| 2026-12-03 | ForceAtlas2's bar is `fa2_modified`'s exact-repulsion run less two standard deviations over five jittered starts (0.25896 on Pancreas); its default θ is 0.7, the largest that meets it | `fa2_modified`'s θ 1.2 keeps more (0.2612) by its own approximation; the exact run is the reference of the update rule. 0.7 meets the bar from the references' start (0.25933) and by the median of 21 starts (0.25915); 0.8 by the median only, 1.0 and 1.2 by neither | scanpy's θ 1.2 on the cell's side (about Gephi's 2.4); a bar from `fa2_modified` at θ 1.2 |
| 2026-12-03 | θ stays on the cell's side | A Gephi-like opening criterion (twice the farthest corner from the centre of mass) at θ 1.2 reached the method's second layout as well | Gephi's measure of a region |
| 2026-12-03 | The space tree's order is sorted by the one radix sort, over a range, in the bytes of the unit's own points | 3.0–3.2 ms an iteration at Suo in 2D against 15.5–17.8 ms with the comparison sort, with no buffer, byte sent or byte held added | A second radix sort; the comparison sort |
| 2026-12-03 | ForceAtlas2 starts from the latent's principal components; spectral and PAGA are options | A random start gives another picture for every seed and settles slowest; the components give the same start everywhere | scanpy's random start |
| 2026-12-03 | The layout's start is said once for UMAP and ForceAtlas2, in a module of its own | Each kernel's fingerprint covers the start and nothing of the other's layout | A start in each kernel; an export of one kernel |
| 2026-12-03 | ForceAtlas2 runs from the start in its own units | As scanpy's layout starts from the coordinates it is handed | Stretching the start as UMAP does |
| 2026-12-03 | A 3D ForceAtlas2's record is `uns['draw_graph_3d']` | scanpy writes every layout's record as `draw_graph`; a 3D result would take the 2D result's key | scanpy's one key |
| 2026-12-03 | A named form may say its scanpy argument (`name.argument`) | `tl.draw_graph` takes a name by `key_added_ext`, not `key_added` | A special case in the lines |
| 2026-12-03 | PAGA lays its groups out from the float32 a record holds | A stored record and a computed one then lay out alike; only `paga`'s `pos` moves | Each from its own precision |
| 2026-12-03 | The density is a binned estimate of 5 grid points to a kernel width, cut at 4 widths, with the sampled Gaussian narrowed | 4 swaps the order of a small crowded group's cells: on the t-SNE a run makes of Pancreas, the Delta cluster (70 cells, 30 above 0.8, a median gap of 0.0086 between neighbouring exact values) has ρ 0.99930 against the bar 0.9995 though its largest error is 0.0044, and 0.99990 at 5. The narrowing meets the planted set's bar at no extra cost; a cut of 4 is a hundredth of the grid's error and about (4/6)^(d+1) of 6's work | A grid of one size; padding; the FFT; 4 points a width; a wider bar by group |
| 2026-12-03 | A kernel sized by what it reads is sized once a dispatch, and its sizing is priced apart as measured | Sized twice and counted as the action's own stages, the density in 2D at Suo was priced 0.46–0.57 of its time after other methods' actions | A stated rate in the program (the sizing is outside the engine); sizing in `requires` and reusing it in `plan` (the values can change while what is needed first runs) |
| 2026-12-03 | What a method makes for its own use never becomes the dataset's mapped graph | t-SNE's 91 neighbours landed as the dataset's graph and every later Automatic graph read them | — |
| 2026-12-03 | The density's passes compute only the blocks the kernel's reach can carry a value through | At Suo in 3D by cell type a scattered type's whitened box is mostly empty: 57.2 s dense, 8.2 s by blocks (one thread, Node) | A dense convolution with zero batches passed over |
| 2026-12-03 | The density's grid is sized by the plan from the values it reads, else when its chain opens | A price is exact where the values are here; a two-part chain would price the second part at the first's declared capacity, and the only proved bound of a whitened box prices a 2D grid at Suo at about 1.5·10⁹ nodes | A chain in two parts |
| 2026-12-03 | The density's method is titled "density" | The status line holds the title beside a time; "density" is the longest that fits at the narrowest sidebar | "Embedding density" |
| 2026-12-03 | ForceAtlas2's summary keeps every tenth iteration's movement and the last | 500 numbers in every answer and `compute.result` for a question the final movement and its note answer; the movement falls smoothly, so every tenth reads as each | Every iteration's |
| 2026-12-03 | A list a plot of the details draws is no list of its own among the numbers | t-SNE's details listed "KL divergence: 15 values" beside its number, and a table whose title wrapped at the narrowest sidebar | Listing it twice |
| 2026-12-03 | The density grouped draws Density by group, by DPT's builder made general; a by-group table's count without a value is `without_value` | Within a group the density is scaled to [0, 1], so its spread, not its range, is what says something; one builder, one word | A summary list (as long as the data); `unreached`, a pseudotime's word |
| 2026-12-03 | `upperFirst` leaves a name with a capital after its first letter as it is written | It wrote "T-SNE" in the method list, the notifications and the progress line | A list of names to leave |
| 2026-12-03 | A PCA start of more dimensions than the latent has columns is refused, by the start's own program | Every reference refuses it; a filled axis would be a start the person did not ask for under the name PCA, and the spectral start is one option away. One home: any layout that runs the program reaches it | Filling the axis; a check in each kernel |
| 2026-12-03 | A spectral start's depth along an axis the latent lacks is the part's widest box, centred at 0 | The latent says nothing of that axis; one factor a part is what umap-learn keeps, and 0 is where the principal components are centred | A box of its own |
| 2026-12-03 | The density holds only its blocks, a pool a numbering | A handed-over call sends what its units declare; a declaration cannot read a mask, so a dense grid sent every group's whole box three times; the count of a dense grid did not follow its time | The dense grid |
| 2026-12-03 | The golden's t-SNE runs at perplexity 10 with a short layout | It holds a layout's values, not a converged t-SNE; at the defaults the file every test builds and both packages ship doubled (620 KB) | t-SNE at its defaults |
| 2026-12-03 | The golden's 3D ForceAtlas2 starts from PAGA | A start from the components of a latent of 2 columns has no third; a PAGA start is three-dimensional | — |
| 2026-12-03 | A null leaf of a record is anndata's null element through the store, the session, the three writers and the readers | scanpy's `pl.embedding_density` needs the key it wrote as `None`; the store dropped it, so no writer wrote scanpy's record | Leaving the key out |
| 2026-12-03 | ForceAtlas2's walk is priced by a cost that levels off with the layout | The visits a vertex do; counted as Suo's at every size, Pancreas's walk was priced 2 to 3 times | One cost for every size |
| 2026-12-03 | A method's reference follows its recipe: a 3D density stands for `scipy.stats.gaussian_kde` | scanpy's `tl.embedding_density` takes 2 components; a 3D density that said it was scanpy's named a function its lines do not call, and the contract checked only 2D embeddings | One reference whatever the dimensions |
| 2026-12-03 | The density's sizing reads the codes in one typed pass | Two mapped `Int32Array.from` passes held the page's thread 40 ms at Suo and 155 ms at 2.2 million cells, past the 50 ms frame rule | — |
| 2026-12-04 | The golden's t-SNE and ForceAtlas2 run two iterations a phase | The golden holds the history's shape; each t-SNE iteration is a fixed FFT of openTSNE's grid, and the build ran in two core files at 3.3 s | A periodic divergence estimate in the golden (51 iterations) |
| 2026-12-09 | ForceAtlas2 counts the walks' visits in both layouts and a 3D visit's time apart; a run is measured at its visits | 3D at Suo was priced 73.8 s for 134.0 s (0.55 of its time): its walks made twice the 2D visits (524 against 261 a vertex an iteration) where the fit said about as many. After, 3D is priced 125.7 s for 136.6 (0.92, load 10.8) and 2D 67.3 for 65.9 (1.02) | The 3D fit restated in 2D time alone (a run would still teach the rate at the estimate) |
| 2026-12-10 | The latent start's covariance is taken about the mean, in two passes | Raw moments cancel for a latent far from its origin: a planar latent at an offset of 10⁶ answered a negative third eigenvalue of 1.1·10⁻³ of the largest | One pass of raw moments |
| 2026-12-10 | A direction counts in the start's rank when its eigenvalue is above 2⁻⁴⁸ of the rows' mean squared length | float32 rounding adds at most that share to any direction's variance; a planted plane's missing direction measured at most 1.1·10⁻¹⁶ of it, a real spread of 10⁻² at least 3·10⁻¹¹ | A share of the largest eigenvalue (a latent far from its origin has its largest along the offset); a fixed count of columns |
| 2026-12-10 | A PCA start past the latent's rank is refused; a spectral start spreads the missing axes | A layout cannot leave a plane every cell starts in | Noise added to the start, as umap-learn does (it spreads the layout by chance) |

#### The embedding references

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | The references' inputs are rounded before use, and their measures have a twin in the tests | Each stored result is then exactly the result of the stored inputs, and the test's measure is held to the generator's | |
| 2026-12-03 | `fa2_modified` (GPL) is run as a black box in its own environment, never read or copied; ForceAtlas2's constants come from the paper | Its licence; the paper is the source | Porting `fa2`, `fa2_modified` or Gephi |

### Measurements that justify it

Loads are beside every number; Node is 26 (V8, as Chromium) on worker threads
through the engine.

**t-SNE on Pancreas** (3,696 cells, stored `X_pca` of 50 columns, its own
neighbours made first, exact search, k = 91): exact KL under openTSNE's P
**1.33197** (bar ≤ 1.35145; openTSNE 1.33478 ± 0.00834), kept share **0.42065**
(bar ≥ 0.41917; openTSNE 0.42076 ± 0.00080); the KL estimate 1.33694; 125 boxes;
no remake. The layout alone from openTSNE's P and start: exact KL 1.33959, kept
share 0.42085; one thread 33.6 s (load 19), 8 workers shared 6.2 s (load 10),
handed over 17.2 s (load 10–16), the same bytes in each; of the 6.2 s the
convolution's passes 4.7 s (the grid of 144 boxes dominates at this size).

**t-SNE at Suo** (561,947 cells, Chromium, alone, shared memory, 8 workers,
from Run to landed, three repeats, a seed of its own each; load 7.1–15.4):

| | Runs (s) | Median | Priced (s) | Counted memory | Longest frame |
| --- | --- | --- | --- | --- | --- |
| Neighbors made first, then t-SNE | 73.2, 68.5, 68.2 | 68.5 (neighbors 19–21, t-SNE 48–53) | 168.7 (a fresh page), 79.7, 74.7 | 2.51 GB (priced 2.55) | 17 ms |
| t-SNE again, its neighbors read | 61.2, 53.7, 55.7 | 55.7 | 59.4, 57.4, 55.7 | 2.37 GB (priced 2.37) | 17 ms |

The browser's resident memory peaked at 3.3–4.7 GB. KL estimate 4.3993–4.3998
(openTSNE on the same P: 4.39769); kept share 0.1347; the grid reached 216 boxes
(room 360), no remake. Priced at the room's grid for every iteration, a fresh
page's first price was 2.3× the time; priced at the grid it reaches
(`boxesPriced`), the layout's stated-rate price at Suo fell from 134 s to 79 s
and a fresh page's first price was 1.66× (67.5 s for 112.2 s), the same bytes.
The layout alone at Suo (Node, 8 workers, shared, the prototype's P and start): 42.0 s
(load 7.7–12.0), the attraction 60% of it (33.6 ms an iteration); arena 0.95 GB.

**The grid's room**, at openTSNE's defaults: Pancreas reached 125 boxes (room
192), Suo's first 50,000 cells 192 (250), Suo 216 (360), Suo tiled twice
(1,123,894 cells) 216 (360), four times (2,247,788) 225 (384); no remake at any.
The tiled runs (Node, 8 workers, shared; load 12–43): 1.1 million cells: search
36.9 s, weights 24.4 s, affinities 15.9 s, layout 100 s, KL 4.898; 2.2 million:
69.5, 46.6, 24.8 and 157 s, KL 5.326; the lowest free memory 30–33%.

**WebAssembly for t-SNE's attraction** (Suo's P in the graph's order, 8 workers
sharing one memory, JavaScript and WebAssembly passes alternately, 15 each,
medians, alone, load 7.0–7.6; the same bits from both):

| Engine | JavaScript | WebAssembly | WebAssembly's gain |
| --- | --- | --- | --- |
| Chromium 158 | 25.5 ms | 21.7 ms | 1.17× |
| Firefox 159 | 25.9 ms | 27.7 ms | 0.93× |
| WebKit 27.2 | 20.0 ms | 21.2 ms | 0.94× |

**The perplexity kernel against openTSNE** (the references, P from exactly the
stored float32 distances):

| Set | Cells | Perplexity | Pairs | P's sum | Largest difference |
| --- | --- | --- | --- | --- | --- |
| Pancreas | 3,696 | 30 | 456,326 | 1 − 1.3·10⁻¹⁰ | 2.4·10⁻⁹ (2.4·10⁻⁵ of the largest entry); 522 entries (0.11%) beyond two float32 steps, every one a pair of three cells |
| planted (a pair at distance 0, a group smaller than the neighbours) | 300 | 30 | 28,484 | 1 + 1.2·10⁻⁹ | 5.8·10⁻¹¹ |
| planted | 40 | 30 (39 neighbours) | 1,560 | 1 − 1.5·10⁻⁹ | 1.2·10⁻¹⁰ |
| planted | 25 | 8 | 600 | 1 − 9.4·10⁻¹¹ | 9.3·10⁻¹⁰ |

On Pancreas three cells (rows 590, 3261 and 3558) are left by openTSNE 4·10⁻⁶ to
2·10⁻⁴ off the entropy its bisection aims for; this kernel holds every cell
within 10⁻⁸, and a float64 bisection in numpy reaches the same `β`. At Suo (90
neighbours, 50.6 M listed entries; 8 Node workers; load 7–25): P of 78.8 M
entries summing to 1 − 1.7·10⁻¹¹, no cell at the step limit; shared memory 7.4 s,
handed over 13.0 s; arena 1.70 GiB.

**ForceAtlas2's rule against `fa2_modified`** (Pancreas from the PCA start,
exact repulsion; the largest distance after 1, 2, 3 and 10 iterations over the
layout's root mean square radius; the kept share and radius at 500):

| Rule | Steps 1 / 2 / 3 / 10 | Kept at 500 | Radius |
| --- | --- | --- | --- |
| Eq. 9–10 as printed, Eq. 14 with the 50% rise | 2.1 / 2.0 / 2.3 / 2.8 | 0.25844 | 4,264 |
| Eq. 9 with k_s 1 and the mass under the root | 0.94 / 0.89 / 1.6 / 2.5 | 0.25763 | 7,481 |
| the rule kept | 1.0·10⁻⁷ / 6.6·10⁻⁸ / 1.1·10⁻⁷ / 7.1·10⁻⁶ | 0.25979 | 10,597 |
| `fa2_modified`, exact | | 0.25915 | 10,584 |

The global speeds of the first twelve steps are the same doubles in both; the
program sums the exact repulsion in the tree's order, so its step 10 on Pancreas
is 1.4·10⁻⁴ (a pairwise sum in index order: 7·10⁻⁶).

**The bar and θ** (Pancreas, 500 iterations). `fa2_modified` with the exact
repulsion from five jittered starts: 0.25987, 0.25913, 0.25960, 0.25940,
0.25952; mean 0.25950, sd 0.00027; bar 0.25896. Its own Barnes-Hut at θ 1.2:
0.2612 ± 0.0002. The program from the references' start and from 20 jittered starts:

| θ | From the references' start | Median of 21 | Runs at 0.249–0.251 |
| --- | --- | --- | --- |
| 0 (exact) | 0.25918 | 0.25927 | 2 |
| 0.5 | 0.25952 | 0.25916 | 3 |
| 0.6 | 0.25934 | 0.25924 | 3 |
| 0.7 | 0.25933 | 0.25915 | 4 |
| 0.8 | 0.25846 | 0.25909 | 2 |
| 1.0 | 0.25902 | 0.25880 | 2 |
| 1.2 | 0.25815 | 0.25855 | 1 |

About one start in ten ends in another arrangement of the endocrine tips
(alpha and beta swapped, pre-endocrine split; kept 0.249–0.251), at every θ and
with the exact sum. `fa2_modified`'s exact sum reaches it too from the same
starts (seeds 17 and 18: 0.25013 and 0.24980), so it is the method's second
minimum. In 3D (no reference): 0.2932 at θ 1.2, 0.2951 at 0.7, 0.2954 exact.
Through the method, from the app's own PCA start (the references' start to within four
float32 ulps of its largest value): **0.25933** against the bar 0.25896.

**ForceAtlas2 at Suo, the layout** (Node, 8 workers, shared, the stored 15-NN
graph, 500 iterations, alone; load 7.2–9.4 in 2D, 7.8–20 in 3D):

| θ | 2D whole run | 2D repel ms an iteration | 3D whole run | 3D repel ms an iteration |
| --- | --- | --- | --- | --- |
| 1.2 | 37.1 s | 39.5 | 67.2 s | 81.4 |
| 1.0 | 44.6 s | 53.7 | 89.6 s | 119.6 |
| 0.8 | 52.4 s | 70.5 | 105.9 s | 165.8 |
| 0.7 | 59.6 s | 85.0 | 130.6 s | 215.2 |

The movement falls to 9.6·10⁻⁴ at 500 at every θ in 2D. The tree took 16.1–16.7
ms an iteration in 2D (its sort 3.0–3.2) and the force phase about 17 ms. Handed
over, θ 0.7, 100 iterations: 2D 17.2 s, 3D 36.1 s.

**ForceAtlas2 at Suo, the method** (Chromium, alone, shared memory, 8 workers,
θ 0.7, 500 iterations, after neighbors made in a run of their own of 5.0–5.4 s;
three repeats; load 6.8–24.4):

| | Run to landed (s) | Median | Priced (s) | Counted memory | Longest frame |
| --- | --- | --- | --- | --- | --- |
| 2D | 66.7, 73.2, 65.8 | 66.7 | 74.6 (stated rates), 66.7, 69.9 | 476 MB | 17 ms |

The movement in the last iteration was 9.40·10⁻⁴ in every repeat. In 3D the method takes
142.23 s, the median the budget is set from ({ref}`compute-record-budgets`), and 136.6 s
for a price of 125.7 on 2026-12-09 (load 10.8): its walks make twice the 2D visits.
Earlier ({doc}`ledger`): 75.6 s in 3D, on the build these 2D runs were made with.

**The density against scipy's exact `gaussian_kde`** (the references, the [0, 1]
scale; bars: over every cell ρ ≥ 0.9999 and the largest error ≤ 0.01, within a
group ρ ≥ 0.9995 and ≤ 0.015). At 5 points a width (the worst group):

| Data | Every cell: ρ / largest error | Worst group: ρ / largest error |
| --- | --- | --- |
| planted set 2D | 0.999969 / 0.00320 | 0.999904 / 0.00202 |
| planted set 3D | 0.999942 / 0.00510 | 0.999904 / 0.00312 |
| Pancreas `X_umap` | 0.999995 / 0.00365 | 0.999933 / 0.00265 |
| Pancreas `X_umap_3d` | 0.999990 / 0.00326 | 0.999860 / 0.00498 |
| Pancreas, the t-SNE a run makes | 0.999993 / 0.00228 | 0.999895 / 0.00290 |

Independent t-SNE layouts of Pancreas pass at 4 too (openTSNE seed 0: worst
group 0.999615; scanpy's `sc.tl.tsne`: 0.999891): the run's own layout is the
case that fails at 4, so the validation makes it. At 4 points a width, as first
built:

| Data | Every cell: ρ / largest error | By group: least ρ / largest error |
| --- | --- | --- |
| Pancreas `X_umap` | 0.999989 / 0.0056 | 0.99992 / 0.0052 |
| Pancreas `X_umap_3d` | 0.999976 / 0.0061 | 0.99979 / 0.0085 |
| planted set 2D (300 cells, 3 groups) | 0.999911 / 0.0047 | ≥ 0.99997 / 0.0033 |
| planted set 3D | 0.999920 / 0.0055 | ≥ 0.99981 / 0.0048 |

Before the narrowed Gaussian the planted set missed the bar over every cell
(0.0082 in 2D, 0.0109 in 3D): its groups are narrower than a kernel width. Cut
at 4 widths against 10, the largest difference on Pancreas is 2.5–4.2·10⁻⁵.

**The density at Suo**, at 4 points a width as first built (Chromium, alone,
shared memory, 8 workers, dispatch to result landed, three repeats; load
7.0–8.0):

| Embedding, groups | Grid nodes | Run (median) | Counted memory | Longest frame |
| --- | --- | --- | --- | --- |
| 2D, every cell | 20,944 | 257 ms | 24 MB | 17 ms |
| 2D, by 69 cell types | 4.5 M | 399 ms | 45–55 MB | 17–33 ms |
| 3D, every cell | 1.7 M | 413 ms | 43–65 MB | 17 ms |
| 3D, by 69 cell types | 569 M (in boxes) | 1,765 ms (dense grid) | 340–352 MB | 17–33 ms |

The last row took 7.7–8.3 s in its first version (a dense grid convolved
whole, cut 6); one thread in Node it went 57.2 s (dense, cut 6) → 37.8 s (active
blocks, cut 6) → 12.8 s (cut 4) → 8.2 s (each pass's blocks alone).

From 4 points a width to 5 (Chromium, 8 workers, alone, median of 3, ms; shared
memory / handed over): 2D over every cell 323 → 324 / 349 → 370; 2D by 69 cell
types 430 → 453 / 642 → 652; 3D over every cell 479 → 529 / 520 → 585; 3D by
cell type 1,908 → 3,434 / 2,440 → 4,692. The memory priced at 3D by cell type:
shared 117 → 145 MB, handed over 516 → 767 MB.

**The sizing once a dispatch** (Chromium, Suo, shared, alone; neighbors twice
before each density): the price over the time went 0.80 and 0.54 → 1.47 and
1.09 (2D over every cell), 0.49 and 0.57 → 1.03 and 1.20 (2D by cell type), 0.61
→ 1.03 (3D), 1.24 → 1.33 (3D by cell type); a run is shorter by one sizing (2D
by cell type 449–450 → 329–340 ms; 3D 539 → 417 ms). One sizing takes 68 ms
(2D), 115 ms (2D by group), 109 ms (3D) and 230 ms (3D by group): 120, 205, 195
and 410 ns a cell, the stated values.

**The density's blocks held** (Suo, 3D by 69 cell types, 8 workers): the
engine's plan 340 MB → 68 MB on shared memory and 3.2 GB → 467 MB handed over;
the program's buffers 322 MB → 50 MB (two pools of 15 MB for a 303 MB grid).
Chromium, alone, through the product: shared 1,908 ms (the dense program 1,750),
priced peak 117 MB (390); handed over 2,440 ms, priced peak 516 MB; from a
shape's second run on, the price within 0.88–1.17 of the time. Every density
output (the program's examples, Pancreas and Suo, 2D and 3D, over every cell and
by group) has the same sha-256 before and after.

**ForceAtlas2's visits in 2D and in 3D** (2026-12-09, Chromium, shared, 8 workers, the page's
own 15 neighbors, θ 0.7, 500 iterations): a vertex an iteration, 135.7 at Pancreas and
261.3 at Suo in 2D (the fit gives 147 and 259), 171.7 and 524.3 in 3D. The gang's time a
visit: 3.08 and 0.679 ns in 2D, 3.33 and 0.777 in 3D, so a 3D visit takes 1.08 and 1.14
times a 2D one. No other θ was measured in 3D: its power, 2.1, is the earlier fit's.

**A latent's rank** (2026-12-10, planted latents of 200 to 5,000,000 cells at offsets 0, 10³
and 10⁶; an eigenvalue over the rows' mean squared length): a direction of no spread
measured 0 to 1.1·10⁻¹⁶; one of 10⁻² of the others 5·10⁻⁵ at offset 0 and 3·10⁻¹¹ at 10³
(kept); one of 10⁻⁴ at offset 10³, a float32 step there, 3.4·10⁻¹⁵ (dropped: float32 cannot
tell it from rounding).

**A layout wider than its latent** (200 cells, 40 iterations): before, every
case of fewer columns than dimensions had an axis spanning 0 … 0; after, a
spectral start spreads along each axis, and a PCA start is refused. The byte
probe of every program and kernel example is identical before and after but for
the examples changed (a latent of fewer columns than the start, now refused).

**The density on shared memory, phase by phase** (2026-12-12, Node gangs of 8 at Suo, alone, 5 repeats, load 2.9
to 6.0, medians): 2D every cell 175 ms, by cell type 257; 3D every cell 440, by cell type 3,075 (the grid at 5 points
a width; an earlier 1,506 ms was at 4). By the engine's own phase measure (wall time over the gang): 3D by cell type
is 2,772 ms of convolution (90 %, 9.64 billion taps at 0.29 ns a tap over 8 workers) and 162 ms of binning; 2D every
cell 55 ms binning, 22 ms convolution, 15 ms reading back; 3D every cell 108 ms binning and 247 ms convolution. V8's
profile of every thread of the 3D-by-cell-type run: the convolution's loop 83 % of the workers' time, the barrier wait
13 %, the slot lookup (`nodeSlotAt`) 0.4 %, the binning's own loops under 0.5 %. The second pool's first touch, the
slot indirection and a pass's gather through the slots cost nothing measurable; the binning runs as one unit (one
worker spreads every cell while the gang waits), 25 to 31 % of a run over every cell.

#### The embedding references

**The references** (Pancreas, 5 seeds; one thread, so no times):

| | Mean | sd | Bar (2 sd) |
| --- | --- | --- | --- |
| openTSNE, exact KL under P | 1.33478 | 0.00834 | at most 1.35145 |
| openTSNE, its KL estimate (interpolated Z) | 1.33917 | 0.00814 | at most 1.35546 |
| openTSNE, 15 neighbours kept | 0.42076 | 0.00080 | at least 0.41917 |
| `sc.tl.tsne` (the five seeds give the same numbers) | KL 1.30536, kept 0.41797 | 0 | (comparison only) |
| `fa2_modified`, θ 1.2, jittered starts, kept | 0.26120 | 0.00019 | |
| `fa2_modified`, exact repulsion, one run, kept | 0.25915 | | |

scikit-learn's KL is lower than openTSNE's here (1,000 iterations against 750,
a learning rate of 1,000) and its kept share lower: neither is better as a
whole.

#### limma, TMM and log-CPM in `numerics/linear-models/`

(Node, one thread, alone; medians; one-minute load 7.4–7.9). Pseudobulk's fit on Suo's two
cell types (5,103 genes, 50 units): unpaired 84.6 ms before, 46.9 ms after; paired 89.3 ms before, 58.0 ms after (the
string-keyed factorization cache and the memoised spline went). limma-trend at condition enrichment's Suo size
(56,000 neighbourhoods by 25 samples), by part, the old analysis-layer functions against the moved ones: TMM 269 → 277
ms (ranked by `orderByKey`, a comparison sort in place, it took 641 ms: the radix order `ascendingOrderInto` brought it
back), log-CPM 30 → 30 ms (a sample at a time it was 64 ms), `lmFit` 29 → 15 ms, `lmFit` with `eBayes` 240 → 68 ms; the
two steps together 357 ms (the old parts sum to about 539 ms). Memory at that size: the work 13.2 MiB, the log-CPM
10.7 MiB, the order's scratch 1.1 MiB.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Reading the newest neighbors result for t-SNE | It would read neighbors of another perplexity |
| One remake of a t-SNE layout that outgrew its room | A run more room completes could fail |
| The convolution priced at the room's grid for every iteration | A fresh page's first t-SNE price was 2.3× its time |
| The bisection alone for the perplexity | 30 evaluations a cell; 15.1 s at Suo |
| The perplexity's strengths in the row's own order | A kept graph read back gave P different in the last bits |
| A z order of a stored layout for t-SNE's attraction | Faster, but a t-SNE run has no layout of its cells |
| A WebAssembly attraction | Slower in Firefox and WebKit on 8 workers |
| Spreading a 3D convolution's passes into the 2D t-SNE program | Phases naming scratch no example uses; `convolutionOfGrid(dims)` gives the calls a grid of a dimension runs |
| ForceAtlas2's local speed as the paper prints it | Drifts from `fa2_modified` from the first step |
| A Gephi-like opening criterion for the tree | Reaches the second layout at θ 1.2 too |
| Units of 2,048 rows for ForceAtlas2's force phase | No difference (15.7–19.5 against 17.7–18.8 ms) |
| The density padded by 4 widths | Changes no value; costs ((span + 8)/span)^d |
| The density with the FFT's phases | The separable pass met the error without them |
| The density's grid convolved densely | 57.2 s against 8.2 s at Suo by cell type in 3D, one thread |
| A chain in two parts for the density's grid | Its price would take the second part at the first's declared capacity |

#### The embedding references

| What | Why it went |
| --- | --- |
| Two reference generators, as Palantir's pair | A third copy of the loader for no gain |

### Known limits and open items

- t-SNE is in two dimensions only. Its grid's room is fitted to Suo-like data:
  data that spreads further is made again (counted, said). The kept share counts
  the 15 nearest of the neighbours read: a named graph of fewer than 16 gives a
  share of fewer.
- Small t-SNE layouts pay for the grid (at least 50 boxes, 150 nodes an axis), as
  openTSNE's FFT path does where openTSNE switches to Barnes-Hut under 10,000
  cells: at Pancreas the grid is three quarters of the time. One method for every
  size.
- openTSNE leaves three cells of Pancreas off its entropy's target; the
  perplexity kernel does not follow them.
- ForceAtlas2 does not settle in scale (neither does `fa2_modified`); the shape
  settles (movement about 10⁻³ at 500). It has no LinLog, strong gravity,
  dissuade-hubs or overlap modes. Gravity's direction flips as a vertex crosses
  the origin, so a hub at the origin swings and slows the global speed. About one
  start in ten of Pancreas ends in the method's second layout of the endocrine
  tips. 3D has no outside reference.
- ForceAtlas2 at θ 0.7 costs about 1.6 times θ 1.2 at Suo in 2D and about twice
  in 3D (Node); θ is an option.
- On Pancreas a few cells the graph barely joins end far out (two about five
  times the layout's 99th-percentile radius from its centre, at θ 0.7 from the
  PCA start), so the view, which fits every cell, shows the layout small.
  `fa2_modified` places the same cells as far (θ 1.2 and exact): it is
  ForceAtlas2's equilibrium for such cells (gravity balances the layout's
  repulsion only far out), and scanpy's `sc.pl.draw_graph` shows the same. How a
  view frames an embedding with a few far cells is a question for the whole app,
  not this method.
- scanpy lays ForceAtlas2 out in 2 dimensions only, and takes 2 components for
  the density: their 3D lines are the closest 2D call, or the rule in scipy.
- A price of the density before its embedding is read (a computed one not made
  here) is an estimate of each group's grid.
- A density of a 3D layout has no scanpy twin: scanpy's `tl.embedding_density`
  takes exactly 2 components, and its `pl.embedding_density` refuses the record
  Cellucid writes (`components` [1, 2, 3]; a `ValueError`, scanpy 1.12.6);
  `sc.pl.embedding(adata, basis=..., projection='3d', color=key)` draws the
  column.
- **The density's binning is one unit**: one worker spreads every cell while the gang waits, 25 to 31 % of a
  run over every cell (Measurements). Spreading it over the gang (each cell's node computed by units over the
  cells, the blocks' lists of cells built in member order, the spread by units over the blocks, so every node sums
  its cells in the same order as now) adds per-cell state the price counts (36 B a cell, 20 MB at Suo, up to 18 MB
  more of lists in 3D) and new phases and rates on both transports; not built.
- A graph none of whose parts is large enough for a spectral layout (every part
  under `2·dim + 1` cells) keeps every cell at its principal-component start, at
  the centre along an axis the latent lacks: flat along it. At scanpy's 15
  neighbours each part holds at least 15 cells; with 6 or fewer, a part of so few
  cells in 3D can be that small.

#### The embedding references

- The references are byte for byte on the references' platform only, an EPYC
  9745 node with one thread ({ref}`compute-record-prepare`, Decisions,
  2026-12-20). `fa2_modified` is run in 2D, as scanpy calls it, so 3D ForceAtlas2 has no
  outside reference; scanpy's density takes 2 components, and the 3D one
  follows its rule. ForceAtlas2's exact run is repeated from five jittered
  starts through the same generator, which set its bar
  ({ref}`compute-record-embeddings`).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| t-SNE, the method | `app/compute/methods/tsne.js`, `kernels/tsne.js` (`gridRoom`, `roomFor`, `perplexityOn`); `methods/define-method.js` (`makes.sets`), `resolve.js` (`ownGraphOf`), `run.js` (`roomOf`); `numerics/programs/kept-share.js` | `compute-validation-tsne`, `compute-methods-contract`, `compute-resolve-contract`, `compute-run-contract` |
| The perplexity kernel | `numerics/programs/neighbor-weights.js` (`NEIGHBOR_GRAPH_WEIGHTS`), `numerics/perplexity.js` (`perplexityPrecision`, `PERPLEXITY_SEARCHES`) | `numerics-graph`, `numerics-graph-references`, `numerics-programs` |
| The t-SNE layout | `numerics/programs/tsne-layout.js`, `numerics/programs/grid-convolution.js` (`convolutionOfGrid`) | `numerics-tsne`, `numerics-programs`; browser `compute-determinism-*.spec` |
| The ForceAtlas2 layout | `numerics/programs/forceatlas2.js`, `numerics/programs/space-tree.js`, `utils/radix-order.js` (`sortRangeCarried`) | `numerics-forceatlas2`, `numerics-space-tree`, `round-trip-analyses-contract` (the radix sort's digit counts) |
| ForceAtlas2, the method; the shared start | `app/compute/methods/draw-graph.js`, `kernels/draw-graph.js`; `kernels/layout-start.js`, `methods/layout-start.js`; `numerics/force-layout.js` (`layoutConnectivity`) | `compute-validation-draw-graph`, `numerics-umap`, `compute-method-lines-contract` |
| The density | `app/compute/methods/embedding-density.js`, `kernels/embedding-density.js`, `numerics/programs/embedding-density.js`; `candidates.js` (`embeddingCandidates`, `automaticEmbedding`), `resolve.js` (`embeddingNamed`, `sizedOf`, `sizedPlan`) | `compute-validation-embedding-density`, `numerics-programs` |
| The sections side by side | `app/compute/methods/arrange-sections.js`, `kernels/arrange-sections.js`, `numerics/programs/section-grid.js`; `data/tissue.js` (`tissueArray`: the result is the tissue its coordinates are) | `compute-validation-arrange-sections`, `tissue-contract`, `numerics-programs` |
| The diagnostic of a layout by iteration | `app/compute/diagnostics.js` (`by-iteration`) | `compute-diagnostics-contract` |
| References | `scripts/generate-embedding-reference.py` (`--forceatlas2`) | the fixtures `tests/fixtures/compute/embedding-reference/` |
| A start wider than the latent, or than its cells spread along | `numerics/programs/latent-start.js` (`latent-too-narrow`, `latent-rank`), `spectral-start.js`, `numerics/float32-rounding.js`; `app/compute/methods/layout-start.js` (`START_REFUSALS`) | `numerics-umap` (the rank against float64 eigenvalues; the spectral start at every rank), `compute-layout-start` (planted (x, y, 0) and (x, 0, y, 0) far from the origin), `compute-validation-umap` |
| What the details and an agent read | `app/compute/diagnostics.js` (`by-group`, `fieldGroups`, `by-iteration`), `kernels/draw-graph.js` (`movementIterations`), `utils/text-case.js` (`upperFirst`, `camelJoined`) | `compute-diagnostics-contract`, `compute-tools-budget` |
| Saved, applied, read back | `scripts/generate-history-golden.mjs` (`computeEmbeddings`), `scripts/generate-trajectory-fixtures.py` (`embeddings_anndata`); cellucid-r `R/session-computed.R`, `inst/reduced_dim_names.json` | `compute-methods-contract`, the golden's tests in both packages; browser `compute-first-class-embeddings.spec` |
| A null leaf | `data/kept/computed-store.js` (`storeUns`), the element writer (`nullElement`, `unsValue`), `data/anndata/write/changes.js` (`requireUnsValue`), `data/anndata/reader/compute-reads.js` (`unsValue`), `data/anndata/views/mounted.js` (`unsValueNode`) | `computed-store-contract`, `computed-copy-contract` |

#### The embedding references

| What | Code | Tests |
| --- | --- | --- |
| The embedding references | `scripts/generate-embedding-reference.py`, `scripts/compute-references.lock`, `scripts/palantir-reference.lock`; `tests/helpers/embedding-reference.mjs`, `tests/helpers/layout-quality.mjs` | the fixtures `tests/fixtures/compute/embedding-reference/` |

