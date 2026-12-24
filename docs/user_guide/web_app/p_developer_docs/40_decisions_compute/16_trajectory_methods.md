# Decision record: Compute, the trajectory's numerics and methods

## At a glance

- **What it is.** The trajectory's numerics and methods: the graph's weights and a locality order, its eigenpairs
  (one Chebyshev-filtered subspace iteration), the diffusion map, DPT and its root, PAGA, UMAP's spectral and PAGA
  starts, the shortest paths, an output stream held or spilled, Palantir's diffusion maps, programs and method, and
  gene trends, each against its reference; then the fixes of Palantir's numerics after the trajectory's gate.
- **Where it lives.** `numerics/linalg/` (`block.js`, `lu.js`, `sym-eigen.js`), `numerics/programs/` (`neighbor-weights.js`,
  `graph-eigen.js`, `paga.js`, `diffusion-pseudotime.js`, `spectral-start.js`, `paga-start.js`, `shortest-paths.js`,
  `multiscale-space.js`, `waypoints.js`, `palantir-order.js`, `palantir-fates.js`, `palantir-cells.js`,
  `gene-trends-pass.js`), `numerics/force-layout.js`; the methods `diffmap`, `dpt`, `paga`, `palantir-diffmap`,
  `palantir` and `gene-trends` in `app/compute/methods/` and `kernels/`; the references
  `scripts/generate-trajectory-reference.py` and `scripts/generate-palantir-reference.py`. Tests: `numerics-trajectory`,
  `numerics-graph`, the `compute-validation-*` files, browser `compute-determinism-*.spec`.
- **What binds it.** Two eigen drivers and one set of pieces (2026-11-24, the owner). UMAP's default start stays PCA,
  spectral and PAGA are options (2026-11-24, the owner's condition). Palantir's distance matrix is held where it fits
  the room and otherwise spilled to the computed store, with the same bits (2026-11-24, the owner). The adaptive kernel
  leaves a pair at distance 0 out, as Palantir does (2026-12-02).
- **Numbers now.** At Suo through the product (Chromium, shared, 8 workers): the diffusion map 13.0 s, DPT 1.1 s,
  PAGA 0.55 s, Palantir 18.1 s (39.7 s with its maps made first), gene trends of 5,103 genes 3.3 s.
- **Related.** The trajectory on the page (the root's pick, the controls, the PAGA overlay): {doc}`17_trajectory_on_the_page`.
  The after-trajectory fixes of other subsystems stand on their pages, as the part's opening lists. The elements these
  methods write: {doc}`13_results_travel`.

(compute-record-trajectory-numerics)=
## The trajectory's numerics: the graph, its eigenpairs and the trajectory methods

### What it does now

The second wave of Compute orders the cells along the paths the neighbor
graph suggests: the diffusion map (`diffmap`), diffusion pseudotime (`dpt`),
PAGA (`paga`), UMAP's spectral and PAGA starts, Palantir's diffusion maps
(`palantir-diffmap`), Palantir's pseudotime and fates (`palantir`) and gene
trends (`gene-trends`). Each is a method with
its kernel, built on programs of `numerics/programs/` that know nothing of
the app. This part says what the numbers are; the elements they are written
as are {ref}`compute-record-trajectory-structures`'s, and the page's side
{ref}`compute-record-trajectory-page`'s.

#### References

Every bar of the trajectory methods is taken from a reference made offline
and kept as a fixture in `tests/fixtures/compute/trajectory-reference/`. No
test runs scanpy, umap-learn or Palantir. Two generators make the fixture,
each in its own pinned environment, and each writes the same bytes when run
again (`--check` runs it again and compares):

- `scripts/generate-trajectory-reference.py` runs in `compute-references`
  (scanpy 1.11.5, umap-learn 0.5.12; no GPL package). On Pancreas' stored
  graph and on the PBMC's scanpy chain (genes in 3 cells, normalised to
  10,000, log1p, 2,000 `seurat` genes, PCA 50 by ARPACK, 15 exact
  neighbours) it writes scanpy's diffusion map (15 components,
  `random_state` 0), the root (below), DPT from it (`n_dcs` 10) with the
  velocity check, Pancreas' 15 exact neighbours' `distances`, umap-learn's
  spectral layout in 2 and 3 dimensions on the largest component, and the
  trustworthiness of umap-learn's layout from its own spectral start (300
  epochs, `min_dist` 0.5, three seeds). The PBMC's graph and PCA are written
  too, since no reader of the app makes them. Every cell and row is written by
  its original position.
- `scripts/generate-palantir-reference.py` runs in `palantir-ref`
  (`scripts/palantir-reference.lock`: Palantir 1.4.6, igraph 1.0.0, scanpy
  1.12.6; built by `.environments/bootstrap.sh palantir-ref`). Palantir and
  igraph are GPL; they run as black boxes for their outputs, in an
  environment kept apart from `compute-references` (Palantir's source is read
  as a reference, below; nothing of either is copied). scanpy's `tl.paga` needs igraph, so PAGA's reference
  is made here too; scanpy 1.12.6's PAGA v1.2
  (`_compute_connectivities_v1_2`, `_get_connectivities_tree_v1_2`) is line
  for line 1.11.5's (diffed: the only differences are in the v1.0 path, in
  `get_igraph_from_adjacency`'s default argument, which v1.2 passes, and its
  empty-graph guard). It writes PAGA by `clusters` on the stored graph's
  entries (symmetric) and on the 15 neighbours' distances (directed);
  Palantir's diffusion maps and multiscale spaces for five seeds; the root on
  `DM_EigenVectors[:, 1]`; the terminal states `find_terminal_states` gives
  for Alpha, Beta, Delta and Epsilon; five seeded runs from that root with
  those states (pseudotime, entropy, fates, waypoints) and their agreement
  with one another; the terminal states Palantir finds by itself; the
  velocity check over five roots; and Palantir's gene trends for the first
  seed.

**The root** (owner, 2026-11-23): the cell at the end of the first
diffusion component that varies on its category's connected part, facing
away from the part's other cells (or, with none, farther from the
category's median), ties to the smaller row. On Pancreas it picks original
position 561 on scanpy's diffusion map, and position 92 on Palantir's
`DM_EigenVectors[:, 1]`, which is also the cell Palantir's own `early_cell`
picks. On the PBMC, which has no labeling, every cell is a candidate and the
rule takes the end farther from the median: cell 9442.

#### The shared block pieces

`numerics/linalg/block.js` holds the pieces of a block eigen iteration that
do not know its operator, as pure functions a program's unit calls over its
run of rows, and a unit of one calls on the small matrices:

- over rows: the parts of a projection `Aᵀ·M` (`projectRows`), `M −= A·C`
  (`subtractRows`), `Y += A·C` (`addRows`); every part is one sum over the
  rows in ascending order, and an entry of `A` that is 0 adds no term (a dead
  column of a basis adds nothing, even against a value that is not finite);
- folds: the parts of a sum folded in part order (`foldParts`, `sumOfParts`),
  so a sum over a block's rows is the same bits on any gang;
- the Rayleigh–Ritz step on a basis's live columns (`rayleighRitz`: two
  columns of one block meet in the average of the projected matrix and its
  transpose, columns of two blocks in its upper triangle), the rank of the
  pairs that hold a direction (`ritzRank`) and the Ritz vectors
  (`ritzVectors`), on `sym-eigen.js`;
- SVQB (Stathopoulos & Wu 2002): the rotation that orthonormalises a block
  from its folded Gram matrix (`svqbRotation`), every step a row unit or one
  small unit;
- the sign rule's parts: each column's largest `|value|` and its row's key
  over a unit's rows, folded with ties to the smaller key (`largestOfRows`,
  `largestKeyOf`); a key is the row (PCA's genes) or `keys[row]` (a graph's
  cell in its locality order, whose tie goes to the smaller original
  position);
- the dead rules: `DEAD_BELOW` (2⁻³⁰: a norm after a backward-stable
  orthogonalisation, a Ritz value against the first) and 2⁻⁴⁰ of the largest
  eigenvalue of a Gram matrix.

Deflation against locked columns is the pieces in turn: the parts of `UᵀM`
by row groups, folded, `M −= U·(UᵀM)`, twice. PCA keeps its Krylov driver and
its Householder QR (`pca-krylov.js`); the graph's Chebyshev iteration is
`graph-eigen.js`'s.

#### The graph's weights and its locality order

- **`numerics/programs/neighbor-weights.js`**
  weighs a neighbour graph from the lists by one of a table of kernels
  (`KERNELS`, a row each: the phase that makes each list entry's directed
  strength, whether a pair of weight 0 is an edge, whether the lists are also
  written as scanpy's `obsp['distances']`; how a pair combines its two
  strengths is `pairWeight`'s case of the row's code):
  - `umap`: UMAP's fuzzy simplicial set, the same bytes as before
    (`w + w′ − w·w′`), with scanpy's distances matrix;
  - `adaptive`: Palantir's adaptive kernel: each cell's scale `σ_i` is its
    distance to its `scaleNeighbor`-th neighbour (its farthest, on a list
    that holds fewer), an entry's strength `exp(−d/σ_i)`, the pair `w + w′`
    (the kernel plus its transpose); an entry at distance 0 has strength 0
    (a pair of copies is no edge, as in Palantir), and at `σ_i = 0` every
    other entry 0 ({ref}`compute-record-after-trajectory`);
  - `distance`: the pair is its distance (the smaller of the two
    directions', the same number where both lists hold it), and a distance
    of 0 is an edge of length 0 (for shortest paths);
  - `perplexity`: t-SNE's joint affinities, read from a graph of distances by
    a second program of the module (`neighbor-graph-weights`;
    {ref}`compute-record-embeddings`).

  The common steps (the incoming lists, the union row by row with ascending
  columns, the same bits in both rows of a pair) are unchanged. The
  parameter `kernel` is required; `scaleNeighbor` is the adaptive kernel's
  and refused on the others. The summary is `{cells, entries, listed}`, and
  UMAP's adds the bisection's counts.
- **`numerics/programs/graph-order.js`** lays a graph out for the graph
  operators and the shortest paths: its connected components, largest first
  (equal sizes by their smallest vertex), each one contiguous range of rows
  (a segment) in the order a breadth-first search from its smallest vertex
  visits it; a vertex with neither an edge nor a weight of its own
  (`selfWeight`) is isolated, in no segment, placed last in ascending order.
  It reads the pattern only (`indptr`, `indices`) and writes `perm`
  (position → vertex), `inv`, `label` (each vertex's segment, −1 isolated)
  and `segStart`; its summary is `{segments, largest, isolated}`. Its phases
  are of one unit each, in steps of 2¹⁶ entries and vertices so a stop
  reaches the worker.
- **`numerics/programs/ordered-graph.js`**: the graph copied into
  `graph-order`'s order, each row's columns its neighbours' places, its
  weights as stored (the phases `offsets` and `permute`, 64 ranges of rows a
  unit each; 8 bytes an entry and 4 a vertex), and each vertex's weight to
  itself at its row where the graph has them (`rowSelf`, the diagonal a
  stored graph's reader hands apart), as a step of its own whose outputs
  (`rowStart`, `column`, `weight`, `rowSelf`) a later step reads linked. The eigen
  solver and the shortest paths both read their graph so, and the graph as
  made is let go when the step ends: no later step holds it beside its
  ordered copy. t-SNE's layout reads its P laid out the same way.
- `graph-input.js` gains `patternShapeOf` and `patternBuffers`, a program
  that reads which vertices are joined and no weight; `graphShapeOf` and
  `graphBuffers` are those plus the weights.

#### The graph's eigenpairs and the diffusion map

**`numerics/programs/graph-eigen.js`** finds the leading eigenpairs of a
graph's normalised operator `A = R(K + S)R` (`K` the weights, `S` each
cell's weight to itself, which a stored graph's reader hands apart):
`density` is scanpy's diffusion operator (`compute_transitions` with density
normalisation, then `transitions_sym`: `r_v = 1/(q_v z_v)`), `symmetric` the
normalised adjacency `D^{-1/2}KD^{-1/2}`. It reads the graph laid out in the
locality order (`ordered-graph`'s outputs) and `graph-order`'s four outputs,
linked in a chain, makes each row's strength, its scale `r` and the
unnormalised trivial vector (`z`, or `√d`) from the rows in that order (each
row's sum over its entries in the order the graph holds them, the same terms
in the same order as over the graph as made), and then:

- per segment of more than `max(smallSegment, 2·block)` rows, the iteration
  (Chebyshev-filtered subspace iteration, Zhou, Saad, Tiago & Chelikowsky
  2006; Zhou & Saad 2007): a block of `block − 1` columns beside the
  segment's trivial vector, which is known in closed form, locked, and
  deflated against twice before each orthonormalisation; Rademacher draws by
  vertex, column and a salt; SVQB, a dead column drawn again and the block
  orthonormalised again; `rounds` rounds of [the product `Y = AX`, the Gram
  `XᵀY` folded in group order, `rayleighRitz`, `X ← XW`, `Y ← YW`, a
  Chebyshev filter of degree up to `degree` on `[−1, θ_cut]`], and one more
  Rayleigh–Ritz step whose `YᵀY` gives each pair's residual
  `‖Ax − θx‖ = √(wᵀYᵀYw − θ²)`. The filter's degree is cut where it would
  amplify the top of the spectrum more than 2²⁴ times over the cut
  (`chebyshevDegree`). Every sum over rows is a part a group of 256 rows,
  folded in group order;
- every smaller segment by the dense eigen problem of its operator
  (`sym-eigen.js`), a unit a run of whole segments, in steps so a stop
  reaches the worker;
- the answer: `answer: 'top'` (the default) gives the `k` largest pairs of
  all segments, equal values by the segment's rank then the pair's place,
  the vectors at scope rows (0 on another segment's rows, NaN on a vertex in
  none, NaN in a column beyond the pairs the graph holds); `answer:
  'segments'` gives each vertex's row its own segment's pairs (a spectral
  layout), the summary's residual the largest over every part's pairs.
  `vectors: 'right'` (Palantir's) answers the right eigenvectors of the
  transitions instead (below).

**The method `diffmap`** (Neighbors and embeddings) chains `graph-order` →
`ordered-graph` → `graph-eigen` (`density`, `k = n_comps`, block `n_comps + 9`, degree 20, 8
rounds, small segments up to 160 rows), all recorded in the recipe, and
writes `obsm['X_diffmap']` and `uns['diffmap_evals']` (float64), both
intermediates. Its summary: `cells`, `components`, `unmade`, `segments`,
`isolated`, `eigenvalue_2` (the first eigenvalue below 1; 0 where none),
`gap`, `residual`, `products`. Its notes: components the graph does not hold,
more segments than half the components (scanpy warns of the same), cells
with no edge, a residual over 10⁻⁴.

#### PAGA

`paga` (Trajectory) is scanpy's `tl.paga`, model v1.2, with `sc.pl.paga`'s
layout made with the result. One program, `numerics/programs/paga.js`, one
worker, four phases:

1. **count**: each grouped cell's stored entries of the graph read, each an
   edge `u → v`: `es_i` every edge out of group `i` to a grouped cell,
   `e_ij` those to another group. The groups' pairs are gathered row by row
   with a sparse accumulator, then put in order by transposing twice: never
   a `K × K` array, so a labeling of many categories costs what its pairs
   cost.
2. **connect**: `v_ij = e_ij + e_ji`, expected `(es_i·n_j + es_j·n_i)/(n − 1)`,
   connectivity `min(1, v/expected)`, 1 where nothing is expected; float64
   in scanpy's order, so equal to scanpy's bit for bit.
3. **tree**: Kruskal's over the upper triangle by falling connectivity,
   ties by the smaller pair, with `numerics/union-find.js` (path halving,
   union by size, ties to the smaller root: no allocation).
4. **layout**: `numerics/force-layout.js`, Fruchterman and Reingold from the
   paper (k = √(1/V), repulsion k²/d, attraction w·d²/k, temperature 0.1
   falling linearly over 500 iterations, start draws keyed by seed, node and
   axis, coincident nodes pushed apart by k·2⁻²⁰ on the first axis), over the
   pairs at or above 0.01 (`reachesThreshold`), each pulled by its
   connectivity in the record's order (`layoutEdges`), in spans of about 2²⁰
   pair-steps a step so a stop reaches the worker (`forceLayoutStep`); a
   pair's connectivity is read as the float32 a record holds
   (`layoutConnectivity`), so PAGA and a start that lays a record out place
   the groups alike. The
   module holds the whole rule, parameters included (`requireGroupsLayout`),
   and UMAP's PAGA start calls the same functions
   ({doc}`01_methods_and_registry`, One home for each rule).

Every category is a group (a category with no cell: size 0, no edge, a
place), so row `i` of every output is category `i` of the field. A cell with
no category and its edges are not counted; a cell's entry to itself is not a
neighbor.

**The graph counted.** A graph input may declare `distances: true`
(`define-method.js`): the plan (`resolve.js` `distancesOf`) then reads the
graph's distances where it has them: of a computed neighbors result, its own
`distances` element; of the file, the matrix `uns[<record>]['distances_key']`
names, when the file stores it; of neighbors made in the same run, its
distances output, linked. Else the graph itself, each entry counted once each
way. The kernel records `counted` in the recipe and the summary's boolean
`distances` says which; a note says when the connectivities were counted. A
directed graph is read through a fill of its own
(`connectivity-edges.js` `directedCsrFromLines`, `fillGraph`'s `directed`):
each entry checked as the symmetric check checks one, no symmetry asked, a
stored zero kept (scanpy keeps a duplicate cell's zero distance, and PAGA
counts it), the diagonal left out.

**The groups.** `groups` is a labeling whose Automatic is `cluster`: a
clustering by its name (`field-roles.js` `clusterField`), else the first
categorical field in the ranked order. Leiden is made first only when the
dataset has no categorical field (the input's `makes`), on the same graph. A
labeling a step of the same run makes has categories known only once it is
stored: its plan says `categories: null` (the price takes √cells groups), and
`planSignature` includes the labeling, so the run plans PAGA again at its
turn with the exact categories.

#### The root and diffusion pseudotime

- **`numerics/trajectory-rules.js`** (pure) holds the rules that are
  decisions: when an eigenvalue is a connected part's own 1
  (`isDiffusionEigenvalue`, a tolerance of 10⁻⁶: scanpy hands its eigenvalues
  back in float32), scanpy's bound from which a component is added to a
  pseudotime unscaled (`UNSCALED_FROM`, 0.9994, scanpy's "account for
  float32 precision"), and the side rule of the earliest cell
  (`earliestIsSmallest`).
- **`numerics/programs/root-of-category.js`** finds a root: a cell named
  outright (its scope row), or the earliest cell of a category of a labeling
  on a diffusion map. The connected part that holds most of the category's
  cells (equal counts by the smaller label, the larger part); on it the first
  column whose eigenvalue is not 1 and whose values differ among the part's
  cells; the category's extremes with their rows, and the sums and counts of
  the category and of the part's other cells, merged in unit order; the
  median, only where the part holds no other cell. Where the category has no
  cell with an edge, or the part holds no component that varies, the root is
  the category's first cell. The calls are exported (`ROOT_PHASES`,
  `rootBuffers`, `chooseRoot`, a plan fragment delegated to with `yield*`),
  so a program that reads the root spreads them into its own and the map is
  read once; `ROOT_OF_CATEGORY` is the root alone.
- **`numerics/programs/diffusion-pseudotime.js`**: the root's calls, then
  `distance` (scanpy's `_get_dpt_row` in float64: the scaled terms
  `(λ/(1−λ)·Δψ)²` summed in column order, the unscaled ones apart and added,
  then `√`; a cell of another part than the root's, or a coordinate that is
  not a number, NaN; the root 0) and `scale` (over the largest finite
  distance, float32).
- **The method `dpt`** (Trajectory): options `root` (kind `cell`,
  required), `n_dcs` (10, at least 2), `diffmap` (a result of `diffmap`,
  made first), `graph`. Chain `graph-order` (the pattern alone) →
  `diffusion-pseudotime`. Writes `obs['dpt_pseudotime']` and `uns['iroot']`
  (the root's original position). The recipe records
  `{n_dcs, root: {field, category, cell}}`, the field by its stored key and
  the category as stored. Summary: `cells`, `root_cell` (one cell's value,
  withheld from an agent under names and summaries only), `reached`,
  `unreached`; notes for cells not reached and for a root with no edge.
  `too-few-components` refuses `n_dcs` above the map's components, and
  `root-part-at-one-point` a root whose connected part none of the components
  read varies on (below, "Refusals of the data, by code").

#### UMAP's starts

- **`numerics/programs/latent-start.js`**: the principal-component start
  moved out of `umap-layout.js` with its arithmetic unchanged (moments over
  fixed ranges of rows, a solve on one unit with `sym-eigen.js`, a
  projection to float32). Its output is in the latent's own units; a row
  that is not finite is NaN. More components than the latent has columns are
  refused (`latent-too-narrow`; {ref}`compute-record-embeddings`).
- **`numerics/programs/umap-layout.js`** takes a start (`start`, n rows of 2
  or 3) instead of a latent. Its `extent` phase counts the finite rows and
  finds each dimension's extremes, `stretch` writes
  `pos0 = (start − least)·10/span`, then the epochs, unchanged. Every start
  is stretched, as umap-learn stretches every start. One test (`rowFinite`)
  decides which rows have a place for both phases, and a row that is not
  finite is NaN throughout, so whatever program made the start, a
  non-finite row moves no other vertex.
- **`numerics/programs/spectral-start.js`**: the parts of at least
  `2·dim + 1` vertices (umap-learn's least, a prefix of graph-order's parts by
  size); each such part's box of its finite principal-component starts and
  of its eigenvectors 1 … dim; each of its cells mapped linearly from the
  eigenvectors' box onto the starts' box, axis by axis (along an axis the
  latent has no component for, a box about its centre as deep as the part's
  widest); every other cell
  keeps its principal-component start. A box is a minimum and a maximum, so
  the bytes are those of any order.
- **`numerics/programs/paga-start.js`**: each group's nearest group (the
  strongest connectivity, ties to the smaller group); the places, the
  record's own, or laid out by `force-layout.js` over the pairs at PAGA's
  threshold in the layout's dimensions; then scanpy's
  `get_init_pos_from_paga`, `pos_i − ½Δ + U·Δ` per axis with `U` a draw keyed
  by seed, cell row and axis; a group joined to none at its place; a cell of
  no group at the places' mean.
- **The method `umap`**: option `init_pos` (`pca`, the default, `spectral`,
  `paga`; More options), option `init_paga` (kind `result` of `paga`, shown
  only with `paga`, never made first). Chains: `pca`: [latent-columns] →
  latent-start → umap-layout; `spectral`: [latent-columns] → latent-start →
  graph-order → ordered-graph → graph-eigen (`symmetric`, `segments`, k = dim + 1, block 8,
  degree 20, 10 rounds, parts of at most 160 rows solved whole) →
  spectral-start → umap-layout; `paga`: paga-start → umap-layout. Recorded:
  `init_pos`; for spectral the solve's block, degree, rounds and small part;
  for PAGA its iterations and threshold. Summary by start: `start_parts`,
  `start_kept`, `start_residual`, `start_products`; `start_groups`,
  `start_ungrouped`, `start_laid_out`. A residual over 10⁻³ is noted.
- A `result` input may be hidden by its option (`resolve.js`
  `HIDEABLE_KINDS`): it is looked for by no one and recorded with no key. A
  result read whose maker writes a graph of groups is read as the parts its
  structure names (`structures.js` `STRUCTURES['uns.abstraction'].parts`): a
  shown one whole when the run is planned (`readPaga`), its size the kernel's
  and its groups' field the run's; one made again first in the same run (a
  UMAP whose PAGA was replaced) read stored, from what the run stored, once
  made ({doc}`09_mounted_view_and_reads`). Such a remake is refused, with
  why, only where the PAGA's groups were replaced too.

#### The shortest paths

**`numerics/programs/shortest-paths.js`** gives, for each of S sources,
every vertex's shortest-path distance over a graph of non-negative float32
lengths (a length of 0 is an edge): a row of `D` (float32, S × n, at scope
rows), `Infinity` where no path reaches, and the summary
`{finite, sum, sumSquares}` of the finite values (the standard deviation
Palantir's waypoint weights are scaled by). Inputs: the graph laid out in the
locality order (`ordered-graph`'s `rowStart`, `column`, `weight`, linked),
`inv` (`graph-order`'s, linked) and `sources` (scope rows, repeats allowed).
`D` is an **output stream** (below): written a block of rows a call, held or
spilled by the chain, read by later steps as a stream. Phases: `weights` (the
least positive length, the longest, and how many are no length: a graph
with any negative, infinite or NaN length is refused in words), `paths` (a
call a block of `D`, a unit a source), `summary` (the rows' counts and sums
folded in row order).

**What a distance is, and why the bits do not depend on the order.** A
distance is the least, over the paths from the source, of the path's float64
sum from the source outwards, each float32 length added in turn. Rounded
addition of non-negative numbers is monotone (`x ≤ y ⇒ fl(x + w) ≤ fl(y + w)`,
and `fl(x + w) ≥ x`), so a label-correcting search, which stops only when no
edge improves any distance, ends at that least sum: each distance it holds
is some path's sum, so no less than the least, and along the least path each
prefix's label is no more than the prefix's sum, by induction. So every exact
search (a heap's, the buckets', Floyd and Warshall's where every sum is
exact) gives the same bits, whatever order it takes vertices in, and any
worker may take any source.

**The queue: Dial's buckets** (Dial 1969). Buckets of width Δ on a circle of
B buckets; each vertex in at most one bucket, linked both ways, so a vertex
whose distance falls moves in constant time. The current bucket is taken as
a batch; what the batch puts back into the same bucket (an edge of length 0,
a length below Δ, a rounding) is its next batch. So each round of a bucket is
a Bellman–Ford round over it, the search is exact for any width, and the
width sets only the work.

- **The width**: the least positive length; where the longest length passes
  2¹² times the least, the longest over 2¹², which bounds the circle and the
  buckets a search passes.
- **The circle**: `⌈longest/Δ⌉ + 2` buckets (one turn plus the one rounding the
  index can take). No bucket holds vertices of two turns, and a distance's
  place is `b + (⌊d/Δ⌋ − k)`, less B once, with no remainder of a division.
- **Empty buckets** are skipped through a bitmap, 32 buckets a word.
- **Scratch**: `dist` f64, `next`, `prev` i32 (16 bytes a vertex), the
  circle's heads (16 KB) and its bitmap, in the arena.
- **Steps** of 2¹⁶ units of work: a stop or a lending reaches the worker
  within a step; the place a search keeps between steps is in its scratch.

**In WebAssembly.** The search (`paths`) is a WebAssembly kernel,
`scripts/wasm-numerics/shortest-paths.c` (`paths_start`, `paths_step`),
built with `neighbors.c` by `scripts/build-wasm-numerics.mjs` (pinned zig
0.13, `-O3 -msimd128 -ffp-contract=off`, no C library) into
`assets/wasm/numerics.wasm` (32-bit memory) and `numerics64.wasm` (64-bit),
the same source; the other phases stay JavaScript. The arithmetic is the
JavaScript's: the float64 sum of float32 lengths from the source outwards,
never contracted; a bucket's place as above; the row's sums in scope order.
The JavaScript search is the oracle only (`tests/helpers/shortest-paths-twin.mjs`,
one twin a C file, joined in `tests/helpers/numerics-twin.mjs`), held equal
to both binaries on every example under every cut. A chain with a
WebAssembly step lays its arena in a WebAssembly memory: the 32-bit build
below 4 GiB, the 64-bit one above it where the engine makes 64-bit memories,
and otherwise a price that says so (`kernel-run.js` `planFor`). A
WebAssembly program may write an output stream (its slots lie in the arena
on both transports), not read one.

**Blocks.** How many rows a block of `D` holds is the cut the run is handed:
by default 64 MiB of rows (`program.js` `OUTPUT_BLOCK_BYTES`; 29 sources at
Suo). No byte depends on the cut: the comparison runs the examples at blocks
of 1 to 4 rows, one row and every row.

#### An output stream, held or spilled

A kernel program may write an **output stream** (`numerics/program.js`,
`streams: {D: {output: {rows, row, type}}}`): a matrix of whole rows its
phases write block after block, which a later step of the same chain reads
as an ordinary stream. Palantir's waypoint × cell distances (1,201 × 561,947
float32, 2.70 GB at Suo) are the case it is for: written once by the
shortest paths, read by the pseudotime's refinements and by the fates once.
The plan decides where the stream lives, never the program:

- **Held** where the chain, all of it counted, fits the room the memory
  model leaves, on fewer workers where that is sooner than spilling it: the writer's slots hold every block in
  the arena and live until the last step that reads the stream, which reads
  it in place. Nothing is copied or filled.
- **Spilled** otherwise: two slots for the writing step only. Its first
  member hands each block on over a port once the plan names a later block,
  to the reader worker, which keeps it as the run's scratch in the computed
  store (`data/kept/computed-store.js` `spill`). Each later step that reads it
  is filled from there, traversal after traversal (`streamSpill`), as a pass
  is filled from the matrix.

The bytes are the same either way (owner, 2026-11-24): the reader's cut is
the writer's, a block's head is written by the engine from the cut alone, and
the comparison runs every example held and spilled under three cuts and two
slot counts, in one thread, reversed, and on gangs of 1, 3 and 8 over both
transports (`toy-rows-out`, `toy-rows-in`). The scratch is one file of the
origin-private file system in its own folder (`cellucid-run-scratch`), apart
from every kept thing, under a Web Lock from before it is made to after it is
removed; it is removed when the run lets it go (its end, a stop, a failure),
when the dataset closes, and, for a tab that died, by the next store's first
spill. Where the browser keeps no files for the page, or refuses the room,
the spill is refused (`SPILL_REFUSED`) and its bytes removed. The store's
write runs beside the writing step; each traversal of a spilled stream costs
the longer of its kernels and the store's read (stated as 0.8 ns a byte
written and 0.5 read, `kernel-run.js` `STATED_SPILL_NS`, until the page
measures its own).

**A block's rows are cut for its writers.** A block of an output stream is
cut to the bytes a slot should hold, then down to a multiple of the workers
that write it, never fewer (`numerics/program.js` `rowsCut`, `outputCutOf`;
the engine passes each step's members). A call's units are its block's rows,
and a call ends with its last unit: at Suo, 29 rows on 8 workers were four
rounds with three workers idle in the last, where 24 rows keep every worker
busy. No byte depends on the cut: every example of a program with an output
stream runs under several cuts, and the shortest paths under cuts of 1, 3, 7
and 100 rows and the default give one result.

#### Palantir's diffusion maps

**The method `palantir-diffmap`** (Neighbors and embeddings, beside the
diffusion map, titled "Palantir map") stands for Palantir's
`utils.run_diffusion_maps` and `utils.determine_multiscale_space`, Cellucid's
own implementation. Its chain: the neighbor search of the latent (`knn`
neighbors, the cell itself counted; exact under 5,600 cells, NN-descent
above, at the parameters `neighbors` records: `kernels/neighbors.js`
`searchRecipe`, `searchOf`), a copy through `latent-columns` first when a
step of the same run made the latent; `neighbor-weights` with the `adaptive`
kernel (`scaleNeighbor = ⌊knn/3⌋`); `graph-order`; `ordered-graph`; `graph-eigen`
(`symmetric`, `vectors: 'right'`, block `n_components + 9`, degree 20, 8
rounds, small parts up to 160 rows); `multiscale-space`. It writes
`obsm['DM_EigenVectors']`, `obsm['DM_EigenVectors_multiscaled']` and
`uns['DM_EigenValues']` (float64), all intermediates, under Palantir's keys.
The kernel graph is no element. Options: `pca_key` (a latent, Automatic the
mapped one, PCA made when none), `n_components` (10, at least 3), `knn` (30,
at least 3), `n_eigs` (null: the eigengap), the seed. Summary: `cells`,
`components`, `unmade`, `multiscale_components`, `eigenvalue_1`, `segments`,
`isolated`, `residual`, `products`, `recall_mean`, `recall_p01`,
`non_finite`; notes on the recall, the components the graph does not hold,
several parts, an empty space, cells with no edge, a residual over 10⁻⁴,
latent rows that are not finite.

- **`graph-eigen`'s `vectors: 'right'`**: the right eigenvectors of the
  transitions `R²(K + S)` are `ψ = R·φ`; a phase sums each column's
  `(r_v φ_v)²` a group of 256 vertices at a time, folds the groups in order,
  and `place` writes `f32(φ · r / ‖r φ‖)`, one rounding. The trivial vector is
  constant on its part (Palantir's `1/√n`); the sign is `φ`'s.
- **`numerics/programs/multiscale-space.js`**: of `graph-eigen`'s `vectors`,
  `values` and `segmentOf`, the multiscale space (Setty et al. 2019, eq. 5),
  chosen part by part: each connected part of the kernel graph keeps the
  first `nEigs − 1` of its own diffusion columns, `nEigs` given or by
  Palantir's eigengap over that part's own eigenvalues (its stationary 1,
  then its diffusion values), each scaled by `λ/(1 − λ)` and rounded once.
  The space is every part's kept columns in the map's order, each 0 off its
  part; on a connected graph that is Palantir's rule and columns. Its width
  is known only after `choose`.
- **On a map of several parts.** Palantir 1.4.6 has no rule for a
  disconnected graph (read as a reference: `utils.py`
  `determine_multiscale_space`, `core.py` `_connect_graph`): ARPACK returns a
  mixture of the parts' stationary vectors with eigenvalues next to 1, the
  eigengap runs over all of them, and `_connect_graph` joins the parts that
  are not reached to the start through the nearest cell. Cellucid keeps the
  parts apart, so a pseudotime is made on its root's part alone, and the
  faithful space for it is the one Palantir would make on that part's graph
  alone: its own eigengap over its own eigenvalues. That is root-independent,
  so a stored `DM_EigenVectors_multiscaled` serves every root and a file's own
  space is read as it is. An eigengap over every part's eigenvalues at once
  could keep only other parts' columns, and the root's part then had no
  coordinate that varies (a pseudotime of 0 throughout).
- **References name their package's language** (`define-method.js`
  `REFERENCE_PACKAGES`, `referenceCall`, `referenceLanguage`): `scanpy`
  (Python, `sc.`), `palantir` (Python, `palantir.`), `scry` (R, `scry::`).
  Before, every package but scanpy was taken to be R, so a Palantir method's
  lines and its reference fence were wrong; the reference page, the methods'
  words and the drift test now read the one table.

#### Palantir's programs

Three kernel programs and one pure module make Palantir's pseudotime and
fates (Setty et al. 2019, "Characterization of cell fate probabilities in
single-cell data with Palantir", Nature Biotechnology,
10.1038/s41587-019-0068-4, Supplementary Note 1):

- **`numerics/programs/waypoints.js`**: the multiscale space scaled column by
  column to [0, 1] (an output, `space`: every later distance is in it), the
  boundary cells (each column's smallest and largest, by the unscaled values:
  in float32 two values near a column's largest can scale to one, where
  Palantir's float64 `idxmax` still tells them apart), each named terminal
  category's cell (`endCells`: Palantir's `early_cell` rule, the columns in
  order and each one's largest cell before its smallest, the first of the
  category; −1 where none is), the start (the
  boundary cell nearest the root, or the root with `useEarlyCellAsStart`),
  max–min sampling column by column (`⌊W/L⌋` cells a column, `W` at least
  `max(3, L)`; the first drawn by position, each next the cell whose least
  distance along that column to the column's chosen cells is largest), and
  the waypoints: the start, then the sampled and boundary cells but the
  start, ascending by scope row. A row with a value that is not finite is no
  cell. A column of one value over the cells (another part's column, 0 on the
  root's part) has no boundary cells and samples none, and `L` in `⌊W/L⌋`
  counts the columns that vary, so the waypoints are those of the part's own
  columns, as Palantir's on that part alone; distances in the space are
  unchanged by a column of zeros. A distance along one column is the exact difference of two float32
  values, so the sampling is the same however it is cut. A round is a call
  of the gang over several units (`pick`); on a sample of one unit a
  column's rounds are one call (`sample`), the same round (`pickRound`) and
  the same bytes ({ref}`compute-record-after-trajectory`).
- **`numerics/programs/palantir-order.js`**: reads `sources` (the waypoints)
  and the stream `D`. Its first traversal gives each cell its nearest
  waypoint's distance `m_i`, the moments of the finite entries of `D`, and
  `τ⁽⁰⁾` (the start's row). Each refinement is one more traversal: each
  reached cell's weights `exp((m_i² − D_wi²)/2h²)` and weighted
  perspectives, added row by row; then `τ⁽ᵗ⁺¹⁾ = Σ W·perspective / Σ W` and
  the Pearson correlation with `τ⁽ᵗ⁾` over the reached cells. It stops past
  0.9999 or after `maxIterations − 1` refinements. Outputs: `pseudotime`
  (f32, scaled to [0, 1]; NaN where the start does not reach), `nearest`,
  `bandwidth`. A unit is a range of 2,048 cells and owns its cells' sums (on
  handed-over buffers they never travel).
- **`numerics/programs/palantir-fates.js`**: reads the space, the
  waypoints, the pseudotime, `nearest`, `bandwidth`, the named categories of
  the cells, their cells at an end and `D` once. The states (the waypoints,
  then the latest cell of each named category with no cell at an end the
  start reaches, where it is no waypoint); each state's neighbours and
  the chain; the stationary distribution and the terminal states (automatic
  only); the absorption (one unit, in steps); the projection (a traversal of
  `D`); the fates. Outputs: `fates` (n × b, b the terminal states), `entropy`,
  `terminals` (each terminal state's cell, −1 for a named category none of
  whose cells the start reaches).
- **`numerics/linalg/lu.js`**: `P·A = L·U` with partial pivoting (the
  largest entry on or below the diagonal, ties to the smaller row),
  right-looking, row-major, in a work the caller hands, a range of columns at
  a time (the same bits in any ranges), and `luSolve` for any number of
  right-hand sides. A column with no pivot is counted and left.

Palantir 1.4.6's source was read as a reference for what the paper leaves
open (owner, 2026-11-24; nothing copied or translated line by line):
`palantir/core.py` `run_palantir`, `_start_cells`, `_max_min_sampling`,
`_compute_pseudotime`, `_construct_markov_chain`,
`_terminal_states_from_markov_chain`, `_differentiation_entropy`;
`palantir/utils.py` `early_cell`, `find_terminal_states`,
`compute_kernel`, `diffusion_maps_from_kernel`,
`determine_multiscale_space`. What it settled:

| Question | Palantir 1.4.6 | Cellucid |
| --- | --- | --- |
| The space | `minmax_scale` of the multiscale space before everything | The same, in `waypoints`; a column of one value is 0, as scikit-learn's, and the sampling skips it |
| Waypoints a column | `int(num_waypoints / L)`, `num_waypoints ≥ max(3, L)` | The same |
| The weights (eq. 12) | Not the paper's `exp(−D²/σ)`: a Gaussian `exp(−½(D/h)²)` with Silverman's bandwidth `h = 1.06 · std(D) · N^(−1/5)`, `N` every entry of `D`, normalised over the waypoints | The same; `std` and `N` of the finite entries; the normalisation with `m_i` factored out |
| The perspective | `τ_w − D` where `τ_i < τ_w`, else `τ_w + D`; the start's row always adds | The same |
| The stop | Pearson over every cell of two successive pseudotimes `> 0.9999`, at most `max_iterations − 1` refinements | The same: the iteration runs on every cell |
| Normalisation | `(τ − min)/max(τ − min)` | The same; one cell's pseudotime is 0 |
| The chain's neighbours | `knn` neighbours with the state itself first; σ_i the distance at rank `min(⌊knn/3⌋ − 1, 30)`; an edge at distance 0 dropped | The same; the rank at least 1 |
| Edges kept | `τ_j ≥ τ_i − σ_i` | The same |
| Affinity | `exp(−z²/σ_i²·½ − z²/σ_j²·½)`, rows normalised | The same |
| `T_π` | `eigs(Tᵀ, 1)`: ARPACK's leading eigenvector | The lazy chain's 10,000 steps from the uniform distribution |
| The terminal rule | `ranks > norm.ppf(0.9999, median, MAD)`, weakly connected groups among them, each group's latest state mapped to its nearest boundary | The same; ties to the smaller state; never the start; a MAD of 0 cuts at the median |
| Absorption | Terminal rows absorbing, `B = (I − Q)⁻¹R` by `splu`, negatives to 0 | The same by `lu.js`; states that reach no terminal state left out (NaN) |
| Projection, entropy | `Wᵀ·B`, `scipy.stats.entropy` | The same; the weights over the waypoints that have a fate |
| Named terminal states | `find_terminal_states`: each category's `early_cell`, each component's argmax then argmin, the first of the category; cells added to the waypoints before `D`; a category with none skipped (or, given a seed, its latest cell from another category's cell) | The same rule; the cell is a boundary cell, so a waypoint and a source of `D`; ties to the smaller row. A category with none, or whose cell the start does not reach, takes its latest cell by pseudotime, a state of the chain beside the waypoints (Known limits) |

#### Palantir as a method

The method `palantir` (Trajectory, titled "Palantir";
`app/compute/methods/palantir.js`, `kernels/palantir.js`) runs Palantir's
pseudotime and fates on Palantir's diffusion maps (`palantir-diffmap`:
`DM_EigenVectors`, `DM_EigenVectors_multiscaled`, `DM_EigenValues`, made
first when none is mounted or stored). It writes Palantir's keys:
`obs['palantir_pseudotime']`, `obs['palantir_entropy']`,
`obsm['palantir_fate_probabilities']` (a data frame, a column a fate) and
`uns['palantir_waypoints']` (the waypoints' original positions in the store,
cell names on a saved object). Options: `root` (kind `cell`, required),
`terminal_states` (kind `categories`; null: found), and under More options
`num_waypoints` (1,200), `knn` (30), `max_iterations` (25),
`use_early_cell_as_start`, `diffusion` (a result of `palantir-diffmap`),
`pca_key`, `n_components` (10) and the seed.

The chain: **`palantir-cells`** → `waypoints` → `latent-columns` → the
neighbour search (`knn − 1` other cells, exact under 5,600 cells) →
`neighbor-weights` (`distance`) → `graph-order` → `ordered-graph` (the graph
laid out in its locality order, a step of its own so the graph as made is let
go before `D` is held) → `shortest-paths` (`D`, an output stream) → `palantir-order` → `palantir-fates` → **`codes-at`** (only
where the terminal states are found).

- **`numerics/programs/palantir-cells.js`** reads the root's field's codes,
  `DM_EigenVectors` with `DM_EigenValues`, the multiscale space and, where
  categories are named, the named field's codes. It reads a column of the
  maps only where its eigenvalue is a number (a column past the pairs a
  scope of few cells holds is NaN), so a scope of fewer cells than the
  components runs ({ref}`compute-record-after-trajectory`). A cell's connected part is
  the first stationary column it is not 0 in (`graph-eigen` solves each part
  apart, so its stationary right vector is constant on the part and 0 off
  it); a map with no stationary column (another writer's) is one part. On
  those parts the root is found by the root rule, `root-of-category.js`'s
  calls spread in, on the map's first diffusion component. It then writes the
  multiscale space with the rows of every other part NaN, so the waypoints,
  the neighbour graph, the shortest paths, the pseudotime and the fates keep
  to the root's part (the parts are never joined), and each cell's place
  among the named categories. Its summary counts the cells outside the root's
  part (`outside`, said in the notes). A root whose part, of more than one
  cell, lies at one point of the space (`graph-eigen` answers the `k` largest
  pairs over every part, so the maps may hold none of a small part's
  components) is refused in words that say to make the maps with more
  components, rather than given a pseudotime of 0.
- **Rows of the maps that are not finite** (cells with no latent value, or a
  file's maps) are no cells all the way through: `palantir-cells` keeps them
  NaN, `waypoints` never samples them, and both neighbour searches leave a
  row that is not finite out. They have no pseudotime or entropy and are
  counted as unreached. Palantir 1.4.6 stops on them in its neighbour search
  (`ValueError: Input X contains NaN`).
- **`numerics/programs/codes-at.js`** gives the root's field's codes at the
  terminal cells `palantir-fates` found: a found fate is named by its cell's
  category (`Beta`, `Beta_2` for a second of one category, `cell_<position>`
  for a cell of none; `kernels/palantir.js` `fateNames`). The page never holds
  the field's codes.
- **The search reads a copy of the scaled space** (`latent-columns`): the
  approximate search permutes its latent's rows in place, and `palantir-fates`
  reads the space after it.
- **A chain in two parts** (`app/compute/chain.js` `part`, `partSteps`;
  `run.js` `openSecondPart`): how many waypoints there are is known only once
  they are sampled, and `D` has one row a waypoint, while the engine plans
  every length when a chain opens. A second chain opens once the first two
  steps ran, its inputs from them handed over at the length they were made
  (the scaled space, the waypoints, the named codes, which cross through the
  page once). A price plans both parts as one chain at the bound, and each
  second part again on its own chain, as the run opens it (`price.js`
  `secondPartOf`); the run
  opens the first part with its own steps alone (`chain.js` `openingSteps`),
  so sampling the waypoints does not hold the arena of `D`. What the second
  part reads of the first is a fact of the method (`MethodSteps.carries`,
  `carriesOf`).
- **The multiscale space's width of maps made in the same run** is known only
  once made: a plan of the run that makes them holds its width as null
  (`resolve.js` `resultWidths`); `price.js` `chainSplit`, by which the run
  opens its chains, cuts the chain before
  such a plan and after a method in two parts, and when its chain opens the
  width is read from the stored result's record (`sizedResults`).
- **`D` held or kept aside**: the step declares `streams: {D: {output:
  true}}`, its readers `{from}`; the run hands a taker (`computedSpill`) and
  fills (`computedStreamSpill`) called only where the engine keeps `D` aside,
  and drops the scratch when the method's steps end however they end. A
  refused spill is said as a sentence.
- **The price of `D` kept aside.** The price plans Palantir's two parts as one
  chain at the most waypoints a run can make (the declared bound,
  `num_waypoints` and the boundary cells); the run plans its second part once
  its first has made the waypoints, often fewer (on He, about 1,000 of the
  1,200 asked). Whether the distances are held or kept aside follows those
  lengths, so the price cannot know which the run will do: where the bound
  does not fit the room it says "may keep up to … aside in this browser's
  storage while it runs", from the same bound as its time and memory, and
  never that the run will (`price.js` `wordsOf`, `bounded`: a chain with a method
  in two parts). A chain in one part says "keeps … aside". Found at wave 2's
  gate: on shared memory, in a room just under what the bound holds, the price
  said "keeps 329 MB aside" and the run held its distances, spilling nothing;
  handed over, every member holds the distances, so the same room made the run
  spill. The long-day spec takes its spilling room from what a run holds (the
  run's own part of the working set while its chain runs, at the waypoints it
  made), less half the distances' rows, not from the price.
- **What the engine keeps for its caller.** An output is handed out while the
  chain's arena holds it as its step left it (the engine's `heldUntil`,
  {ref}`compute-record-engine`). `chain.js` `outputsWanted` is what a method
  gives, reads and carries to its second part; `outputsLeaving` names, before
  each step, those the open chain no longer holds once that step starts (from
  its `heldUntil`: `heldOn`), and the run reads them into the page then
  (`run.js` `readLeaving`). The run, its second part (`openSecondPart`) and
  the examples' twin (`tests/helpers/kernel-examples.mjs`) read the one list.
- **The diffusion maps' eigenvalues are an array.** `diffmap` and
  `palantir-diffmap` write `diffmap_evals` and `DM_EigenValues` as the array
  itself (an `uns` leaf, `computed-format.js` `unsLeaf`), as scanpy and
  Palantir do, so a later run reads them back from the store.
- **Gene trends follow a Palantir pseudotime's fates**: an output of the
  cells may name the data frame its lineages are the columns of (`lineages:
  'fates'` on Palantir's pseudotime; `define-method.js` checks it is a frame
  of the cells the method writes once). `resolve.js` `lineagesOf` reads it for
  a computed pseudotime: the lineages are the frame's columns, and each cell's
  row of the frame its weights. A stored pseudotime is one lineage, `all`.
- Its summary's `root_cell` and `start_cell` are one cell's value
  (`cellValue`); its diagnostics are `by-group` (the pseudotime and the
  entropy by the root's field's groups) and `fates`
  ({ref}`compute-record-trajectory-page`). `terminal-is-root` refuses the
  root's category named as a terminal state.

#### Gene trends

- **`numerics/loess.js` takes prior weights** (dloess's `weights`,
  scikit-misc's `loess(…, weights=)`): each design row is
  `√(π·(1 − r³)³)` for a prior weight `π ≥ 0`; a point of weight 0 counts
  among the `q` neighbours and carries nothing; a window in which no point
  carries weight has no fit (NaN; dloess refuses). Without weights the
  arithmetic is the unweighted fit's, operation for operation.
- **`numerics/programs/gene-trends-pass.js`**, a matrix pass (by cells or by
  genes in the same bits): the pseudotime's least finite value over the
  scope and each lineage's end (the largest pseudotime of its own cells, a
  weight above 0.7; every cell where no weights are given); each pass row's
  bin in each lineage, its factor and its weights; each lineage's and bin's
  weight; one traversal of `S = Σ w·x` a gene, lineage and bin and
  `Q = Σ w·x²` a gene and lineage, `x` the analyses' value (log1p of the
  normalised count) or the value as stored, a value not finite left out and
  counted; the fit (the bin means `S/W` smoothed by a local linear loess over
  the lineage's centres with `W` as prior weights; the strength
  `1 − (Q − 2Σ t·S + Σ t²·W)/(Q − (ΣS)²/ΣW)`, no second traversal; the peak,
  the centre of the trend's largest bin, ties to the earlier); and each
  lineage's numbers placed at the genes' var positions, NaN for a gene not
  selected, so each lineage's stored element is a view of the outputs read
  into the page.
- **The method `gene-trends`** (Trajectory): options `pseudotime` (kind
  `pseudotime`), `use_mask` and `genes` (as PCA's: the selection, made first
  as highly variable genes where there is none), `n_bins` (100), `span`
  (0.1), `matrix`. Chain: `matrix-totals` where the cells' totals are summed,
  then `gene-trends-pass` over the selected genes. Writes, for each value of
  the recorded list `lineages` (`each: {list: 'lineages'}`):
  `varm['gene_trends_<lineage>']` (its columns the centres, as Python writes
  a float, `pythonFloatText`), `var['gene_trend_strength_<lineage>']`,
  `var['gene_trend_peak_<lineage>']`. The recipe records the pseudotime read
  (Automatic's choice), the values, the target and the totals, the bins, the
  span and the lineages.
- **The pseudotime input** (`resolve.js`): named, or Automatic
  (`candidates.js` `automaticPseudotimeKey`), read for the open cells and
  refused with the option's label where it is no field, not numeric, a field
  of one's own, or holds fewer than two values on the cells computed on. A
  column of `obsm` may be given ({ref}`compute-record-trajectory-structures`).
- **The keys of a run** (`resolve.js` `keysOf`) read the stored keys of every
  group a declared output is in, a family over a list too.

#### Refusals of the data, by code

- **A program refuses the data by a code, never words.** `KernelRefusal`
  lives in `numerics/refusal.js` (a kernel's refusal of a recipe and a
  program's refusal of the data it read are one idea), a code and its facts;
  the method words each code (`refusals`). It crosses the pool's wire whole
  (`utils/error-wire.js` keeps `facts`; `worker-pool.js` rebuilds the class),
  and `run.js` `ended` says one met during the run in the method's words, as
  `resolve.js` says one the plan meets. Words in a program would also be its
  method's kept-code fingerprint (a rewording would remake every kept result).
  Before, `palantir-cells`' refusals reached the person as "Palantir stopped
  before it finished: Program 'palantir-cells': … Nothing was added; run it
  again."
- **DPT on a root's part none of the components read varies on** is refused
  (`root-part-at-one-point`, the part's cells and the components read), as
  Palantir's cells refuse a part at one point of its space. Before, every
  cell of that part was written 0, silently; scanpy divides by 0 there and
  writes NaN. It happens on a graph of several parts, where the first `n_dcs`
  columns of the map are other parts' (the map answers each part's
  stationary pair first): on the four-part planted page, `n_dcs: 2` from the
  last group's earliest cell. The words offer more components, or a map of
  more.
- **Palantir on maps whose multiscale space has no column** (maps that hold
  each connected part's stationary component alone: as many parts as
  components) is refused in its words (`no-space`) wherever the width becomes
  known: the plan reading kept or stored maps, or the chain laid out after
  the step that made them (`kernels/palantir.js` `widthsOf`, the one place the
  widths are read). Before: "Program 'palantir-cells': dims is the
  multiscale space's columns, 1 or more, not 0." `palantir-diffmap` already
  lands such maps with the note "No diffusion component was made".
- **Gene trends along a pseudotime of no value or one value over the
  scope** are refused by the pass before its traversal (`no-pseudotime`,
  `one-pseudotime`), in the words the plan uses for a field whose values it
  reads (`resolve.js` `pseudotimeNamed`); the pass meets them only for a
  computed pseudotime this browser did not hold when the run was planned.
  Before, such a run wrote a grid of one centre, whose frame's columns all
  print alike and the store refuses: computed, then lost. Every grid now runs
  from `low` to an end above it.
- **Examples.** DPT's "a category whose cells all lie apart" varies in its
  last component on the second part (its old form is the refusal); gene
  trends' "one pseudotime for every cell" is "a pseudotime of two values",
  and "no cell has a pseudotime" is a refusal, held by the validation test.

#### A matrix input says its row

An input of several values a cell declares `row`, the values of one cell
({ref}`compute-record-engine`). The reader hands the rows of an `obsm`
element over in the order it reads them, each piece naming the rows it holds,
so whoever places a piece must know how long a row is; the reader refuses a
target whose `row` is not the element's width (`compute-reads.js`
`fillObsmRows`). Gene trends' `weights` (a cell's weight in each lineage) is
declared `row: S.L`. It was declared without one, so gene trends along a
Palantir pseudotime with two or more fates always stopped; with one fate a row
of 1 is right, which is all the page tests ran. No test saw it because every
executor and harness took the row from the program's own declaration (a row
of 1 is a legal cut of any array), so an example with three lineages gave the
same bytes everywhere; only the reader knows the element's width. What now
would:

- `numerics-programs` asks each program for its buffers with one cell more;
  an input that grows by `w ≥ 2` must declare `row: w`. It needs no list: a
  new program's matrix inputs are checked by its examples.
- The methods' examples (`tests/helpers/kernel-examples.mjs` `runOnChain`, the
  Node test and the determinism specs in three engines) hand the rows of an
  `obsm` element over as the reader does: the last rows first, every piece
  naming its rows, refused where the target's rows are of another width.
  Which fills those are is one predicate, the price's own (`price.js`
  `readsObsmRows`).
- Examples with several: gene trends along three fates, a Palantir run that
  finds two terminal states (a planted Y), Palantir's diffusion maps of one
  connected part with three multiscale columns; and a page test of Palantir
  with two named states, then gene trends along it, each lineage's frame
  equal bit for bit to one thread's run on the fates the result holds.

The check over every program found no other input, and no output whose row
is wrong. An output's `row` only says where its pieces are cut; two are of a
width known once the run ended (`multiscale-space` `space`, `palantir-fates`
`fates`, cut to the columns made) and declare none, which is right: the store
joins pieces at any element.

(compute-record-after-trajectory)=
#### After the trajectory: Palantir's numerics, the price's parts, the overlays' settings and one home for each rule

The trajectory's wave left defects that its gate found and wrote down rather
than fix in a fix round. Each was traced again on the tree as it stood, fixed
as a class and held by a test that failed before the fix. This part records
what each fix of Palantir's numerics and of the comparer's example inputs does
now and why. The fixes of other subsystems stand on their pages: a result's
words, the single homes and drift on {doc}`01_methods_and_registry`; the tests
and their tooling on {doc}`02_budgets_and_acceptance`; kept data made again on
{doc}`08_computed_store`; an element read as parts, a feed read stored, a stored
set that cannot be read and a MuData modality with no matrix on
{doc}`09_mounted_view_and_reads`; the price's parts on
{doc}`11_run_queue_and_price`; the overlays' settings on
{doc}`17_trajectory_on_the_page`.

##### Palantir on fewer cells than its diffusion components

`palantir-cells` reads a column of Palantir's diffusion maps only where it
holds a pair: where its eigenvalue is a number. `graph-eigen` writes a column
past the pairs a graph holds (a scope of fewer cells than the components
asked) as NaN, eigenvalue and values, and such a column is read as none. A
cell has coordinates where every column that holds a pair is a number in its
row, and a map that holds no pair places no cell. The stationary columns (the
parts) are counted among the columns that hold a pair.

Before, a row with any NaN had no coordinates: with 2, 3 or 5 cells and the
default 10 components every cell, the root first, was unplaced, and the run
was refused (`root-unplaced`) with the advice to make the maps with more
components, which was false (the root had coordinates) and wrong (more
components add more NaN columns). Now 2, 3 and 5 cells run, every cell reached
and ordered over [0, 1] (2 cells: 1 refinement; 5 cells: 2).

The refusals say their causes. `root-unplaced`: the root has no edge in the
maps' graph, or the maps hold no component of its part; the advice of more
components is given for the second only. `no-space` (the multiscale space has
no column): each part of the graph holds only its stationary component, and
more components help. One cell is refused before that, by its neighbor search
(`too-few-placed`), and so are copies of one cell (`one-place`): more components
would help neither. A scope of two or more distinct cells always holds a pair
per cell (2 cells hold 2), so a refusal "the scope holds fewer cells than the
components asked" would be untrue.

##### The adaptive kernel at distance 0

`neighbor-weights`' `adaptive` kernel gives an entry at distance 0 (a copy of
the cell) strength 0, so a pair of copies is no edge. A cell's scale still
counts its copies, and at a scale of 0 every other entry is `exp(−d/0) = 0`,
so such a cell is weighed only by the cells that list it. The `umap` and
`distance` kernels keep their rules (umap-learn's strength 1 at `rho` or
nearer; a distance of 0 an edge of the shortest paths' graph).

Palantir 1.4.6's `compute_kernel` (its default scanpy backend) builds `W` from
scipy's `find` of scanpy's distances, which drops a distance stored as 0: a
pair of copies gets no kernel entry, whatever the scale. The kernel's limit
(strength 1 at distance 0) that Cellucid took before is not what Palantir
computes, and Palantir is the reference the method is validated against. A
duplicate's twin adds no weight that their shared neighbours do not carry.

**What it means for duplicate cells.** Palantir leaves a pair out only where
scanpy's distance comes out exactly 0. scanpy computes a Euclidean distance as
`‖x‖² + ‖y‖² − 2x·y`, which leaves two copies of a cell of large norm a
distance of rounding size: on Pancreas's `X_pca` with cell 0 copied twelve
times, scanpy stored 6.7·10⁻⁷ between the copies (0 between cell 100 and its
two), the row's scale became that rounding distance, and Palantir weighed
each copy `exp(−1)` each way. Palantir's kernel at copies therefore depends on
the rounding of its distance. Cellucid's search computes the difference of the
coordinates, exactly 0 for copies, and always leaves them out; where scanpy's
distance is 0, the two agree.

The reference (`scripts/generate-palantir-reference.py`, `duplicates`) is a
planted latent with cell 0 copied twelve times and cell 100 twice, written
beside Palantir's eigenvalues. The generator refuses a latent where scanpy's
distances between the copies are not 0, so the reference holds the case it
claims. `compute-validation-palantir-diffmap` holds Cellucid's eigenvalues to
it within twice Palantir's spread over seeds, the Pancreas test's rule.

##### Palantir's refinement count, checked

Palantir 1.4.6's `_compute_pseudotime`, run as a black box on Cellucid's own
inputs (the multiscale space Cellucid made, scaled as `run_palantir` scales
it, Cellucid's start and waypoints), counts the same refinements as Cellucid
on every input tried (Measurements). Both count a loop that compares two
successive pseudotimes and stops past 0.9999, at most `max_iterations − 1`
times; on Pancreas the first pass from the start's row of `D` already agrees
with the second. Nothing changed. The reference records each run's
refinements (`runs[].refinements`, from the lines Palantir prints), and the
Pancreas validation holds Cellucid's count at each seed to it.

##### Palantir's waypoints: a round of every column a call

A column's max–min sampling is a run of rounds, each round's farthest cell the
next round's input, and no column reads another's. So a call of the gang
(`pick`) makes a round of up to 16 columns at once (`COLUMNS_A_CALL`, a cut of
the data), the units' farthest cell of each column merged in unit order; on a
sample of one unit (fewer than 4,096 cells, a rule of the data) it makes every
round of them, the one unit knowing each round's farthest cell itself. Each
cell's least distance along each column of the call, and whether it is chosen,
are its unit's own (owned state), so a round hands back each column's farthest
cell and nothing else; the first member gathers the chosen marks once, for the
list. The boundary cells are marked in a column's first round. Each column's
rounds run the same arithmetic in the same order, so the bytes are those of a
call a round of one column (`pickRound`, the one function). At Suo's 1,200
waypoints over 10 columns that is 120 calls instead of 1,200, each sending a few
numbers a member: handed over, 18.0 → 0.4 s in Chromium (Measurements, "The
waypoints a round of every column").

##### The comparer's example inputs

Two example inputs the comparison across engines digests were built with
`Math.sin` and `**`, which IEEE 754 does not fix to the bit. `waypoints`'
`exampleSpace` draws its curves from Chebyshev polynomials by their
recurrence (`+ − ×` alone), and gene trends' example fates cube a draw by
multiplication. No other example builder in `numerics/` or `app/compute/`
calls a transcendental (`paga.js`'s `Math.log2` is in a work count, which
reaches the price, not bytes). `exampleSpace`'s noise also lifted its curves
above the 1 that `exampleNamed` plants as column 0's largest value, so the
example's float32 tie "at column 0's largest value" was a tie between two rows
in the middle of the column; the curves now stay within [−0.95, 1), the
planted rows are column 0's two largest, and the test asserts that first.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-23 | A root records its cell and its category in a named field; replayed on another dataset, the root is the earliest cell of that category, by the extreme of the first diffusion component inside it, facing away from the part's other cells; the rule reads no sign (owner) | A solver's sign convention never moves the root: on Pancreas the rule picks cell 561 on scanpy's ARPACK map and on Cellucid's Chebyshev map, whose signs differ | A rule that reads the component's sign |
| 2026-11-24 | Two eigen drivers and one set of pieces: PCA keeps its block Krylov iteration and Householder QR; a graph's eigenpairs are a Chebyshev-filtered subspace iteration; what both do alike is `linalg/block.js` (owner: "Yes, two drivers") | PCA's block Krylov iteration on Suo's graph took 252 s for 30 products on one thread, 97 % of it orthogonalisation against a basis of cells × 144 columns, and did not converge (largest angle sine 0.95); a Chebyshev filter orthonormalises once a round | One `block-eigen.js` driver for both |
| 2026-11-24 | The shared module is pure functions below the phases, not phase factories | Each program's phases differ in what a call writes, what it sends and which scratch it names, all of which the engine checks per phase; a shared phase would take every one of those as a hook. PCA's phases, buffers, plan and arena are unchanged (`buffersOf`, `shapeOf` and `workOf` compared equal on every cut of every example) | Phases and plan fragments a program spreads into its own |
| 2026-11-24 | PCA keeps Householder QR; a graph's block is orthonormalised by SVQB | PCA's rows are the selected genes, so a `G × l` Householder decomposition in one unit is cheap and backward stable; a graph's rows are cells (561,947 at Suo), where one unit of Householder is a serial second a call, and SVQB's steps are row units | One orthonormalisation for both |
| 2026-11-24 | SVQB's dead rule is 2⁻⁴⁰ of the largest eigenvalue of the scaled Gram, not (2⁻³⁰)² | The Gram matrix squares a block's condition, and its eigenvalues are known only to about 2⁻⁵² of the largest: a rank-deficient block of 12 columns gave its dependent directions 2⁻⁵¹·⁷ to 2⁻⁵⁴·⁹ at 3,000, 100,000 and 562,000 rows alike; under 2⁻⁶⁰ they counted as live and became columns of noise | (2⁻³⁰)² |
| 2026-11-24 | The sign rule's ties go to the smaller key | PCA's genes come in ascending order, so it is PCA's "first of ties"; a graph's rows are in a locality order, and the key is the cell's original position | Ties to the smaller permuted row |
| 2026-11-24 | `fuzzy-graph` is renamed `neighbor-weights`, a program with a table of kernels | It weighs a neighbour graph by any kernel of its table; a new kernel is a row | A program a kernel |
| 2026-11-24 | One graph-only locality order, breadth-first from each component's smallest vertex | The neighbour search's leaf order made the product 1.11× faster, under the 1.2× the order of the leaves had to earn; a stored graph has no leaf order, and one order source is one path. Reverse Cuthill–McKee was 1–4 % faster a product and cost 0.6 s more to make: at 150 products, 0.6 s to save at most 0.05–0.3 s | The leaf order where a run searches; reverse Cuthill–McKee |
| 2026-11-24 | Each component a contiguous segment, the largest first | A component's eigenvectors and shortest paths live on it alone; segment by segment every sum stays inside a segment, and small segments are solved dense. The order is the graph's alone, so a recipe gives the same rows on every engine | One order over the whole graph |
| 2026-11-24 | Palantir's adaptive kernel: `exp(−d/σ_i)` with `σ_i` the `⌊knn/3⌋`-th neighbour's distance and `K = W + Wᵀ`, identified on Palantir's own eigenvalues and then confirmed in its `compute_kernel` | On Pancreas (`X_pca`, exact 30-NN lists) every reading of the paper's eq. (2) was compared by the top 10 eigenvalues of `D⁻¹K`: this form matches to 2.5·10⁻⁷, under Palantir's own spread between seeds (9.5·10⁻⁷); `exp(−d²/σ_i²)` to 1.3·10⁻³, the symmetric `(σ_i + σ_j)` forms 7·10⁻³ to 3·10⁻², other neighbours 2·10⁻⁴ to 1·10⁻³. Eq. (2)'s factor is not in Palantir's code and does not change `D⁻¹K`. A pair at distance 0 is no entry, as Palantir's `find` drops a stored zero; a scale of 0 weighs every other entry 0; on a short row the scale is the row's farthest neighbour | The paper's text as extracted |
| 2026-11-24 | The distance kernel keeps a distance of 0 as an edge | It is the graph of Palantir's shortest paths; a duplicate cell is at length 0 from its copy, and dropping the edge would make the copies unreachable from each other | Dropping zero distances |
| 2026-11-24 | The diffusion map's eigenpairs by Chebyshev-filtered subspace iteration at block `k + 9`, degree 20 and a fixed 8 rounds, the residual reported | At most `9 + 8·19 = 161` products; the degree rule makes 150 on Pancreas, the PBMC and Suo. No tolerance stop: the work is a function of the recipe, so a share never costs more than a larger share | A tolerance stop |
| 2026-11-24 | The residual note's bar is 10⁻⁴ | The defaults end at 3·10⁻⁸ (Pancreas, the PBMC) and 7.4·10⁻⁷ (Suo): none carries a note. The residual's own floor is about 10⁻⁸ | |
| 2026-11-24 | The largest eigenvalues, not the largest magnitude | The filter damps `[−1, θ_cut]`, so the operator is not shifted; Rayleigh–Ritz orders by value. A documented difference from scanpy's ARPACK | The largest magnitude |
| 2026-11-24 | Components are segments, each with its locked trivial pair; a vertex with no edge and no weight of its own has no coordinates (NaN), counted as `isolated` | A segment's eigenvalue 1 is its own and the global order is fixed by a rule (ARPACK mixes the degenerate eigenspace arbitrarily); scanpy divides by zero on such a vertex | Mixed stationary vectors; zeros |
| 2026-11-24 | A segment of at most 160 rows (or twice the block) is solved dense | One thread crosses between 160 and 192 rows (Measurements); a segment iterated always has more than twice the block's rows | |
| 2026-11-24 | The iteration's start draws are keyed by the vertex's scope row, not its original position | The run hands no cell positions to a kernel; the eigenvectors are the operator's to the iteration's accuracy whatever the start, and the draws fix only the last bits | Keys by original position |
| 2026-11-24 | The graph laid out once in the locality order, a row's sum taking its entries 64 at a time with each entry's `w_e · r_q` made once a piece and the columns in local variables; `YᵀY` only at the last step | 57 ms a product at Suo against 85 ms with the sums through a scratch lane; each column's sum is its entries' terms in their order, so the bytes are those of the plain loop. Only the last Rayleigh–Ritz step needs residuals | Sums through a lane; `YᵀY` each round |
| 2026-11-24 | Eigenvalues are float64 in `uns['diffmap_evals']` | They are computed in float64 | scanpy's float32 |
| 2026-11-24 | PAGA counts the entries of the neighbors result's `distances` where it exists (scanpy's v1.2), else each entry of the connectivities both ways, and says which | scanpy's PAGA reads `distances`; a file or a push with only connectivities still has a PAGA, said apart | Refusing a graph with no distances |
| 2026-11-24 | PAGA's groups' pairs ordered by two counting transposes | Linear time in place; the 64-bit radix sort of the design allocates beside the program's buffers | `radixSort64` |
| 2026-11-24 | A labeling a step of the same run makes is read with its categories when PAGA's turn comes (the run plans PAGA again) | The program needs the categories' count to size its outputs and the price to know its work; one rule | Reading them at the end of the run |
| 2026-11-24 | The root's earliest cell: the part with most of the category's cells, its first column that varies there | A category inside a small separate part is rooted there; in a map whose parts are solved apart a column of another part is 0 on this one. Equal counts go to the smaller label, so the rule is a function of the data | The largest part; the first eigenvalue below 1 |
| 2026-11-24 | The root's calls are spread into the program that reads the root, not a second step | A chain links outputs, not inputs: two steps reading the map would fill it twice (34 MB twice in the arena at Suo) | Two steps of one chain |
| 2026-11-24 | A result read element by element: each part is its maker's output of that role, or what the maker reads into the page (`chain.js` `madePart`) | The eigenvalues are read into the page for the diffusion map's summary and linked in the arena for DPT, so no array crosses twice | |
| 2026-11-24 | The root is placed by the plan (`resolve.js` `placedCell`): the legend's label mapped to the stored category; a cell named becomes its scope row; the refusals said with the option's label for any method with a `cell` option | A merged category is a column of the person's own, which a computation does not read, so a label is one stored category | |
| 2026-11-24 | The price leaves the earliest cell to the run | The rule needs the graph's parts, which the page does not hold; a price on the page could mark another cell than the run finds on a graph of several parts | The earliest cell in the price |
| 2026-11-24 | Cells a root cannot reach have NaN pseudotime, and the summary counts them; the parts are never joined | Pancreas's stored graph has 3 components; a joined graph would invent edges | Palantir's `_connect_graph` |
| 2026-11-24 | UMAP's default start stays PCA; `spectral` and `paga` are options (owner's condition: spectral only at about 10 % of UMAP's time with the quality bars held) | At Suo the spectral start adds 18 % and arranges the cell types worse (Measurements) | Spectral as the default |
| 2026-11-24 | Each connected part of a spectral start placed by its principal-component box | O(n), no step over pairs of parts; a box is order-free and exact on any gang. For one connected graph the start is umap-learn's up to an affine map of each axis, which the stretch removes | A centroid and a spread; laying out the parts |
| 2026-11-24 | A fixed 190 products for the spectral start: 10 rounds of degree 20 at block 8 in 2D and 3D; its residual note at 10⁻³ | The degree rule makes 190 at Suo, Pancreas and the PBMC; the defaults stay under the bar everywhere measured | A block of 9 (4 % faster, not the block decided) |
| 2026-11-24 | A PAGA start uses the record's places only in the layout's dimensions; otherwise it lays the groups out with PAGA's layout from the same seed, in 3D for a 3D UMAP | Which one is a function of the record the recipe names; the summary says it (`start_laid_out`); the record is never changed | Places of another dimension |
| 2026-11-24 | No noise is added to the spectral start | The layout's own negative sampling separates equal starts | umap-learn's normal of scale 10⁻⁴ |
| 2026-11-24 | The shortest paths are Dial's buckets, one source a unit, in the locality order, exact for any width, the width the least positive length capped at the longest over 2¹² | The width sets only the work; 2¹² was the fastest or tied on every planted graph (Measurements) | A binary heap (kept as the oracle); 2¹⁶ |
| 2026-11-24 | The shortest paths' search is WebAssembly, its JavaScript twin the oracle, bit for bit equal on every example | It measured faster end to end on 8 workers in all three engines: 1.24× in Chromium, 1.38–1.66× in Firefox, 1.20–1.23× in WebKit | JavaScript |
| 2026-11-24 | Palantir's waypoint × cell distance matrix is held where it fits the room, and otherwise written to the computed store and streamed back on each pass; the bits are the same either way (owner) | 2.70 GB at Suo; held on shared memory, 25 GB handed over to eight members | Holding always; recomputing |
| 2026-11-24 | A stream, not a buffer; held is tried on the workers that fit, and on fewer only where the run is then over sooner | A buffer sometimes in the arena would need two paths in every reader; as a stream the reader is written once, and wave 1's resident stream is the held case. The plan spills every output stream, lowers the workers until the chain fits, then holds the largest output stream that fits, then the next; one that still spills is planned on fewer workers as well, and the sooner plan is taken | A buffer; holding before choosing the workers |
| 2026-11-24 | The spill is run scratch, not an element: never listed, copied or saved, removed at the run's end and on a stop; refused, never kept in memory, where the browser keeps no files or refuses the room; two slots for the writer | Keeping it in memory would hold exactly what spilling was to spare; one block is handed on while the next is written | A memory spill; one slot |
| 2026-11-24 | `palantir-diffmap` is a method of its own (an intermediate) beside the diffusion map, and Palantir reads it | Palantir's maps are another operator and another normalisation than scanpy's; a person may stop at them | One method with a flag |
| 2026-11-24 | The eigenvectors are the right eigenvectors of `D⁻¹K`, each divided by its norm over the cells; the eigengap over every eigenvalue, of equal falls the later | As Palantir 1.4.6 computes them (read as a reference); every eigenvector's and multiscale column's length agrees with Palantir's to 10⁻⁵. Palantir's `argsort` of at most 16 falls sorts by insertion, so of equal falls the later is the larger | The smaller of equal falls |
| 2026-11-24 | On a kernel graph of several parts, each part's stationary column is found by its segment and left out of the multiscale space (since 2026-11-25 the eigengap is each part's own, below) | Palantir's ARPACK mixes the parts' stationary vectors with eigenvalues `1 ± 10⁻¹⁵` and scales them by about 10¹⁵; on a connected graph this is Palantir's rule and columns. A diffusion eigenvalue that rounds to 1 near a cut is still scaled, as Palantir does | Leaving the stationary columns in |
| 2026-11-25 | The multiscale space is chosen part by part: each part its own eigengap over its own eigenvalues, every part's columns in the space, 0 off the part | An eigengap over every part's eigenvalues could keep only other parts' columns, and the root's part then had a pseudotime of 0 throughout. Per part is what Palantir would make on the root's part alone, and it is root-independent, so a stored multiscale space serves every root | Columns chosen by the root's part in `palantir-cells` (the width the waypoints, search and fates are planned on would be known only after the first step, a third part of the chain, and a stored space would no longer be what is read) |
| 2026-12-01 | A named terminal category's cell is Palantir's `early_cell` on the multiscale space (each column's largest cell, then its smallest, the first of the category), found with the boundary cells, which are taken by the unscaled values; its latest cell by pseudotime only where the category has none the start reaches | Its latest cell by pseudotime took other cells than Palantir's (an Alpha cell at a near tie, an Epsilon cell far earlier), and the fates agreed with Palantir's on 0.24–0.39 of the cells against a bar of 0.81; with Palantir's rule they agree on 0.83–0.98 at every seed. A cell at an end is a boundary cell, so a source of `D`, as Palantir adds it. The latest cell keeps each category named a fate where Palantir's helper skips it without a seed | The latest cell (the design's first rule); skipping the category |
| 2026-11-25 | The waypoints skip a column of one value over the cells; a root whose part lies at one point of the space is refused | A column of one value says nothing of where a cell lies, but the sampling would spend `⌊W/L⌋` waypoints on it and take its first cells as boundary cells; a part the maps hold no component of has no pseudotime to give | Sampling every column; a pseudotime of 0 |
| 2026-11-25 | An input of several values a cell declares its `row`, checked over every program by growing its cells by one; the methods' examples hand an `obsm` element over as the reader does | Gene trends' weights declared none and stopped along two fates or more; every harness took the row from the declaration, so only the reader saw it | A list of matrix inputs |
| 2026-11-24 | Palantir's first part opens its chain with its own steps alone; the graph is laid out by a step of its own (`ordered-graph`) before the shortest paths | Through the product Palantir counted 3.33 GiB at Suo, over the 3 GiB bar: sampling held the arena of `D` (3.26 GiB), and the graph as made and as laid out lay beside `D` (3.11 GiB). Now 2.86 GiB, the same bytes | Both parts' steps in one opening; the layout inside `shortest-paths` |
| 2026-11-24 | An output stream's default block is a multiple of the workers that write it | A call ends with its last unit: 29 rows on 8 workers left three idle in the last round (about 6 % of the shortest paths) | Blocks cut by bytes alone |
| 2026-11-24 | The shortest paths' and Palantir's rates are restated from Palantir's own graph (its multiscale space, 5 columns at Suo), measured through the product | The rate was measured on a 24-dimension graph, whose entries cost three times as much at the count a price uses; Palantir's price was 2.01 times its time | |
| 2026-11-24 | The multiscale space is a program of its own after `graph-eigen` | It would put Palantir's eigengap rule into the eigen solver; its width is the data's | A phase of `graph-eigen` |
| 2026-11-24 | Palantir's refinement runs on every cell | `D` is a stream, and a cell's new value needs its whole column, so a replay of the waypoints would be a traversal anyway; iterating every cell gives Palantir's own dynamics and stop exactly | Iterating the waypoints and replaying each cell |
| 2026-11-24 | The stationary distribution is the uniform distribution moved a fixed 10,000 steps along the lazy chain `(I + P)/2`, reported as `stationaryMove` | A fixed amount of work. Against ARPACK on Palantir's own chains of Pancreas the correlation is 0.986–0.99997 at 10,000 steps, and the terminal states found are ARPACK's on all five seeds; at 3,000 one seed finds a state ARPACK does not | ARPACK's eigenvector; the Cesàro average (lower at every count) |
| 2026-11-24 | A MAD of 0 cuts at the median | Where more than half the states have one stationary probability (closed parts: exactly 0), scipy's normal of scale 0 has no quantile; the median is the rule's limit as the deviation falls to 0. ARPACK's vector holds rounding noise, so Palantir never meets the case | "None found" |
| 2026-11-24 | The start is never a terminal state | On a planted Y the stationary mass near a reflecting start can stand out; an absorbing root gives every stem cell a fate of "the root" | |
| 2026-11-24 | Terminal states are automatic by default; with fewer than two found the step still lands, keeps its outputs' shape (0 or 1 fate columns; entropy 0 with one fate, NaN with none) and says so; no automatic second rule (owner) | A fate is named, never assumed | A rule that finds more |
| 2026-11-24 | The absorption is solved in the order of the transient states' pseudotime; a state from which no terminal state is reached is left out of `I − Q` | In that order `I − Q` is nearly upper triangular with a narrow band below, so the elimination makes little fill; with dead ends out, `I − Q` is never singular (Palantir falls back to a pseudo-inverse) | A dense solve in state order |
| 2026-11-25 | Palantir runs as a chain in two parts: a second chain opens once the waypoints are sampled, its inputs handed over at the length made | Planning at the bound with unused rows skipped would spend about 16 % of `D`'s memory and the programs' shapes on nothing (some 450 MB at Suo); running the waypoints twice to count them doubles their work. A step sized by what an earlier step made is a property of the chain, said once in `chain.js`, and any later method with the same need declares `part` | Planning at the bound; sampling twice |
| 2026-11-25 | Palantir keeps to the root's connected part: the space's rows of every other part are NaN before the waypoints | The parts are never joined (as DPT's); the space's neighbour search must not join them either | Palantir's `_connect_graph` |
| 2026-11-25 | No `fate_names` option: a found fate is named by its cell's category in the root's field | A second labeling option would add a fill and an option for a rename the legend already does | An option of its own |
| 2026-11-25 | The diffusion maps' eigenvalues are written as the array itself, not a record | A record (`{array, shape}`) is a dict on a saved object, not scanpy's or Palantir's array, and a later run could not read it back from the store | The record |
| 2026-11-25 | Gene trends' lineages are a Palantir pseudotime's fates, declared on the output (`lineages: 'fates'`), each cell weighed by its row of the fates | One declaration serves any method whose pseudotime has fates; a stored pseudotime is one lineage | A second record of the lineages |
| 2026-11-24 | Gene trends: one lineage, `all`, for any pseudotime without fates; the lineages a recorded list, every lineage in one run; each cell weighed by its fate | Palantir's `compute_gene_trends_legacy` weighs by fate probabilities | Masks; an option per lineage |
| 2026-11-24 | Each lineage's grid ends where its own cells end (weight above 0.7, Palantir's rule) | With one grid the last bins of the Alpha, Delta and Epsilon lineages held Beta cells of small weight, which set the trend: Ins2 ended highest in every lineage. After, each lineage ends on its own hormone, and the peaks are Palantir's | One grid for every lineage |
| 2026-11-24 | Span 0.1 and 100 bins | On planted trends span 0.1 erred least at 800, 4,000 and 20,000 cells (0.3 misses a late bump of width 0.05 by 14 %); 50, 100 and 200 bins err alike, and 100 places a peak to 0.005 | Span 0.3 |
| 2026-11-24 | The strength is a share of variance computed from the sums alone; a gene whose weighted variance is within the sums' rounding of `Q` has strength 0 | No second traversal; a constant gene gives 0 whatever the rounding | A second traversal |
| 2026-11-24 | Trends placed at var positions in the worker | The page reads one array a kind and each lineage's element is a view of it: no main-thread scatter of genes × bins × lineages | Placing on the page |
| 2026-11-24 | The pseudotime is checked at plan time | A field of fewer than two values would give bin centres of one name, which the store refuses for a frame's columns; the plan refuses it in words first | |
| 2026-12-01 | A program refuses the data it read by a code (`numerics/refusal.js` `KernelRefusal`), which crosses the worker whole and the run says in its method's words | A program's words reached the person as a program error ("Program 'palantir-cells': dims … not 0"), and words in a program are its method's kept-code fingerprint | Words in the programs; a second refusal class for programs |
| 2026-12-01 | DPT refuses a root whose part none of the components read varies on (`root-part-at-one-point`) | It wrote 0 for every cell of that part without a word, where scanpy divides by 0 and writes NaN | A pseudotime of 0 with a note; NaN as scanpy |
| 2026-12-01 | Gene trends' pass refuses a pseudotime of no value or one value over its scope (`no-pseudotime`, `one-pseudotime`), as the plan does | The plan can check only a pseudotime this browser holds; a computed one it did not hold ran to a grid of one centre whose columns print alike, which the store refuses after the run | Storing a grid of one centre |
| 2026-12-01 | A round of Palantir's sampling is priced with its call: `pick` counts each round's cells and `ROUND_CELLS` more; `pick`, `scan` and `update` restated from Pancreas and Suo | A count of the cells alone priced 1,200 calls at nothing, and the rates of one size missed the other by up to seven times | A fixed term of the engine for every call (each program would state its calls, and every measured rate would change meaning); the round's call as `first`'s work inside `pick` (another phase's rate, divided by the pick's workers) |
| 2026-12-02 | Palantir's cells read a column of the maps only where its eigenvalue is a number | A scope of fewer cells than the components has NaN columns past its pairs; reading any NaN as "no coordinates" refused every such run with a false reason | A refusal "fewer cells than the components" (a scope of two distinct cells holds two pairs and runs) |
| 2026-12-02 | The adaptive kernel leaves a pair at distance 0 out (strength 0), and weighs every entry 0 at a scale of 0 | Palantir 1.4.6's kernel drops a distance scanpy stores as 0 (scipy's `find`); on the planted copies Cellucid's eigenvalues then agree with Palantir's within its seed spread (1.7·10⁻⁶ for 1.8·10⁻⁶; 2.4·10⁻² with the limit). scanpy's distance between copies of large norm is a rounding value Palantir keeps; Cellucid's is 0 | The kernel's limit (1 at distance 0), with the difference said; reproducing scanpy's rounding, which would make the kernel depend on the latent's norm |
| 2026-12-02 | Palantir's refinement count is left as it is | Palantir run as a black box on Cellucid's inputs counts the same on every input tried | |
| 2026-12-02 | On a sample of one unit a column's sampling rounds are one call (`sample`), the round one function (`pickRound`) both phases call | 150 rounds a column cost a call of the gang each, 578–669 ms of a 3,696-cell run handed over; the same rounds in one call give the same bytes | One phase with a rounds argument (its `writes` and `sends` would differ by the argument); each unit's least distances kept on its member between rounds (a change of the engine's owner, for medium samples) |
| 2026-12-02 | An example input uses only `+ − ×` | An example the comparison digests must give the same bits in every engine; `Math.sin` and `**` are not fixed to the bit | |
| 2026-12-09 | `palantir-order`'s `update`, `step` and `correlate` are counted at the most refinements, measured at those a run made (`done.iterations`), and their rates stated so: `update` 13.3 ns (the geometric mean of Pancreas's 21.5 and Suo's 8.2), `step` 27.7 and `correlate` 54.6 (Suo's); handed over 30, 34 and 121, in the proportion the two transports had | Each was measured as 24 refinements where the run made 1, so `update` was stated at 0.54 | |
| 2026-12-12 | The eigen solve reads the graph laid out by an `ordered-graph` step before it, in the diffusion map, Palantir's maps and the spectral start | `graph-eigen` laid the graph out itself and held the graph as made, which only the ordering read, beside its ordered copy through the whole solve, whole in every member on handed-over buffers. A row's strength and scale sum the same terms in the same order in either layout, so every result is the same bytes (Measurements: the plan at Suo, and the page) | The layout inside `graph-eigen` |
| 2026-12-20 | A call of Palantir's sampling makes a round of up to 16 columns, every round of them on a sample of one unit; each cell's least distances and chosen mark are owned state, gathered once for the list (in place of `sample` and `ROUND_CELLS`, 2026-12-01 and 2026-12-02) | The rounds were a call each, about 1,200 at Suo, and each call handed over sent every cell's least distance to every member: the gate's timed lane measured `pick` 196 s in Chromium and 304 s in Firefox handed over against 0.6 to 1.5 s shared. A column reads no other's, so its rounds go side by side with the others' and the bytes are the same | Keeping a call a round (with calls of two messages a member it is still 1,200 calls); every column in one call (a unit hands back two numbers a column, and a wide space would make the call's partials as wide) |
| 2026-12-20 | `palantir-order`'s `scan` and `update` and `palantir-fates`' `project` say what they read of `D` (`into.minors`: their cells of every waypoint's row) | Handed over, `D` went whole to every member and every member held it whole, so the gang was cut by memory: at Suo 13 workers in Chromium (20.4, 20.6 and 20.2 s) against 88 shared (0.26, 0.35 and 0.37 s); each member now holds its cells' columns ({doc}`05_engine_and_worker_gang`, a block of whole rows by share) | Reading `D` by cells in a layout of its own |

### Measurements that justify it

**The references reproduced.** The trajectory reference reproduces the
measurement spike's numbers before any code: Pancreas's diffusion
eigenvalues (the first below 1, 0.9992871; the last of 15, 0.9514579); DPT's velocity share from the root
0.6372 (3,669 cells counted, 2 unreached), over five roots mean 0.6269, sd
0.0073; Palantir's velocity share over five roots mean 0.7217, sd 0.0276. From
the root, over five seeds, Palantir's share is 0.7500–0.7554, its
pseudotime's Spearman between seeds at least 0.99988, the entropy's at least
0.692, and the leading fate agrees on 84–88 % of cells; each endocrine type's
largest mean fate is its own in every seed, while the share of its cells led
by their own fate swings with the seed (Beta 0.54–0.99), so a bar on fates is
on the mean. Palantir's own diffusion map moves with the seed: eigenvalues
differ by up to 1.2·10⁻⁶, and the largest angle between multiscale spaces
reaches 3.9·10⁻⁴; the multiscale space has 8 columns in every seed. PAGA's
tree has 7 edges on both graphs. umap-learn's layout from its spectral start:
trustworthiness at 15 of 0.9754 to 0.9779 on Pancreas (0.9745 to 0.9766 with
umap-learn 0.6.0, before 2026-12-10; nothing else of the reference moved) and 0.9583 to 0.9592 on
the PBMC. The generators take about 80 s and 3.5 GB, and 90 s and 1.3 GB; the
fixture is 7,495,938 bytes in 42 files.

**PCA's bytes unchanged by the shared pieces.** A witness imports
`pca-krylov.js` and the method `pca` from before and after the move in one
process and compares every example of `pca-krylov` under every cut the
determinism comparison makes (forward and units reversed, with shape,
buffers and stated work), every example of the method, and real PCA of 50
components read as stored and the other way (Pancreas log1p centred,
uncentred, scaled and Pearson residuals; the synthetic Cell Ranger file; the
PBMC 10k): 1,109 comparisons, 26,025,972 bytes, every byte equal. A
mutation (a fold summed in the other order) fails it at once. PCA at Suo
then took 27.0 s alone in Chromium (load 5.3 to 7.5), against 47 s.

**The locality order** (Chromium, Suo's stored graph of 12,558,296 entries,
the product of the diffusion operator with a block of 24 columns on 8
workers; median of 10 products, alone, load 7.5–10.7):

| Order | Product | Median \|i − j\| of an entry | Its own cost |
| --- | --- | --- | --- |
| Stored | 123.9 / 129.1 ms | 164,603 | — |
| `graph-order` (breadth-first from the smallest vertex) | 43.0 ms | 17,439 | 159–166 ms (one worker) |
| Reverse Cuthill–McKee from a pseudo-peripheral vertex | 40.7 / 42.7 ms | 15,245 | 757–779 ms |
| The neighbour search's leaf order | 39.1 / 38.9 ms | 2,284 | 197–220 ms, or nothing inside a run that searches |

**The diffusion map against scanpy's ARPACK** (Node, one thread; block 24,
degree 20; load 9.4–9.7):

| Dataset | Rounds | Products | Largest residual | Eigenvalue error | Largest subspace sine (15) | Time |
| --- | --- | --- | --- | --- | --- | --- |
| Pancreas (3,696 cells, 2 isolated) | 3 | 50 | 3.4·10⁻³ | 5.4·10⁻⁴ | 0.198 | 0.19 s |
| Pancreas | 5 | 90 | 7.9·10⁻⁷ | 3.3·10⁻⁸ | 9.2·10⁻⁵ | 0.28 s |
| Pancreas | **8** | **150** | **3.0·10⁻⁸** | **3.3·10⁻⁸** | **8.2·10⁻⁵** | 0.44 s |
| PBMC (11,769 cells) | 3 | 50 | 4.6·10⁻⁴ | 5.2·10⁻⁶ | 1.5·10⁻² | 0.59 s |
| PBMC | 5 | 90 | 3.9·10⁻⁸ | 3.3·10⁻⁸ | 8.3·10⁻⁵ | 0.99 s |
| PBMC | **8** | **150** | **3.5·10⁻⁸** | **3.3·10⁻⁸** | **6.7·10⁻⁵** | 1.59 s |

From 5 rounds on the subspace sines do not move: they are the reference's own
floor (scanpy casts ARPACK's vectors to float32 from an operator built in
float32), and so is the eigenvalue error (a float64 ARPACK gives
the first eigenvalue below 1 as 0.99928710372 where scanpy's float32 says 0.99928712845, and Cellucid's
agrees with the float64 one). At Suo the 15 eigenvalues are within
1.4·10⁻⁹ of a float64 ARPACK.

Dense against iterated, one segment of `n` rows (Node, one thread, degree
about 15, k 15, block 24, 8 rounds; load 7.5):

| n | 49 | 64 | 96 | 128 | 160 | 192 | 256 | 384 | 512 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| dense, ms | 1.5 | 1.2 | 3.2 | 7.1 | 13.6 | 22.9 | 53 | 175 | 512 |
| iterated, ms | 5.8 | 6.9 | 9.5 | 12.5 | 15.2 | 18.0 | 23.7 | 37 | 50 |

The diffusion map at Suo (Chromium, the method's chain on the page's pool, 8
workers, shared memory, the graph handed from page arrays; alone, load
8.0–11.1): 11.54, 12.00 and 11.72 s, **median 11.72 s** against a budget of
14 s (`graph-order` 0.13–0.14 s; 150 products, 56–58 ms each, 8.4–8.7 s;
Gram matrices 1.5 s; rotations 1.0 s; longest frame 33–44 ms; residual
7.4·10⁻⁷). On handed-over buffers (one run, load 10.4–18.4) 26.2 s.

**PAGA.** Against scanpy's `tl.paga` on Pancreas by `clusters`: the
connectivities equal to the last bit on the 15 exact neighbours' distances
(directed) and on the stored graph's pattern (symmetric); sizes and tree
equal; 13 and 12 pairs at 0.01 or more, 10 and 10 at 0.1, as scanpy's. At
Suo (Node, one thread; load 9–11): by `cell_type` (69 groups) on the stored
graph 115–119 ms, by `LVL2` (16) 56–74 ms, on a 30-neighbour graph of
26,647,958 entries 183–200 ms, against a budget of 1 s. The layout costs
about 5 ns a node pair a step (1,100 groups: 2.9 s).

**DPT.** On Pancreas (stored graph, Cellucid's diffusion map made in the same
run): root 561; 2 cells unreached; Pearson 1.000000 against scanpy's DPT on
the reached cells; the clusters' medians in developmental order (Ductal, Ngn3
low EP, Ngn3 high EP, Pre-endocrine, then the endocrine types); velocity up
the gradient for 0.6372 of 3,669 cells, scanpy's from the same root (bar
0.61). On the PBMC every pseudotime equals scanpy's `_get_dpt_row` written out
in float64, bit for bit, on scanpy's own eigenpairs. At Suo (Chromium, 8
workers, not alone, load 20) the chain took 285–531 ms, against 1 s.

**UMAP's starts.** PCA's bytes are unchanged by the move of its start
(every example of the old program, the PBMC and Pancreas, 2D and 3D, 300
epochs: 12 compared, 0 different). The spectral start at Suo (Chromium, 8
workers, shared memory, alone, load 7.5–10.0): 4.66 to 5.16 s, **median of
six 5.0 s** against a budget of 5 s (190 products of 21 ms at 7 columns,
residual 3.4–6.8·10⁻⁵); the whole UMAP of 300 epochs in 2D 33.2 s spectral
against 28.1 s PCA (+18 %). Against umap-learn's `spectral_layout` the
largest principal-angle sine is 3.5·10⁻⁶ on the PBMC (bar 10⁻³), and every
layout's trustworthiness at 15 is within 0.005 of umap-learn's own. The
owner's quality test at Suo (trustworthiness at 15 on a 5,000-cell sample,
and the Spearman correlation of label centroids' distances, latent against
layout, three seeds each):

| Start | trust@15 | cell_type (69) | LVL2 (16) | organ (9) | sample_ID (25) |
| --- | --- | --- | --- | --- | --- |
| spectral | 0.9838 / 0.9847 / 0.9847 | 0.469 / 0.567 / 0.481 | 0.451 / 0.577 / 0.424 | 0.827 / 0.875 / 0.876 | 0.887 / 0.923 / 0.916 |
| PCA | 0.9826 / 0.9832 / 0.9810 | 0.551 / 0.556 / 0.549 | 0.422 / 0.432 / 0.411 | 0.882 / 0.865 / 0.879 | 0.958 / 0.957 / 0.959 |

Not met: the cell types' arrangement is worse with the spectral start (mean
0.506 against 0.552, with three times PCA's spread), and so are the samples'.

**The shortest paths.** 1,201 sources at Suo (an exact 30-neighbour graph of
the scVI latent, 561,947 cells, 26,647,958 entries, one component; Chromium,
8 workers, shared memory, `D` held in the arena at 2.70 GB; alone, load
7.3–16.2, the lowest free memory 39 %): the JavaScript search 41.0–42.7 s,
median 42.0 s; the WebAssembly search 28.7, 29.1 and 30.4 s, **median
29.1 s**, against a budget of 63 s; the three summaries equal to the bit
(`finite` 674,898,347). Rates: `paths` 7.0–7.4 ns a count shared, 11.6 handed
over. JavaScript against WebAssembly, the same unit, 8 workers on one shared
memory, 240 sources:

| Engine (alone) | JavaScript, a source | WebAssembly, a source | Ratio | Load |
| --- | --- | --- | --- | --- |
| Chromium 158 | 208–209 ms | 164–166 ms | 1.24× | 11.6–12.8 |
| Firefox 159 | 311–333 ms | 190–225 ms | 1.38–1.66× | 9.1–22.3 |
| WebKit 27.2 | 189–191 ms | 155–158 ms | 1.20–1.23× | 6.9–12.2 |

The width rule on planted lengths (one worker, alone, median of 7 sources;
every rule gives the same bits):

| Graph | 2¹⁰ | 2¹² | 2¹⁴ | 2¹⁶ |
| --- | --- | --- | --- | --- |
| Suo 30-NN (every rule is the least length) | 145 ms | 151 | 151 | 152 |
| Suo, 1 pair in 1,000 at 10⁻⁷ of the longest | 175 | 171 | 169 | 185 |
| A band of 200,000 vertices, 1 step in 500 near 0 | 15.8 | 15.9 | 20.5 | 40.6 |

What a source costs in the product beyond the bare kernels (240 sources,
alone, load 7.2–9.9): bare 163–166 ms; the product at 29 rows a block (the
default at Suo) 180–182 ms, at 32 rows or one block 168–172 ms. About 6 % is
the blocks' ends (a call of 29 sources on 8 workers ends with 5 of 8 busy),
and 3–4 % is the engine's own (the call's barrier, the steps' checkpoints, the
JavaScript phases). Every engine tested makes 64-bit memories, and every
example gives the same bytes on the 32-bit and the 64-bit binary.

**Held or spilled.** The memory model's room on an isolated page is 8 GiB
(device memory 16 GB); Suo's arena with `D` held (3.12 GB) is made and every
page written in 391 ms as one `SharedArrayBuffer`. So on shared memory `D` is
held at Suo; handed over, eight members would hold 25 GB, and it is spilled.
The origin-private file system of a profile on disk writes 2.70 GB in
0.96–2.18 s and reads it back in 64 MiB blocks in 0.32–0.65 s a traversal. A
context with no profile (a private window) refused the write after 0.86 GB
though its estimate gave a quota of 10 GiB: a large spill there ends the run
in words, leaving nothing.

**Palantir's diffusion maps.** Against Palantir 1.4.6 on Pancreas (`X_pca`,
knn 30, 10 components, five seeds; Node): the multiscale space has 8 columns,
as each seed's; eigenvalues within 1.8·10⁻⁸ of seed 0 and at most 1.2·10⁻⁶ of
any seed (Palantir's own distance to its first seed is at most 1.18·10⁻⁶);
the space's subspace at a sine of 3.4·10⁻⁵ from seed 0 and at most 3.9·10⁻⁴
from any (Palantir's own at most 3.9·10⁻⁴); every eigenvector and multiscale
column of Palantir's length (ratio 1 ± 6·10⁻⁶); residual 1.8–4.3·10⁻⁸; 150
products. At Suo (Chromium, 8 workers, shared memory; one run, not alone,
load 14–22): 23.0 s (the search 6.7 s with recall 0.997, the adaptive kernel
0.7 s, the order 0.3 s, the eigenpairs 15.0 s, the space 0.07 s with an
eigengap of 6); the price said 27.3 s; the longest frame 20 ms.

**The method against Palantir** (the method `palantir` as it runs, from
Pancreas's `X_pca`: its own diffusion maps and waypoints drawn at each of
Palantir's seeds, the root the earliest Ductal cell, Alpha, Beta, Delta and
Epsilon named as categories of `clusters`, knn 30, 1,200 waypoints; against
Palantir's run at the same seed; Node, one thread; load 14–24):

| Seed | Waypoints | Terminal cells (Alpha, Beta, Delta, Epsilon) | Pseudotime Spearman | Leading fate agrees | Entropy Spearman | Found (automatic) |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 1,016 | 3683, 3086, 2869, 3469 | 0.999934 | 0.840 | 0.824 | none |
| 1 | 1,014 | 3683, 3086, 2869, 3469 | 0.999898 | 0.927 | 0.916 | none |
| 2 | 1,008 | 3683, 3086, 2869, 3469 | 0.999944 | 0.979 | 0.914 | Pre-endocrine |
| 3 | 1,012 | 3683, 3086, 2869, 3469 | 0.999910 | 0.913 | 0.942 | none |
| 4 | 1,002 | 3683, 3086, 2869, 3469 | 0.999879 | 0.831 | 0.874 | Pre-endocrine |
| Palantir against itself (10 pairs of seeds) | | 3683, 3086, 2869, 3469 | 0.999905 ± 0.000018 | 0.877 ± 0.033 | 0.830 ± 0.077 | 0–2 a seed |

The bars are Palantir's own mean less two standard deviations: 0.999868,
0.810, 0.675. `compute-validation-palantir` holds the method to them at each
seed; `numerics-trajectory` holds the programs to them on Palantir's own
multiscale space of each seed, where the same rule takes the same four cells
(leading fate 0.836, 0.931, 0.982, 0.973, 0.843; entropy 0.809–0.955). Until
the rule was Palantir's, each named category took its latest cell by
pseudotime: another Alpha cell (pseudotime 0.942 against 0.941) and another
Epsilon cell (0.872 against 0.696), and the method's leading fate agreed on
0.24–0.39 of the cells and its entropy to a Spearman of 0.09–0.36, while the
programs, handed Palantir's cells, met the bars; the test measured only that
path. Across seeds (the method at one seed against Palantir's run at
another) the leading fate agrees on 0.785–0.979 of the cells, 0.889 on
average over the 25 pairs; two pairs fall under 0.81 (the method at seed 0
against Palantir at seeds 2 and 4: 0.785 and 0.807), as do the programs on
Palantir's own seed-0 space against the same two runs (0.781 and 0.803),
where Palantir's own pairs never fall under 0.836. That spread is the
waypoints Cellucid draws, not the rule. The programs' rates (the page's pool in
Node, a gang of 7, alone; 120,000 cells, 1,198 waypoints, `D` 575 MB), ns a
count shared / handed: `waypoints.pick` 1.84 / 4.43 (`waypoints.scaling` 715 / 943
and `.terminals` 1,550 / 1,240 are the measured one-unit calls that folded the
boundary cells, spread over the counts these phases now carry, not measured
anew), `palantir-order.scan`
0.79 / 1.3, `.update` 0.70 / 1.22, `palantir-fates.project` 0.245 / 0.589,
`.stationary` 1.21 / 1.22, `.absorb` 0.112 / 0.111 (of the dense bound
`Σ (n − k − 1)²`), `.neighbors` 1.67 / 2.0. The LU of a real absorption of
about 1,100 states takes 50–70 ms; a dense random system of 1,200 takes
0.68–0.97 s.

**Palantir as a method** (Chromium, shared memory, 8 workers, alone, load
7.0–16.7, the page's own pool, inputs filled from arrays the page holds, 3
runs each):

| | Palantir (its two parts) | of it: shortest paths | Palantir's diffusion maps | together |
| --- | --- | --- | --- | --- |
| Pancreas (3,696 cells, 1,015 waypoints) | 1.05–1.06 s | 0.10 s | 0.32–0.34 s | 1.39–1.40 s |
| Suo (561,947 cells, 1,189 waypoints) | 22.5–28.6 s (median 27.5) | 15.5–21.4 s | 19.8–21.8 s | 42.6–49.3 s (median 48.5) |

At Suo `D` is held on shared memory (2.72 GB in the arena, the plan's peak
3.49 GB); the waypoints take 1.0–1.2 s, the space's neighbour search 2.0–2.1
s, the order 1.5–1.9 s (one refinement), the fates 1.5 s, opening the second
part 0.13 s; the longest frame 18–24 ms. The budget is **29 s**, and **64 s**
with the diffusion maps made first, set from runs from Run to landed through
the product (the trajectory at Suo, below). Earlier ({doc}`ledger`): 44 s and
78 s, 1.6 × the median of these runs; the price before a run was 55.6–55.7 s,
2.0× the median, most of it the shortest paths' rate stated when the search
was JavaScript. On Pancreas from the root (cell 92,
Palantir's own): velocity up the gradient for 0.749 of the cells (bar 0.66),
the pseudotime's Spearman 0.99990–0.99994 against Palantir's five seeds;
with Alpha, Beta, Delta and Epsilon named each endocrine type's fate is led
by its own; left automatic, none is found and the notes say so.

**The trajectory at Suo through the product** (Chromium 158, shared memory,
8 workers, 3 runs alone on 2026-11-24, load at start 6.7–8.9, 6.7–16.4 through the runs;
`compute-scale.spec` "Suo, shared: the trajectory on the graph the first run
made"). Seconds from Run to landed, reading and storing included; the budget
1.6 times the median, rounded up:

| Step | Median (runs) | Budget |
| --- | --- | --- |
| Diffusion map, 15 components | 12.98 (13.42, 12.98, 12.73) | 21 |
| DPT (root: the earliest HSC_MPP cell) | 1.08 (1.08, 1.11, 1.07) | 2 |
| PAGA of the Leiden clusters | 0.55 (0.55, 0.56, 0.55) | 1 |
| The chain: neighbors → UMAP → Leiden → diffusion map → DPT → PAGA | 76.41 | 123 |
| What the spectral start adds (a UMAP of one epoch from each start) | 6.64 (6.64, 7.40, 6.47) | 11 |
| Palantir, its maps kept | 18.07 (18.07, 17.90, 20.57) | 29 |
| Palantir with its maps made first | 39.68 (37.77, 39.68, 43.41) | 64 |
| Gene trends, 5 lineages, 5,103 genes | 3.31 | 6 |

The DPT and spectral rows include reading and storing: DPT's kernel is under
1 s, and the spectral start's 6.6 s is mostly `graph-eigen`'s `small` phase
(4.2 s) and its products (2.9 s). Counted peaks: Palantir 2.86 GiB (priced
3.08), the diffusion map 0.84, the spectral start 0.58, Leiden 0.55, UMAP 0.45,
gene trends 0.38, PAGA 0.31, DPT 0.28. The longest frame was 16.7 ms in every
run. The price over the time: UMAP 0.86–0.93, Leiden 0.82–0.87, the diffusion
map 1.32–1.38, DPT 0.98–1.03, PAGA 1.61–1.69, a UMAP of one epoch 1.12–1.28,
spectral 1.24–1.40, Palantir 1.16–1.38, gene trends 0.89–1.02. The eight
trajectory records' digests are equal across the block's cut, the layout
step and the rates. After the engine's one rule for how long an output is
handed out and the per-part multiscale space, one more alone run (2026-12-01,
load 3.0–11.4): Palantir 17.47 s, 37.43 s with its maps, 2.86 GiB, the price 1.32
times the time, every digest as before (Suo's map is one part). Since a price of work
the data decide is a ceiling (2026-12-09, {doc}`11_run_queue_and_price`), one run on a page that
had made neither took 35.1 s (load 6.2) for a price of up to 73.4 s, and a second run
16.4 s (load 8.8), priced 17.4 s at the one refinement the first made.

**What Palantir holds.** The distances of the waypoints are the most it holds
(2.47 GiB at Suo's 1,182 waypoints). Two things lay beside them without need:
the chain was opened with both parts' steps, so sampling the waypoints held
the arena of the distances (3.26 GiB); and the shortest paths laid the graph
out themselves, so the graph as made and as laid out lay beside the distances
(3.11 GiB). With the first part opened alone and `ordered-graph` a step of its
own, the run holds 2.86 GiB; the bytes of every result are the same (35
elements of the Suo run, by digest). Where the room does not hold them, the
distances are kept aside in the browser's storage and the run holds 0.55 GiB.
`compute-long-day.spec` (He, 71,650 cells) finds a room in which the
distances are kept aside, from the price alone, stops one run once its
scratch file exists and runs one whole: no scratch is left and the stopped run
lands nothing, in Chromium, Firefox and WebKit.

**Rates.** The shortest paths' rate was measured on a 24-dimension graph;
Palantir's graph is its multiscale space (5 columns at Suo), whose entries
cost a third as much at the count a price uses (the entries the graph is
expected to hold). The stated rates are that graph's, measured through the product:
`shortest-paths` 3 / 3.1 / 1,000 shared, 3 / 3.4 / 1,000 handed over;
`ordered-graph` 20 / 6.5 shared, 51 / 18 handed over. Palantir's price went
from 2.01 to 1.16–1.38 times its time. Many other stated rates differ from what
the product measures, some by ten times or more, mostly in phases of a few
milliseconds whose count a gang's barriers outweigh; among those that count,
the neighbour search's `join` takes about 2 s of Palantir's 20 s of maps where
its rate says 1.6 s. They are left: every run's price is within a factor of
1.7.

**Palantir's sampling and order, restated at both ends of the samples' sizes.**
On Pancreas (3,696 cells) Palantir took three to four times its price (the
workflow walk: 1,918 ms against 744 with its maps, handed over). Each chain
step measured alone (load 7–8), against the stated rates:

| Step (Pancreas, handed over) | Stated price | Took |
| --- | --- | --- |
| `waypoints` (`pick` 20 ms) | 23 ms | 616 ms (`pick` 599) |
| `shortest-paths` | 74 ms | 59 ms |
| `palantir-order` (`scan` 2 ms) | 59 ms | 66 ms (`scan` 15) |
| `palantir-fates` | 53 ms | 130 ms |
| the other six | 15 ms | 103 ms |

The sampling's `pick` is one call of the gang a round, about 1,200 rounds
whatever the cells, and its count was the cells alone. A round's call costs
about 0.43 ms beside its cells on handed-over buffers and about 13 µs on
shared memory; a cell about 14 ns of one worker on shared memory (Suo: 0.99 ms
a round over 561,947 cells on eight workers) and 23 ns handed over. The rates
(120,000 cells of 8 columns) said 1.84 and 4.43 ns: seven times under on Suo
too, where the 17 s run hid it. Its count became each round's cells and a call
worth 18,000 cells (a call a round, until "The waypoints a round of every
column" below), fitted on handed-over buffers, where a small sample's sampling
is that call; on
shared memory it prices Pancreas's `pick` at 0.35 s for 74 ms, the step still
within 1.5 of its time. `palantir-order`'s `scan` measured 7.0 ns of one
worker on both samples (stated 0.79) and its `update` 0.89 and 0.33 (stated
0.7; now 0.54, between them). Stated prices of the chain's steps against
their time, before → after: Pancreas handed over 223 → 803 ms for 974;
Pancreas shared 169 → 521 ms for 409; Suo shared 16,417 → 17,650 ms for
17,681 (the steps alone, the second run of each). Palantir with its maps,
handed over, then took 1,764 ms at Pancreas for a price of 1,320 (1,918 for
744 before), and at Suo, on shared memory, 38.7 s for a price of 52.1 s.
Palantir's kept results are made again once (its code fingerprint moved).
Still not priced: `palantir-fates`' `project` (one
worker 5.4 ns at Pancreas, 0.8 at Suo, stated 0.245: a part a call that one
rate cannot hold; 50 ms at Pancreas, 0.5 s of 18 at Suo), and the run's
~125 ms between steps at Pancreas (the second part's opening, its inputs
handed over). Each step of the walk is within 2 of its price.

**Palantir's multiscale space by part.** On Pancreas the kernel graph is one
part and no byte moved (the SHA-256 of `DM_EigenVectors`, the multiscale
space, the eigenvalues and every Palantir element, terminal states named and
found): root 92, velocity share 0.7492, Spearman against Palantir's five seeds
0.999898–0.999943, 1,016 waypoints. A planted map of two parts (three blobs
joined weakly, whose two leading eigenvalues 0.9986 and 0.9953 fall most
before the rest, and a line of 60 cells far away whose one component in the
maps is 0.9430): before, the space kept the blobs' two columns and the line's
pseudotime was one value; now three columns, and the line's pseudotime
against its planted order has Spearman 0.9933. A line of 40 cells whose
components the maps do not hold is refused. On the page's four planted parts
the root's part of 120 cells now has more than 60 values of pseudotime (one
before), and gene trends run along it end to end. Maps with rows of NaN are
tested with the exact search (700 cells) and NN-descent (6,200).

**Gene trends.** The unweighted loess is byte-equal before and after (every
`hvg-pass` example by cells and by genes and every unweighted reference
case); scikit-misc's weighted fits are matched within 10⁻⁹ relative. Planted
lines are recovered to 10⁻¹² with strength 1, in one lineage and in three
weighed by fates. Along Palantir's run on Pancreas the peaks are Palantir's:
Gcg in Alpha 0.938 against 0.942, Ins2 in Beta 0.995 against 1.0, Sst in
Delta 0.897 against 0.901, Ghrl in Epsilon 0.704 against 0.726; the top 20
genes of each lineage overlap Palantir's widest 20 by 11 to 13 (recorded, not
a bar). 2,000 genes take 1.2–1.3 s for four lineages and 0.24 s along DPT
(Node, one thread); Suo took 2.5 s alone in Chromium.

#### After the trajectory

**The adaptive kernel at distance 0** (the first diffusion eigenvalues;
Palantir's spread over seeds 0–4 in brackets):

| Input | Palantir | Cellucid before | Cellucid after |
| --- | --- | --- | --- |
| 400 cells × 5, no copy | 0.9966374 | 0.9966374 | 0.9966374 |
| the same, one row copied | 0.9966351 | 0.9966379 | 0.9966351 |
| the same, cell 0 with 12 copies | 0.9985451 | 0.9986748 | 0.9985451 |
| the reference's planted copies (cell 0 × 12, cell 100 × 2), every eigenvalue | | largest difference 2.4·10⁻² | 1.7·10⁻⁶ (spread 1.8·10⁻⁶) |
| Pancreas `X_pca`, cell 0 × 12 and cell 100 × 2 | | largest difference 1.8·10⁻³ | 1.3·10⁻⁴ (spread 8.8·10⁻⁷): scanpy's rounding distance, above |

**Palantir's refinement count.** Palantir's `_compute_pseudotime` on
Cellucid's inputs against Cellucid: Pancreas at seeds 0–4, 1 and 1 (correlation
1.0000 after the first); uniform noise of 30, 100, 300, 1,000 and 3,000 cells,
4/4, 4/4, 3/3, 3/3 and 3/3; planted Ys of 40 to 1,500 cells, 1 and 1.
Palantir's own runs on its own maps (the reference's five seeds, and the five
roots of `overRoots`) refine once each.

**The waypoints on a sample of one unit** (Pancreas, 3,696 cells, 8 columns,
150 rounds a column; Chromium, alone, 8 workers; three runs each; load 6.0 to
8.7). Every output of every `waypoints` example (one over three units, which
keeps `pick`), every example of the `palantir` and `palantir-diffmap` kernels,
and Cellucid's Palantir on Pancreas at seeds 0–4 have the same digests before
and after (15 of 15).

| Transport | `waypoints` before | after | `palantir` step before | after |
| --- | --- | --- | --- | --- |
| handed over | 596–687 ms (`pick` 578–669) | 29–31 ms (`sample` 14.6–15.3) | 1,507–1,686 ms | 901–1,032 ms |
| shared | 85–89 ms (`pick` 70–73) | 26–27 ms (`sample` 12.2–12.4) | 936–1,099 ms | 852–1,018 ms |

The `sample` phase's rates, `pick`'s since it makes a sample of one unit too,
are what these runs measured a count (a cell a round): 2.8 ns shared, 3.4 ns
handed over. With the terminal states found,
`palantir-fates`' `stationary` phase takes 422–436 ms of the Pancreas step on
either transport (the lazy chain's fixed steps), now the largest part of a
small sample's run.

**The waypoints a round of every column** (2026-12-20; `waypoints` alone on Suo's 561,947 cells, 1,200 waypoints over 10
columns, 34 workers of the page's pool, two runs a side, the sides in turn on one node; with the engine's two messages a
member, {doc}`05_engine_and_worker_gang`). Seconds of the program; every output is the same bytes:

| | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| handed over, EPYC 9745 | 17.97 → 0.38 | 23.93 → 0.58 | 15.80 → 0.52 |
| handed over, Xeon 6248R | 24.56 → 0.67 | 37.94 → 0.92 | 30.75 → 1.16 |
| shared, EPYC 9745 | 0.28 → 0.24 | 0.36 → 0.33 | 0.39 → 0.33 |
| shared, Xeon 6248R | 0.43 → 0.41 | 0.57 → 0.55 | 0.70 → 0.61 |

In Chromium on the EPYC `pick` went from 1,200 calls of 14.8 ms to 120 of 2.2 ms handed over. The refinement over `D`'s
shares (`palantir-order`) went from 3.50 to 0.26 s there, its `scan` from 112 to 4.3 ms a call and its `update` from 115
to 6.7.

#### The eigen solve on the graph laid out by its own step

The plan (`planChain`, handed over, Suo's shape on the page's workers) before and after the eigen solve read the graph
laid out by `ordered-graph` instead of laying it out itself: the diffusion map 5.57 → 4.89 GB on 8 workers (a member's
arena 0.63 → 0.56 GB: the graph's columns and weights as read, 98 MB, no longer beside the solve's blocks), Palantir
with its maps 7.85 → 5.69 GB on 8 (the kernel graph, 260 MB a member, let go before the solve).

The page (Suo, Chromium, handed over, alone; before: the wave's last gate, the same engine code; after: load 6.1 to 9.3
for the trajectory and 6.6 to 9.1 for Palantir):

| Run | Counted before | Counted after | Priced after | Time before (price) | Time after (price) |
| --- | --- | --- | --- | --- | --- |
| diffusion map, 8 workers | 5.39 GiB | 4.77 GiB | 4.77 GiB | 19.0 s (22.4) | 19.4 s (22.3) |
| UMAP from a spectral start, 8 | 3.07 GiB | 2.73 GiB | 2.73 GiB | 10.7 s (12.9) | 10.6 s (13.0) |
| Palantir with its maps, 8 | 6.96 GiB | 4.93 GiB | 8.14 GiB (at most) | 60.0 s (122.2) | 59.7 s (121.8) |

Every method's examples (83) and every program's (309) give the same bytes before and after, and the same in
Chromium, Firefox and WebKit on one worker and on eight, on both transports. Palantir's price is its second part
planned at the waypoints' bound, which this change does not move.

### Tried and reverted

| What | Why it went |
| --- | --- |
| One `block-eigen.js` of phase factories with two drivers | Every phase would take its writes, sends and scratch as hooks |
| SVQB's dead rule at (2⁻³⁰)² | Dependent directions counted as live and became noise |
| Reverse Cuthill–McKee as the locality order | 0.6 s more to make for at most 0.3 s saved (its code is kept with the measurement) |
| The product's sums through a scratch lane | 85 ms a product against 57 ms |
| The weights premultiplied by `r_q`, float64 | 494 against 594 ms in one thread at 50 MB more at Suo, held by every member handed over |
| `YᵀY` at every round | 8 of 9 never read |
| Root and pseudotime as two steps of one chain | The map filled into both |
| The earliest cell resolved in the price on the page | Another cell than the run finds on a graph of several parts |
| `graph-eigen`'s top-k answer for the spectral start | On a graph of several parts the k largest pairs are the parts' trivial ones |
| The measurement spike's lazy pool for the shortest paths | No bound on its memory below the entries; the linked buckets hold 16 bytes a vertex |
| The rows copied with their columns ascending | No faster once the queue was linked (240 against 243 ms a source) |
| A circle of `⌈longest/Δ⌉ + 3` buckets | The bound is `+ 2` |
| Running the writer once per block of `D` | Floats merged across runs would differ from one run's, and it fits one program, not the engine |
| The right eigenvectors or the multiscale space computed in the kernel's `elements` | A kernel computes nothing (its arrays may be handoffs the page never holds) |
| A planted Y through `palantir-diffmap` for the automatic terminal states | The maps of a two-armed latent hold harmonics whose extremes lie along the arms; the planted Y is tested on stored maps |
| The waypoint-only refinement with a replay; the Cesàro average; 3,000 stationary steps | Above |
| One grid for every lineage of gene trends | The lineages leaked into each other at the end |
| Palantir planned at the bound of waypoints, unused rows skipped | About 16 % of `D` spent on nothing |
| Keeping the adaptive kernel's limit and saying the difference | Palantir is the reference, and its kernel leaves the pair out |
| One phase with a rounds argument for the waypoints | Its `writes` and `sends` would differ by the argument; the call over one unit would declare what the call over several does not |

### Known limits and open items

- The graph is filled twice when it is read from a file: once for
  `graph-order` (its pattern) and once for `ordered-graph`. A graph a
  neighbors step of the same run makes is linked to both.
- The price counts the small segments as `n · smallLimit`: low for a graph
  made of many parts near 160 cells.
- On handed-over buffers each member holds the whole arena of the graph
  eigen solver (about 1 KB a cell at k = 15); the price lowers the workers to
  what the room holds.
- PAGA's layout is O(K²) a step: 500 steps of a labeling of a few thousand
  categories take minutes. The price says so before a run; nothing refuses
  it. A tie in the tree goes to the smaller pair; scipy's goes where its sort
  puts it.
- The price does not say the earliest cell before a run. A root on a field a
  step of the same run makes is refused when a result is made again from its
  recipe: the field's categories are needed to place the root.
- The leaf order would make a graph product about 10 % faster where a run
  also searches; it is not taken. The locality order is serial (about 0.16 s
  at Suo).
- The JavaScript phases of the shortest paths stay JavaScript (a few
  hundred milliseconds at Suo).
  Without a 64-bit memory, a chain whose spilled arena passes 4 GiB is priced
  with that reason; every engine tested has 64-bit memories.
- Handed over, a refinement delivers each block of `D` whole to every member
  (a dense row stream is not cut into shares); on shared memory, or with `D`
  held, nothing travels.
- A named category no column of the space ends in (or whose cell at an end
  the start does not reach) takes its latest cell by pseudotime, which needs
  `D` first, so that cell is no source of `D`: it is a state of the chain and
  weighs on no cell's projection but through the waypoints near it.
  Palantir's helper skips such a category. A category's cell at an end is
  sought in the root's connected part only (the other parts' rows are not
  numbers in the kept space), where Palantir's spans every cell.
- The stationary distribution after a fixed number of steps can be short of
  stationary on a chain that mixes slowly; `stationaryMove` says how far
  (10⁻⁶ to 8·10⁻⁶ on Pancreas's chains).
- The multiscale space's eigen recipe was measured on Pancreas and run once on
  Suo, not on a graph with a near-cut; a diffusion eigenvalue within 10⁻⁷ of 1
  gives the space a column scaled by more than 10⁷, as Palantir's does.
- A private window holds less than a gigabyte of a run's scratch.
- A part the maps hold few components of gets few columns of the multiscale
  space: `n_components` is the components of all parts together, as
  Palantir's `n_components` is of its one graph.
- Palantir at Suo on handed-over buffers keeps the waypoints' distances aside
  in the computed store, about 2.5 GB (each worker would hold them otherwise),
  so a test of it needs that much free disk beyond the machine's own floor. The
  scale spec runs it in a Chromium window whose files are kept on the disk:
  Playwright's off-the-record window keeps them in memory and refuses 2 GB of
  one file. It is timed in Chromium ({doc}`02_budgets_and_acceptance`) and counts
  6.96 GiB, over the 5 GiB bar. Its handed-over refinement measured the same as
  on shared memory at Pancreas (`palantir-order` `update` 20.6 ns a count in
  both), and its first price is a ceiling: up to 3.46 s for 1.53 s at Pancreas.
- The price's memory limit and its peak are said at the most waypoints a run
  can make, as every price with a declared bound is, and so as a bound ("This
  may need up to … of memory at its peak"); its status line says "May not
  fit". The second part is priced on its own chain, as the run plans it
  ({doc}`11_run_queue_and_price`).
- Palantir's first part's outputs cross through the page (n × L float32 at
  most once a run).
- The stated rates of the waypoints' `pick` (2.8 ns shared, 3.4 handed over) are
  a round of one column's, measured on 3,696 cells; a call now makes a round of
  up to 16 columns. The first run's own rates replace them.
- Gene trends' strength loses digits where a gene's variance is tiny against
  its mean square; within the rounding bound it is 0.
- Kept data this wave made again, said once: the `compute:pca` fingerprint
  moved with the shared pieces (the same bytes); `neighbors`, `umap` and
  `leiden` with the rename; every kept UMAP once with its starts;
  `diffmap` and `neighbors` with `graph-eigen`'s right eigenvectors and the
  shared search; `diffmap` and `palantir-diffmap` with the shared graph
  layout; `neighbors` and `palantir-diffmap` with the WebAssembly
  binaries; `palantir-diffmap` and `palantir` with the multiscale space
  chosen by part and the waypoints' skipped columns; `palantir` and
  `gene-trends` with the graph's layout step, the block's cut and the
  weights' row; `pca`, `neighbors`, `highly-variable-genes`, `dpt`,
  `palantir-diffmap` (through `kernels/neighbors.js`), `palantir` and
  `gene-trends` with the refusal's new home, the programs and the store's
  names (`write/names.js`), and the `store` and `computed` fingerprints and
  the gene indexes' with them; and `palantir` again with the waypoints'
  price.

#### After the trajectory

- A map read from a file whose eigenvalues are all NaN places no cell and is
  refused `root-unplaced`.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| References | `scripts/generate-trajectory-reference.py`, `scripts/generate-palantir-reference.py`, `scripts/palantir-reference.lock` | the fixtures `tests/fixtures/compute/trajectory-reference/`, read by every `compute-validation-<id>` file below |
| The block pieces, LU | `numerics/linalg/block.js`, `lu.js`, `sym-eigen.js` | `numerics-linalg`; PCA's witness in `numerics-programs`, `compute-validation-pca` |
| The graph's weights and order | `numerics/programs/neighbor-weights.js`, `graph-order.js`, `ordered-graph.js`, `graph-input.js` | `numerics-graph`, `numerics-trajectory` |
| Eigenpairs, the diffusion map | `numerics/programs/graph-eigen.js`; `app/compute/methods/diffmap.js`, `kernels/diffmap.js` | `numerics-trajectory`, `compute-validation-diffmap` |
| PAGA | `numerics/programs/paga.js`, `numerics/union-find.js`, `numerics/force-layout.js`; `app/compute/methods/paga.js`, `kernels/paga.js`; `data/connectivity-edges.js` (`directedCsrFromLines`) | `numerics-trajectory`, `compute-validation-paga`, `graph-csr-contract` |
| The root and DPT | `numerics/trajectory-rules.js`, `numerics/programs/root-of-category.js`, `diffusion-pseudotime.js`; `app/compute/methods/dpt.js`, `kernels/dpt.js`, `resolve.js` (`placedCell`) | `compute-validation-dpt`, `compute-resolve-contract` |
| UMAP's starts | `numerics/programs/latent-start.js`, `spectral-start.js`, `paga-start.js`, `umap-layout.js`; `app/compute/methods/umap.js`, `kernels/umap.js`, `kernels/layout-start.js` and `methods/layout-start.js` (the start, shared with ForceAtlas2) | `numerics-umap`, `compute-validation-umap` |
| Shortest paths | `numerics/programs/shortest-paths.js`, `scripts/wasm-numerics/shortest-paths.c` | `numerics-trajectory` (Floyd and Warshall, `tests/helpers/heap-dijkstra.mjs`), `numerics-neighbors` and `numerics-programs` (the twin, `tests/helpers/shortest-paths-twin.mjs`) |
| Output streams, held or spilled | `numerics/program.js`, `numerics/engine/` (`README.md`, "An output stream"), `app/worker-pool/kernel-run.js` (`outputsHeldPlan`, `STATED_SPILL_NS`), `data/kept/computed-store.js` (`spill`, `streamSpill`, `dropSpill`) | `numerics-engine-contract`, `numerics-programs` (`toy-rows-out`, `toy-rows-in`), `computed-store-contract`, browser `computed-store.spec` |
| Palantir's diffusion maps | `numerics/programs/multiscale-space.js`; `app/compute/methods/palantir-diffmap.js`, `kernels/palantir-diffmap.js`, `kernels/neighbors.js` (`searchRecipe`, `searchOf`) | `compute-validation-palantir-diffmap` |
| Palantir's programs | `numerics/programs/waypoints.js`, `palantir-order.js`, `palantir-fates.js` | `numerics-trajectory` |
| Palantir as a method | `numerics/programs/palantir-cells.js`, `codes-at.js`; `app/compute/methods/palantir.js`, `kernels/palantir.js`, `chain.js` (`part`, `partSteps`, `openingSteps`, `outputsWanted`, `outputsLeaving`), `run.js` (`openSecondPart`, `sizedResults`), `price.js` (`chainSplit`, `secondPartOf`) | `compute-validation-palantir` (`tests/helpers/velocity-check.mjs`), `compute-run-contract`, `compute-resolve-contract` |
| Gene trends | `numerics/loess.js`, `numerics/programs/gene-trends-pass.js`; `app/compute/methods/gene-trends.js`, `kernels/gene-trends.js` | `numerics-loess`, `compute-validation-gene-trends` |
| Scale at Suo, and a spilled run stopped and run whole | the methods above, `numerics/program.js` (`rowsCut`, `outputCutOf`) | browser `compute-scale.spec` (alone; the trajectory's Chromium rows), `compute-long-day.spec` (He) |
| A matrix input's row | `numerics/programs/*` (`row` on an input), `data/anndata/reader/compute-reads.js` (`fillObsmRows`), `app/compute/price.js` (`readsObsmRows`) | `numerics-programs` (one cell more), `tests/helpers/kernel-examples.mjs` (`runOnChain`) |
| One result in every engine | every program's and kernel's examples | `numerics-programs`, `compute-kernel-examples`, browser `compute-determinism-*.spec` with `scripts/compare-determinism.mjs` |
| Palantir on few cells, its refusals | `numerics/programs/palantir-cells.js`; `app/compute/methods/palantir.js` (`refusals`), `kernels/palantir.js` | `compute-validation-palantir`, `numerics-trajectory` |
| The adaptive kernel at distance 0 | `numerics/programs/neighbor-weights.js` (`adaptiveStrengths`); `scripts/generate-palantir-reference.py` (`duplicates`) | `compute-validation-palantir-diffmap`, `numerics-graph` |
| The waypoints' rounds, on one unit and over several | `numerics/programs/waypoints.js` (`pickRound`, `COLUMNS_A_CALL`) | `numerics-trajectory`, `numerics-programs`; browser `compute-determinism-*.spec` |
