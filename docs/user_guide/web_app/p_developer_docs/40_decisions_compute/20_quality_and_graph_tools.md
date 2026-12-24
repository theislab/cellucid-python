# Decision record: Compute, doublets, layout quality, label tools, batch mixing, condition enrichment

## At a glance

- **What it is.** Wave 3's second lane: doublets sample by sample (each sample's gene selection and a grouped PCA, the
  scores and the threshold), a layout's nearest cells through the space tree with the kept share, torn and crushed,
  the label programs (purity, spreading, agreement) with the assignment, condition enrichment's neighbourhoods and
  edgeR's quasi-likelihood test, the methods of the quality checks and graph tools, and what holds them first class.
- **Where it lives.** `numerics/programs/layout-neighbors.js`, `kept-share.js`, `label-purity.js`,
  `label-spreading.js`, `label-agreement.js`, `scrublet-scores.js`, `neighborhoods.js`, `abundance-test.js`;
  `numerics/linalg/assignment.js`, `numerics/threshold-minimum.js`, `numerics/linear-models/edger-ql.js`; the methods
  `scrublet`, `layout-quality`, `label-purity`, `label-propagation`, `label-agreement`, `batch-mixing` and
  `condition-enrichment` in `app/compute/methods/` and `kernels/`. Tests: the `compute-validation-*` files of each,
  browser `compute-quality.spec`.
- **What binds it.** The decisions are bullets by topic, not dated rows: G groups are G runs, each group's PCA equal to
  a run over its cells, and one group the earlier bytes; a node of the space tree is bounded by its box; a need and a
  refusal are told by data (2026-12-06).
- **Numbers now.** A layout's nearest cells at Suo take 0.20 to 1.03 s on shared memory (8 threads, 2D and 3D, k 14
  to 42); doublets at Suo about 3.6 minutes in Chromium.
- **Related.** The linear models (limma, TMM, log-CPM), the correctly rounded logarithm and the perplexity search with
  the local inverse Simpson index, first recorded with this lane, are on {doc}`03_numeric_library`. Doublets by sample
  at Suo's full size: {doc}`02_budgets_and_acceptance`.

(compute-record-quality-graph-tools)=
## Quality and the graph tools: the vocabulary, the references, the linear models, the perplexity search and LISI, a layout's nearest cells, the label programs, doublets, condition enrichment, the quality methods, first class

Wave 3's second lane: the vocabulary its methods need (a labeling's explicit none, the Quality, Clustering and
Conditions families, the scikit-learn, scib and miloR reference rows), where its references and the methods' lines
run, limma-trend, TMM and log-CPM moved into `numerics/linear-models/`, the perplexity search shared by t-SNE and the
local inverse Simpson index, a layout's exact nearest cells through the space tree with the kept share, torn and
crushed, the label programs (purity, spreading, agreement) with the assignment and a correctly rounded logarithm,
doublets per sample (the grouped gene selection and PCA, the scores and the threshold, the method), condition
enrichment's programs and edgeR's quasi-likelihood test, the methods of the other quality checks and graph tools
(layout quality of one layout or two, label purity, label propagation, labeling agreement, batch mixing, condition
enrichment), what holds them first class: the golden history, the first-class rows, the agents and the tool
list, and the walk of every method on He, PBMC and Pancreas.

### What it does now

#### The vocabulary: a labeling's explicit none, the families, the reference rows

**The labeling's explicit none.**

A labeling option may declare an explicit none
(`explicitNone: {label, means}` on an entry of `app/analysis/options/option-schema.js`).
Its value is `false`: no field, chosen in so many words. It stands apart from `null`, which is Automatic
(the sample field by its name, a clustering by its name, or none) or, on a labeling a person must name
(`required: true`), none chosen yet. A labeling may now be `required`: it then has no `automatic`, a draft
may hold `null`, and a record that runs is refused until a field or the explicit none is chosen.

Where `false` is read:
- the option's checks (`refuseValue`): `false` is valid only where the entry declares the explicit none;
  `true`, `""` and any other non-key are refused, saying the explicit none is a choice;
- its words: `describeValue` says the choice's own label; `optionValuesWords` (the methods' reference,
  `compute.options`) says `false` with its label and meaning, and `null` only where null runs;
- the action parameter (`actions/definitions/analysis.js` `optionParamShape`): `oneOf: [{type: 'boolean',
  const: false}, {type: ['string', 'null'], minLength: 1, 'x-array': 'obs'}]`, so the agent's tool, the
  Python method (`Literal[False] | str | None`) and the R function ("exactly FALSE; or text or NULL") take
  it, and a replay maps a field's key and leaves `false` as it is (`param-names.js` walks `oneOf`). A
  labeling without an explicit none keeps its parameter byte for byte, so no catalog, tool or version file
  moved;
- the plan (`resolve.js` `labelingKeyOf`): `false` reads no field and makes none (a labeling made first,
  such as PAGA's clusters, is not made), and the plan is the plan of no labeling: no read, its role's entry
  of `shape.labelings` null, one group. The run (`run.js`), the price (`price.js` `readsOf`), the sizing (`sizingValues`) and the
  diagnostics read the plan's input, whose key is null, so they needed no change. What the recipe holds is
  the kernel's: the field it read, as it records any Automatic choice (none for the explicit none: then
  the explicit none and Automatic finding none are one recipe, one result), or `false` as asked (a
  required labeling, which has no Automatic), which the Computed details say by the choice's label
  (`describe.js` `recipeRows` reads `describeValue`);
- the form (`render-options-form.js`): the explicit none is an `<option>` of its own after Automatic, drawn
  with the value `"\u0000none"` (no field's key holds a NUL character: an HDF5 or Zarr name is a path
  segment) and held as `false`; a required option's first choice is "Choose…", disabled, in place of
  Automatic. The status line's "Needs a <label>" (`family-row.js` `neededOption`) and its sentence are
  the option's own refusal, which names the explicit none; `neededOption` also answers the key of the option a
  person names it in (`option`).
- the recipe check (`define-method.js` `parameterGrid`): a labeling with an explicit none is walked at
  `false`, and a required labeling at a named field, so every recipe check (outputs, keys, lines,
  reference) holds at both.
- what an Automatic that reads nothing says: an input may declare its own `none` words (`define-method.js`
  input part `none`, lower case, refused on a kind that always reads something), read before its kind's
  (`INPUT_KINDS[kind].none`) by the form's select and by the recipe's words (`describe.js`) alike, one source
  for both. Batch mixing's Cell types says "Automatic: no cell types", condition enrichment's Adjust for
  "Automatic: no field", label purity's Labeling on a dataset with no categorical field "Automatic: none
  found"; a labeling that declares none says the kind's "every cell together". An input whose run cannot read
  nothing says `none: null` (label purity's labeling: purity is of a labeling's categories): left to an Automatic
  that finds none, the form's line says "Needs a labeling" and Run is off, as for a required labeling
  (`family-row.js` `neededOption`, `FOUND_ONLY`), and a price or an agent's call is refused with the method's
  words. Every method that reads a labeling was checked on a dataset with no categorical field: the form says what
  it needs exactly where the price refuses (propagation, agreement, doublets, batch mixing and condition enrichment
  by their required fields, purity by its declaration); the others read none as their words say, or make clusters
  first (dendrogram, PAGA). The form
  first read the kind's words while the recipe read the input's, so both optional labelings said "every cell
  together", where their none groups nothing. The option's `defaultText` was not taken: it is the docs table's
  words of the default, and the recipe would then need a second declaration.

**The families.**

Quality ("how well the cells are measured, laid out and mixed") holds doublets, layout quality, batch
mixing and label purity; its title is Quality (it was Quality control, which says only the first).
Clustering's help adds carrying a labeling to the cells that have none and comparing two labelings (label
propagation, labeling agreement). A new family, Conditions, holds condition enrichment, after Quality.
A family with no method has no row, so a family shows once a method of it has landed (Quality with doublets).

**The reference rows of quality and the graph tools.**

`REFERENCE_PACKAGES` gains, each with its name as its authors write it: `sklearn` (scikit-learn,
Python, `sklearn.`: `semi_supervised.LabelSpreading`, `metrics.adjusted_rand_score`), `scib` (scib,
Python, `scib.`: harmony's LISI as scib computes it, `metrics.ilisi_graph`, `metrics.clisi_graph`) and
`miloR` (miloR, R, `miloR::`: `testNhoods`; Milo's reference is miloR in the R environment).
Doublets stand for `sc.pp.scrublet` (scanpy's row). Layout quality and label purity may stand for a
paper (Kobak and Berens 2019; the paper form needs no row) or for one of these.

#### Where the references run

**Where the references run.** Every reference is made offline, never at test time.
- scanpy's `pp.scrublet` (the doublets' reference) calls scikit-image's `threshold_minimum`. scikit-image 0.25.2 (BSD-3)
  is in `compute-references` with what it needs (imageio, lazy-loader, tifffile); nothing already pinned moved. 0.25.2
  is the version the doublet measurements ran with in the datasets environment. With the lock as a constraint, 0.26.0
  resolves without moving a pin either; scanpy's neighbours run in the environment as locked.
- LISI's arithmetic is read from scib's source (MIT, scib 1.1.7, `scib/metrics/lisi.py`: `Hbeta`,
  `compute_simpson_index_graph`). scib requires igraph and leidenalg, which are GPL, so it cannot enter
  `compute-references`; it is installed into the GPL environment `palantir-ref` (pinned in
  `scripts/palantir-reference.lock`) and run there only as a black box, for its lines (below).
- harmonypy 2.1.0 (GPL-3) runs only as a black box, for LISI per cell (`harmonypy.compute_lisi`), in the GPL
  environment `palantir-ref`. It needs only numpy; nothing moved. Its source is not read.
- miloR 2.8.1 (GPL-3) runs only as a black box, with the R environment's R, from an R library of its own
  (`.environments/milor-ref`, put first in `.libPaths()` by `milor-ref/bin/Rscript`). bioconda builds miloR for no
  Bioconductor release this platform's R has (its newest, 1.10.0, needs a BiocNeighbors bioconda does not carry for
  osx-arm64), so it is built from Bioconductor 3.23's sources, the release of the environment's edgeR 4.10.7 and limma
  3.68.5. Into the R environment itself it would have moved two packages: marquee (ggraph → ggforce → marquee) needs
  systemfonts ≥ 1.3.3 and textshaping ≥ 1.1.0 where the environment holds conda's 1.3.2 and 1.0.5, and
  `install.packages` replaces an installed dependency that is too old. conda-forge's newer builds of those two do not
  solve without moving more, and 46 of the environment's packages were installed by R and are unknown to conda (a conda
  install of miloR's dependencies would have replaced ggplot2 4.0.3 and RcppEigen 0.3.4.0.2). So, as a reference package that would move a pinned version gets an environment of its own, its
  own library: 38 packages (272 MB), the R environment's packages unchanged (the same names and versions before and
  after), its one addition conda-forge's `libxml2-devel` (headers and `xml2-config`, 80 kB), without which igraph's build
  took the first `xml2-config` on the PATH (another installation's) and linked a libxml2 the environment cannot load.

**What scib's lines compute (for the method's differences from its reference).** scib's `ilisi_graph` and
`clisi_graph` recompute 15 neighbours, then take each cell's 90 nearest by shortest paths over that graph; perplexity
⌊90/3⌋ = 30; weights `exp(−β·d)` on those distances, unsquared; β by doubling, halving and bisection from 1 to
|H − log 30| ≤ 1e-5, at most 50 steps; Simpson's index `Σ_b (Σ_{j∈b} p_j)²` over every neighbour; a cell whose entropy
is 0 gets −1; LISI is its inverse; the summary is the median over cells (NaN left out), scaled `(m − 1)/(B − 1)` for
iLISI and `(C − m)/(C − 1)` for cLISI. harmony's LISI, which Cellucid's matches cell by cell, takes the embedding's
nearest cells instead of shortest paths over a graph.

#### A layout's nearest cells through the space tree; the kept share, torn and crushed

Each cell's `k` nearest other cells in a 2-D or 3-D layout are found exactly, through the space tree ForceAtlas2's
repulsion is summed on (`numerics/space-tree.js`, `numerics/programs/space-tree.js`): one program, `layout-neighbors`,
builds the tree of the layout's rows once, gives every node a box, and walks the tree once for each placed row, the
walks cut into runs of the tree's order. The answer is each row's `k` nearest by squared distance, an equal distance to
the smaller row, −1 past the other placed rows there are, and −1 throughout for a row with a value that is not finite,
which no list names. The same answer on any gang, on both transports and in every engine, whatever the tree's leaves,
levels or cut: no recipe records them.

`kept-share` reads those lists beside a graph of distances: each cell's share of its `k` nearest in the latent (its
graph row's `k` smallest distances, ties to the smaller cell, itself, a distance that is not a number and a cell of no
place left out) that its as many nearest in the layout hold, a value of each cell and summed over them. With Split,
it reads lists of `3k` and says each cell's **torn** (`|H \ L³|/|H|`, its latent nearest not even among the layout's
`3|H|` nearest: a neighbourhood the layout pulled apart) and **crushed** (`|L \ R₂|/|L|`, the layout's nearest that
are more than two graph steps away, in no row of the cell and of the cells its row names: cells brought in from
elsewhere). Both differ from `1 − share`, which counts a near miss: with lists of one size, the plain set differences
would be the same count.

t-SNE's kept share reads `layout-neighbors`: one implementation of "a layout's nearest cells", exact.

#### The label programs and the assignment

**The label programs and the assignment (purity, label spreading, labeling agreement).**

Three kernel programs and one solver hold the arithmetic of label purity, label propagation and labeling agreement
(`numerics/programs/label-purity.js`, `label-spreading.js`, `label-agreement.js`; `numerics/linalg/assignment.js`).
Their methods hand them a graph and a labeling's codes (−1 for a cell of none) at scope rows and land what they answer.

**Label purity.** A cell's purity is the weight of its neighbours of its own category over the weight of its neighbours
of any category. A neighbour of no category counts in neither sum: an unknown label is not a different one. The sums are
float64 in the row's stored (ascending) order and the quotient is rounded once to float32, which is scipy's sparse
product of the graph with 0/1 indicators, so the purity is scipy's bits (held on three graphs of 250 to 400 cells). A
cell of no category, or whose neighbours have none, has no purity. Each category's cells, purity sum and boundary cells
are tallied by one unit, the cells in order. At Suo (561,947 cells, 12.56 M entries, 69 cell types) a run takes 23 ms
on 10 workers sharing memory and counts 0.17 GiB.

**Label spreading.** scikit-learn's `LabelSpreading` on a graph it is handed, step for step:
`S = D^−½ W D^−½` from the graph's weights (each entry `(w / √d_i) / √d_j`, scipy's normalised Laplacian negated, its
diagonal 0), `F⁰ = Y`, `F^(t+1) = α·(S·F^t) + (1 − α)·Y`.

- *The stop is scikit-learn's.* Before each step it reads the change of the step before, the sum of `|F^t − F^(t−1)|`
  over every cell and class (at the start, the labelled cells), stops where it is under `tol`, and never reads the
  change of the last step allowed (`max_iter`). `tol` 1e-3 and `max_iter` 30 are its defaults. The sum is made in one
  order whoever runs it: each class over fixed units of 1,024 rows in unit order, then the classes in ascending order.
  So the step a run stops at is the data's, and every result is one result. It is not numpy's order, so a change
  within a few units in the last place of `tol` could stop a step apart from scikit-learn; no reference run comes near.
  A fixed step count was the design's first answer (no "until it settles"); it gave other results where
  scikit-learn stops early, and a stop on these bits is as deterministic.
- *The classes in blocks.* Each class is a column of its own. Where two float64 snapshots of every class fit in
  `SNAPSHOTS_BYTES_MOST` (1 GiB; Suo's 69 classes take 620 MB), the steps run once over all of them. More classes run
  in blocks, and since the stop reads the change of every class, the blocks run twice: every block but the first to
  the last step the stop can read, writing each class's change a step; then the first block, stopping where the
  changes of all the classes say; then the others to that step. Each block folds into a cell's best class, best value
  and sum in ascending class order, so the bytes are the same in any blocks (held on blocks of 1, 2 and all but one).
  The design's blocks of 8 classes assumed a fixed step count, where each block runs alone; with scikit-learn's stop
  that would run every labeling twice.
- *The answer.* A cell's class of largest `F` (ties to the smaller class) and that value over the row's sum, rounded to
  float32 (`predict_proba`'s largest). A row of zeros has no label: scikit-learn labels it with its first class. On
  request, every row over its sum (`label_distributions_`).
- *Validation.* Seven scikit-learn runs on three graphs (α 0.05 to 0.99, `tol` 1e-3 and 0, `max_iter` 7, 12 and 30):
  the same step count (4, 6, 6, 7, 12, 30, 30), the same labels on every reached cell, the distributions 60–70% bit
  for bit and the rest within 6e-16 relative (the bar is 1e-12).
- *Suo.* A seeded tenth of the cells labelled, α 0.2: 9 steps, 3.1 s on 10 workers sharing memory (load 7–15; a step
  345 ms), 0.77 GiB counted; on 4 workers handed over 6.1–9.6 s (load 22–26), 3.5 GiB counted, since every member holds
  both snapshots: the page's plan gives a handed-over run fewer workers where its room asks. The prototype took 530 ms
  a step on 8 workers; the budget set before the build (26 s) assumed 30 steps.
- *The price* states the most a run does, `max_iter` steps, so a run that stops at 9 of 30 takes about a third of it.
  A step's time is the finding of each entry's row as much as the classes then read from it: the row was written by
  another worker in the step before. Counted by the classes alone, an entry took 2.7 to 8.9 ns a class on five
  datasets of 20 to 128 classes; with 60 classes' time for finding a row (`FOUND_ROW`) it takes 1.5 to 2.6 sharing
  memory and 1.7 to 3.9 handed over (stated at 2.2 and 3.8). Thirty steps then take 0.9 to 1.6 times what is stated,
  and a first price, a ceiling, says twice that (an EPYC 9745, 14 workers, load 50 to 100; under load 160 to 180 the
  same steps took up to 2.6 times as long handed over).

**Labeling agreement.** The cells both labelings name, as scikit-learn is handed them (`labels_true` the reference).

- *The adjusted Rand index* is scikit-learn's bits. Its three sums of products of counts (`Σ n²`, `Σ n·n_l`,
  `Σ n·n_r`) pass 2⁵³ past about 95 million cells and their products past 2¹⁰⁰ much sooner, so the unit sums them
  exactly as a head and a tail of whole numbers (each product cut into two exact halves, each addition's rounding
  error, a whole number, carried into the tail), and the plan makes the index from whole numbers (BigInt) as Python
  does, rounding the numerator and the denominator to doubles once each. Bit for bit on all nine reference tables, of
  3 to 3,000,000 cells.
- *The normalised mutual information* is scikit-learn's bits. It is scikit-learn's formula term for term (each term's
  operations in its order, the terms under 2⁻⁵² set to 0, the clip at 0, the arithmetic mean of the entropies) and
  numpy's summation order (`pairwiseSum`, numpy's `pairwise_sum` with the reduction's +0 start: bit for bit on 13
  lengths), and each logarithm is correctly rounded (`det-math.js` `logRounded`, below). numpy's logarithm is the
  platform's, correctly rounded on every value the reference tables take (checked against 60-digit `decimal`), so the
  two agree to the bit; `det-math.js`'s `log` (msun's, within one unit) differs from it on 9 of those 534 values. That
  last bit matters where the labelings hardly agree (NMI 1e-5 and 3e-4): the terms, sums of logarithms of 15 to 30,
  cancel to the score, and with `log` the score was 1.1e-12 and 1.2e-12 of itself away from scikit-learn's (and 2.4e-16
  on a three-million-cell table). With `logRounded` all nine reference tables, 3 to 3,000,000 cells, are scikit-learn's
  bits, and the score is the same bits in every engine.
- *The match.* One-to-one: the assignment of largest total of cells between the categories present
  (`linalg/assignment.js`), a pair of no shared cell no match; majority: each category to the reference category with
  most of its cells. A cell agrees where its reference category is its category's match.
- *The assignment* is the Hungarian algorithm by shortest augmenting paths with potentials: rows of the smaller side
  added in order, columns scanned in order, a strictly smaller reduced cost taken, so ties go to the smaller index and
  the assignment is the data's alone. With whole-number weights every potential is whole, so it is exact; it equals
  scipy's `linear_sum_assignment` totals on 42 matrices and a search of every assignment on 400 small ones. It works
  in a work its caller hands and makes nothing.
- *Suo.* `cell_type` (69) against `LVL2` (16): 10 ms on 10 workers, 0.014 GiB.

#### Doublets: each sample's gene selection and the grouped PCA

Scrublet (scanpy's `pp.scrublet` with `batch_key`) needs, for each sample, its own gene selection and its own PCA.
Wave 1's four programs of the Prepare methods do both, extended so every sample runs on the same traversals of the
matrix rather than one chain a sample:

| Step | Program | What changed |
| --- | --- | --- |
| Each cell's total over every gene, genes with a value | `matrix-totals` | nothing |
| Each sample's median total, the cells it scores | `group-medians` (new) | numpy's median of the kept cells' totals above 0 (scanpy's `_compute_nnz_median`), a cell kept when it has a sample and at least `least` genes with a value (`filter_cells(min_genes=3)`) |
| Each (gene, sample)'s moments | `hvg-pass` | an input `batchTarget`: each cell scaled to its own batch's target (`normalize_total` run batch by batch); a cell of no batch has no target, so no value |
| Each sample's selection | `hvg-select` | `combine: 'each'`: no batches combined; each batch selects by its own statistics over the genes in at least `minCells` of its cells (`filter_genes(min_cells=3)` then scanpy's single-batch rule); outputs the union ascending, each gene's place in each batch (`member`) and each batch's count (`selectedOf`) |
| Each cell's total over its own sample's genes | `matrix-totals` | `params.groups` with `groupOf` and `member`: an entry adds where its gene is of its cell's group; a cell of no group has no total |
| One PCA of every sample | `pca-krylov` | `params.groups` (each group's cells, genes, `k`, `l`: `groupedKrylovSizes`) with `groupOf` and `member`; and values `norm` (scaled counts without the log, float32, made once in place where the stream is resident, as `log1p`'s) |

**The grouped PCA.** Each group of cells is a problem of its own: its moments, its start (the same Rademacher draws by
var position and column), its basis, its orthogonalisations and QR decompositions, its Rayleigh–Ritz step, its dead
rule, its sign rule, its `k_g = min(k, n_g − 1, G_g − 1)` and `l_g = min(k_g + 10, G_g)`; `q` is one for all. Every
problem's products share each traversal: a cell's row multiplies only its own group's block, found through
`member[gene · groups + group]`. The dense steps run every group's units side by side in one call (25 QR
decompositions of Suo's samples in parallel where one PCA has one).

#### Doublets: the scores and the threshold

`scrublet-scores` (`numerics/programs/scrublet-scores.js`) is the last step of the doublets chain: it reads the
grouped PCA's scores, each cell's total over its own sample's selected genes and each cell's scored sample, and for
each sample on its own draws the doublets' parents, simulates the doublets in PCA space, finds every point's nearest
neighbours exactly, scores every point as scanpy does, and after every sample finds each sample's threshold as
scikit-image's `threshold_minimum` finds it (`numerics/threshold-minimum.js`). Its phases: a census (each sample's
cells, ascending), the pairs (one call a sample, one unit: Floyd's draws are a sequence), the points (one call a
sample, 2,048 points a unit), the search (one call a sample, 256 query points a unit, each unit in steps of about
4 M distances), the thresholds (a unit a sample) and the placing of each cell's score and call at its scope row.

#### Doublets: the method

`scrublet` (Prepare › Doublets; `app/compute/methods/scrublet.js`, `kernels/scrublet.js`) is scanpy's `pp.scrublet`
with `batch_key`: every sample on its own, every sample in the same passes. Its chain is the programs above:
`matrix-totals` over every gene, `group-medians` (each sample's median total and the cells it scores, those with a
value in at least 3 genes), `hvg-pass` (each gene's moments in each sample, the counts scaled to the sample's median),
`hvg-select` each sample its own (seurat's cut-offs over the genes in at least 3 of its cells), then a second part:
`matrix-totals` by sample (each cell's total over its own sample's genes), `pca-krylov` by sample (z-scored counts
normalised to 10^6 over the sample's genes), `scrublet-scores` (the doublets simulated in the components, the exact
search, the scores and the thresholds).

**scanpy's neighbour lists, and what Compute is validated against.**

scanpy's Scrublet means each point's list to be the point itself then its `kAdj − 1` nearest others
(`_get_indices_distances_from_sparse_matrix`: "the first column corresponds to the cell itself"). On its exact path
(scikit-learn, below 8,192 points, or `use_approx_neighbors=False`) it adds the point itself only where no row of the
whole search already starts with its own index (`_has_self_column` asks `any`); in Scrublet's search some row nearly
always does (a doublet of a cell with itself lies exactly on that cell), and then every list holds the nearest others
alone, while the score keeps `n = kAdj`. Measured: in all 10 seeds of the synthetic file's one sample scanpy's lists
held no point itself; the simulated scores' top mode sat at `nd = 80` of `n = 81`, the thresholds 0.229–0.263 against
0.289–0.407 with the point itself (Cellucid: 0.285–0.429). On PBMC by the exact path as it is, thresholds 0.172–0.179
and 606–638 called; as scanpy means it, 0.189–0.194 and 582–599, which is what scanpy's default (pynndescent, which
lists the point itself) gave in the scores' measurement above (0.1856–0.1944). Compute lists the point itself always: scanpy's
meaning, and its default at the sizes of real samples. The references (`scripts/generate-scrublet-reference.py`) are
scanpy's `pp.scrublet` with exact neighbours and each list as scanpy means it (`listed_with_itself`, one more
neighbour asked of scikit-learn so a row that holds the point itself still holds every other); the method's
`differsFromReference` says the exact path's behaviour.

#### Condition enrichment's programs

Condition enrichment (Milo: Dann, Henderson, Teichmann, Morgan & Marioni 2022) is four kernel programs a chain runs
after the neighbours its method makes first (Milo's own, at k = 30 other cells):

1. `neighborhoods`, as miloR 2.8.1's `makeNhoods(prop, k, d, refined = TRUE, refinement_scheme = "reduced_dim")`
   makes them: of the cells whose latent row is finite, `⌊prop · placed⌋` with the smallest draw
   `draw(key3(seed, cell, 0), 0)`, a tie to the smaller cell, are drawn. Each drawn cell is refined: the median of
   each latent column (numpy's, in float64) over its `k` nearest others (its row of the graph of distances, not the
   cell itself), and the cell nearest that median (squared distance in float64, a tie to the smaller cell), sought
   among the drawn cell, its nearest and each of their nearest (two steps of the lists). A drawn cell with no placed
   neighbour is its own index. The index cells, each once and ascending, are the neighbourhoods; a neighbourhood is
   its index and the index's row of the symmetric graph (miloR's graph: the union of each cell's 30 nearest), which
   `nhood-counts` and `nhood-spread` read. Each one's kth distance is the largest of its index's row of the graph of
   distances (pertpy's `nhood_kth_distance`; 0 for a row with none). The program reads the latent and the graph of
   distances only; the method's chain hands the symmetric graph's pattern to the counts and the spread.
2. `nhood-counts`: each neighbourhood's cells (its index and its row) by group (a sample's cells of one condition; a
   condition where there is no sample field) and in all, and the scope's cells of each group.
3. `abundance-test`: the groups' library sizes are their column sums over every neighbourhood (miloR's and
   pertpy's); a group with none, or whose design row holds NaN (paired, a sample of one condition), is left out, then a
   neighbourhood with no cell in the groups kept (pertpy's filter), then a column of the design that the groups kept
   make a combination of those before it (`designRank`, as R's `lm`). edgeR's quasi-likelihood test as miloR calls it
   (below) gives each neighbourhood its log2 fold change, average log-CPM, F and p, in phases: census → collect (the
   samples and neighbourhoods kept, TMM, the preparation) → profiles (units of 512 rows) → trend → fits (units of 512
   rows) → test (the moderation, the F tests, the spatial FDR). Milo's spatial FDR is the weighted Benjamini-Hochberg
   adjustment (pertpy's `_weighted_bh`) with each neighbourhood weighed by the inverse of its kth distance. Its outputs
   are miloR's columns (`logFC`, `logCPM`, `F`, `pValue`, `spatialFdr`), its summary adds `commonDispersion`,
   `trendRows` and `dfPrior`. With no sample field it gives each neighbourhood's smoothed log-ratio of the two
   conditions, `log2((a + ½)/(A + 1)) − log2((b + ½)/(B + 1))`, and no p.
4. `nhood-spread`: each cell's mean log fold change over its neighbourhoods with one, in neighbourhood order, and
   whether more than half of them have a spatial FDR under `alpha`; a cell in none has no value.

#### edgeR's quasi-likelihood test

Condition enrichment tests each neighbourhood's cells across samples with edgeR's negative-binomial quasi-likelihood
F-test, as miloR 2.8.1's `testNhoods` calls it: TMM (`normLibSizes`), `estimateDisp(y, design)`, `glmQLFit(y, design,
robust = TRUE)` in its edgeR 3 form, `glmQLFTest(fit, coef)`. It is built in `numerics/linear-models/` in four modules over
`edger.js` and `limma.js`:

- `nb-glm.js`: the negative-binomial GLM of one row (a one-way layout fitted a group at a time by the one-group
  scoring of `mglmOneGroup`; any other design by Fisher scoring with Levenberg's damping, stopped by edgeR's rule; a
  row whose fit edgeR's `mglmLevenberg` gives up on, `failed`, is taken to its maximum here, and no reference holds one),
  the deviance as edgeR takes it, the Cox–Reid adjusted profile likelihood, the residual df with fitted zeros left out
  (the rank of the kept rows by `limma.js` `designRank`), and the row without them (`nbWithoutFittedZeros`). Its sums and
  its LDLᵀ skip the zeros of the design, of which a term for each donor is nearly all (`orderInto`).
- `nb-dispersion.js`: `estimateDisp`'s trended dispersion: the rows summing to 5 or more, their profile likelihoods at
  21 dispersions `0.1·2^t` without their fitted zeros, the common dispersion (the maximum of their sum), locfit's local-constant smooth of each
  column over the average log-CPM (the tree of fit points, the tricube means, the straight line between them), each
  row's maximum of Forsythe–Malcolm–Moler's spline.
- `limma-robust.js`: limma's `squeezeVar(robust = TRUE)` with limma 3.60's estimators, the average log-CPM as covariate
  (`fitFDistRobustly`, Phipson et al. 2016), started from `limma.js`'s moment estimate (`fitFDistAlone`, one
  implementation with `eBayes`).
- `edger-ql.js`: the test in five steps over one shared state (prepare; profiles, a range of rows at a time; trend;
  fits, a range at a time; test), so `abundance-test` runs the two heavy steps on every worker.
- `numerics/lowess.js`: R's `stats::lowess`, which limma's robust trend takes.

Differential expression across samples takes the same test where it is asked for (`app/analysis/stats/quasi-likelihood.js`),
of several columns too; its default is limma-trend (`limma-trend.js`).

#### The quality checks and the label tools: the methods

**Layout quality** (`layout-quality`, Quality). For each cell, the share of its `k` nearest cells in the latent space
that are among its `k` nearest in a layout of 2 or 3 dimensions (Kobak & Berens 2019's k-NN preservation, a value a
cell; `k` is `n_neighbors − 1`, 14 by default), from `layout-neighbors` and `kept-share` (above). With Split, torn and
crushed tell the loss apart. It writes `obs['<basis>_quality']` and with Split `<basis>_torn`, `<basis>_crushed`,
`<basis>` the obsm key without `X_` (`umap_2d_quality` of Suo's `X_umap_2d`), one set of keys a number or a given name
suffixes together. With a second layout (`basis2`) both layouts are judged against the same nearest cells in the
latent space (the one graph of distances, read once a layout from the same neighbours), each layout's share is written
(`<basis2>_quality`, with Split its torn and crushed) and each cell's difference `<basis>_vs_<basis2>_quality`, the
first share less the second (positive where the first keeps more), float32 as numpy subtracts two float32 columns,
missing where either share is. `basis2` is an embedding option with an explicit none, `false`, its default ("None":
the first layout alone); left to Automatic (`null`) it reads the first layout's basis in its other dimension, of 2
and 3: the embedding whose key is the first's without its dimensions' token (`_1d`, `_2d`, `_3d`) and whose columns
are not as many (`X_umap_3d` of `X_umap` and of `X_umap_2d`; `X_umap` of `X_umap_3d`), the first in the file's order.
Where the dataset holds the first layout in one dimension alone, the form says "Needs a second layout" (Run off, the
sentence naming the layout) and a run is refused naming the embeddings there are. A layout compared with itself is
refused (`same-layout`).

**Label purity** (`label-purity`, Quality). Each cell's weight of its graph neighbours of its own category over the
weight of its neighbours of any category (the `label-purity` program, above), `obs['<labels>_purity']`. The summary
counts cells under Boundary (0.5); the by-group diagnostic shows each category's purity. Labels left to Automatic read
a clustering by its name, else the first categorical field; with none to find, the form needs one named (its input's
`none: null`) and a run asked anyway is refused (`no-labels`).

**Label propagation** (`label-propagation`, Clustering). scikit-learn's `LabelSpreading` on the neighbour graph (the
`label-spreading` program, above): each cell takes its category of largest weight, its confidence that category's
share. It writes `obs['<labels>_propagated']` (the labeling's categories, those read as no label left out, each
keeping its colour) and `<labels>_propagated_confidence`. Categories with no label (`unlabeled`: "Unknown" and the
like, a `categories` option of the labels' own field) are found first (`codes-subset`) and read as cells of no
category (the spreading's `unlabeled` input, the cells ascending), and left out of the column written. Keep the labels
given (on by default): a labelled cell keeps its label, its confidence that label's share; off, every cell takes its
category of largest weight, as scikit-learn's `transduction_` (the summary counts the labelled cells whose
neighbours outweigh their label either way), done in the program's last phase, since the page holds no codes.

**A run whose steps the data decide.** A program states the work the data decide with `atMost` on a phase
(`numerics/program.js`) and a run's own work from its summary (`work(S, params, done)`, `workAtMost`). The price of a
chain with such a step is of the most steps and says "up to about …" (`upTo`); a run is noted at the work it did
(`kernel-run.js` `noteKernelRuns` hands `workOf` the run's summary), so a run that stops at 9 of 30 steps teaches the
true time a step and the next price of 30 holds. The rates (shared 4.0 ns, handed 3.2 ns a count of the step) are of a
run of the most steps at Suo.

**Labeling agreement** (`label-agreement`, Clustering). Two labelings of the same cells: scikit-learn's adjusted Rand
index and normalised mutual information (arithmetic mean) of the cells with both, the same bits; each category of
Labels matched to one of the reference (One to one: the assignment of the most cells, Kuhn–Munkres; Majority: each
category's most frequent); each cell flagged where its reference category is its category's match (missing where it
lacks either). It writes `obs['<labels>_vs_<reference>_agreement']` and `uns['<labels>_vs_<reference>_agreement']`
(`ari`, `nmi`, `matching`, `categories`, `matched` ("" for none), `reference_categories`, `matched_cells`, `cells`,
`contingency`).

#### Batch mixing and condition enrichment: the methods

**Batch mixing** (`batch-mixing`, Quality). Each cell's local inverse Simpson index (Korsunsky et al. 2019) of a batch
field (iLISI) and, where a labeling of cell types is read, of it (cLISI): `obs['<batch>_lisi']`, `obs['<labels>_lisi']`.
One chain: neighbours of its own made first (`batch_mixing_neighbors`, ⌊3 × perplexity⌋ + 1 = 91 at 30, t-SNE's rule
`perplexityNeighbors`, read again while the perplexity stays), then the `lisi` program on their distances. The
summary's medians are numpy's `nanmedian` over the cells (−1 counted, as scib counts it), the scaled indices scib's:
iLISI `(m − 1)/(B − 1)`, cLISI `(C − m)/(C − 1)`, `B` and `C` the categories the cells hold. The two medians are selected
on an analysis worker (`COMPUTE_MEDIAN`, `app/compute/order-statistics.js` `mediansOf`): a kernel names the reads whose
medians its summary takes (`kernel.medians`, checked by `define-method.js`), and the run computes them before the
summary, which stays a plain function of what it is given. Medians by batch and by
type are `compute.result {by}` and the by-group diagnostic (iLISI and cLISI by cell type).

**Condition enrichment** (`condition-enrichment`, Conditions). Milo (Dann et al. 2022): the four programs above on
neighbours of its own (`condition_enrichment_neighbors`, `n_neighbors = 31`: miloR's k = 30 other cells), read as two
inputs of one option, the rows (connectivities) and their distances, made once. The test is of units, a sample's cells
of one condition: `~ [covariates +] condition` over them all, or, with Pair samples (`paired`), `~ sample + [covariates +]
condition` over the samples that have both. It writes
`obs['<c>_enrichment_logfc']`, `obs['<c>_enrichment_significant']` (with samples; a nullable boolean where a cell is
in no tested neighbourhood), `uns['<c>_enrichment']` and `uns['<c>_enrichment_index']` (the index cells by original
position, names in a written file). The record holds the parameters (`condition_key`, `test`, `reference`,
`sample_key`, `paired`, `covariates`, `prop`, `alpha`, the design's columns and `test_kind`: `edgeR-QL`, or `log-ratio`
with no samples), the samples the design holds with their conditions (`samples`, `sample_condition`: a sample tested in
both conditions stands once for each), and miloR's columns of
each neighbourhood: `logFC`, `logCPM`, `F`, `PValue`, `SpatialFDR`, with `size` and `kth_distance`. With no sample
field (`sample_key: false`, "No samples") it gives each neighbourhood's smoothed log-ratio of the two conditions, no
test and no flag; its lines are miloR's `makeNhoods` and the ratio.

#### Where the methods' lines run

The lines each method answers (`code`) are run offline by `scripts/generate-method-lines.py`, in chains of
`scripts/lib/method-line-cases.mjs`, and `tests/compute-method-lines-contract.test.mjs` holds every method's lines to
the ones that ran: 34 chains, 33 in Python (batch mixing's in `palantir-ref`) and one in R (condition enrichment's, in
`milor-ref`), so the contract covers every method. Where a chain runs is decided by its references, not by the chain:
each step's method has a reference (a row of `REFERENCE_PACKAGES`, keyed by the name its language loads it by:
`scanpy`, `sklearn`, `scib`, `miloR`), and `referencePackage(reference)` answers that name, the name the lines call it
by (the row's prefix: `sc`, `np`, `miloR`) and the language. A chain is of one language (a chain mixing two is refused
where the chains are written) and loads its steps' packages beside its `needs` (what a reference calls only for some
options: igraph for scanpy's Leiden and PAGA, scikit-misc for seurat_v3, scikit-image for Scrublet's threshold when
none is given). The script offers each chain to the
reference environments of its language in order and runs it in the first that has every package installed: Python
`datasets`, `compute-references`, `palantir-ref`; R `r`, `milor-ref`. A Python chain's namespace binds each reference
package to the name its lines call it by (`palantir`, `scib`) beside `sc`, `np`, `pd` and `adata`. An R chain runs in
a worker of its own (`scripts/lib/method-lines-worker.R`, the Python worker's protocol: one line of JSON for the
installation, one a chain) on `sce`, a SingleCellExperiment of the cells' fields (colData; a categorical field a
factor) and latent spaces (reducedDims), exported once a run by the first Python environment as anndata opens the
file. `ran` records each reference's version under its row's name, and the contract asserts every chain ran with every
package its references load.

#### First class: the golden history, the first-class rows, the agents and the tool list

- **The golden history holds every quality check and graph tool.** Its dataset gains the samples the cells were
  captured in (`sample`: four samples dealt in turns of five, and a fifth of the first six cells alone) and each
  sample's condition (`condition`: the first two controls, the rest stimulated). A branch "Quality" from the tip of
  "Cut" records, each a step: doublets of every cell's counts by sample; the quality of ForceAtlas2's 2D layout
  compared with its 3D one (the second layout left to Automatic) with Split, and of t-SNE's layout alone; the purity
  of the first clustering over the mapped graph; that clustering carried over to one of its categories read as no
  label; the agreement of `leiden_R` (the cut's) with the first clustering; batch mixing of the samples with the cell
  types; and the stimulated samples' enrichment against the controls' by sample. The methods that read neighbours with
  distances read the neighbours of "Computed" (named, so their steps follow no mapped graph); the others follow the
  mapped graph. Python, R and the browser's copy are held to the same rows and values.
- **A sample that finds no threshold.** The six-cell sample's simulated doublets' scores do not part in two modes, so
  its cells have a score and no call: the copy and both packages write `predicted_doublet` as a nullable boolean, the
  six cells missing, and `uns['scrublet']['batches']['s5']` holds no threshold; scanpy's
  `sc.pl.scrublet_score_distribution` draws that sample with no threshold line.
- **A result carried as its recipe, of an input of no key.** t-SNE's layout quality is kept by the store the file does
  not read, so the session carries its recipe alone, whose second layout (`compared`) is an input of no key: the
  packages' recipe-only path is held on it.
- **The cells a result names are among its cells.** The generator refuses an element that names a cell its result was
  not computed on (the plan hands a method that writes cells the scope's original positions, `shape.originals`).
- **An in-place save over the golden's tips** (the browser only; the packages write a whole copy): the clusterings'
  tip saved into the folder, then the quality tip: the quality checks written, each marked by its result; the
  sub-clustering's `leiden_R`, which the first save wrote, replaced by the cut's under both marks, whatever overwrite
  says; everything else the first save wrote of the same results unchanged; t-SNE's quality left out, its recipe
  alone.
- **First-class rows** on a fixture of 400 cells of four planted types in four samples
  (`scripts/generate-quality-fixtures.py`, in the compute-references environment): doublets (`doublet_score`,
  `predicted_doublet` with composition by it, `uns['scrublet']` drawn by its diagnostic), layout quality
  (`umap_quality`, `umap_torn`, `umap_vs_umap_3d_quality`), purity, propagation (`annotation_propagated` with Marker
  genes of it, its confidence), agreement (the flag and its record), LISI, and condition enrichment (the log fold
  change, the nullable significance, the record, the index cells highlighted as a group). The stored twins are
  scanpy's Scrublet and, for the others, the arithmetic Compute's validations hold them to (scikit-learn's
  LabelSpreading, ARI and NMI, SciPy's matching, scib's LISI); the enrichment's is of the shape Compute writes, its
  numbers a binomial test, never a reference of the method's. A Pancreas copy (doublets of one sample, layout quality
  of its UMAP against its 3D one, purity, propagation and agreement of its clusters) is read by scanpy: the score
  distribution of the one sample, every column drawn, and cellucid-python's apply equal to the copy.
- **Agents.** The instructions say how the quality checks are asked for, in one clause after lane A's (doublets a
  sample at a time, two layouts compared, the label tools, batch mixing, condition enrichment). The data guard
  withholds batch mixing's medians and the scores scaled from them (declared one cell's value by the method,
  `cellValue`) under "names and summaries only".
- **Names in refusals are data.** A method's refusal words put field, category, sample, gene-set and gene names in the
  sentence; they are marked where the words are built (`quoteName`): Leiden's taken label, Palantir's root as a
  terminal state, batch mixing's three, condition enrichment's eight (its samples by their category, as the run read
  them), label propagation's, the gene score's set and the cell cycle's genes found. A contract
  (`tests/agent-refusal-marking-contract.test.mjs`) walks every method's every refusal with hostile names in every
  fact its words read (a fact that is a count refuses one; numbers said as digits and Cellucid's own words are
  listed) and in the run's reads.
- **A maker said once.** Condition enrichment reads its own neighbours' graph and their distances, two inputs under one
  option; `requiresSentence` says "Computes neighbors of its own first" once for them.

#### Accepted on real data: He, PBMC and Pancreas

`compute-quality.spec` walks each method of the lane as a person runs it: the family's row opened, the method and its
options chosen in the form (a labeling, a second layout, Split, the categories read as unlabeled, a condition's two
categories), Run, the view colored by what the run wrote (Show when done), and the result read by `compute.result`
with `by` (each column it wrote, by sample). Then the dataset is saved with that state and opened again, and every
column the walk wrote reads back cell by cell as it was shown, and as anndata reads it. Three datasets: He (the
developing human lung: 71,650 cells, 12 samples, each of one sex) for every method; the PBMC 10k file (one capture, no
field) for doublets as one sample (`batch_key: false`); Pancreas for layout quality, purity, propagation and agreement
against a Leiden of its graph, saved as a copy beside the columns its launch defaults name. Chromium saves He into its
folder (the private file system, through the interface a folder of this computer has: a real folder's read-write
permission cannot be granted under automation); Firefox and WebKit save the copy, as a person's Firefox and Safari
offer only the copy. After the save into the folder, the folder is copied out and every file it held is compared with
the datasets checkout's: only the documents a save into a folder rewrites differ (the consolidated metadata, `obs`'s
column order, Cellucid's records in `uns['cellucid']`). It passed three runs in each of the three engines, and runs
in CI's viewer job.

The folder in the private file system (written, opened with Open… › Folder…, the picker answered, saved into, copied
out, removed) is one helper, `tests/browser/helpers/private-folder.mjs`, shared by the in-place spec, this walk and
workflow 3's, with the check that a folder saved into keeps its own files' bytes (`expectOwnFilesKept`).

### Decisions and why

#### The vocabulary: a labeling's explicit none, the families, the reference rows

- `false`, not a second option (`one_sample: true`): one option, one question.
- The explicit none is refused on a labeling whose null already reads none (`automatic: 'none'`): two
  values for one meaning would be two recipes of one result.
- A required labeling has no Automatic: what it reads is the person's word, never a guess (the owner: "a sample
  field or one sample, never pooled silently").
- The `<option>` value of the explicit none is a string no key can be, rather than an index map: the
  select keeps its native behaviour (keyboard, `selectOption`) in every engine.
- **A need and a refusal are told by data (2026-12-06).** A test tells which option a row needs by `neededOption`'s
  `option`, never by its line; a refusal whose words come from elsewhere (an option's refusal from the dataset's, an
  action refused with its message) is checked against that source: the refusal holds the context's reason and the
  option's label, and the notice is the refusal's message.

#### A layout's nearest cells through the space tree; the kept share, torn and crushed

- **A node is bounded by its box, not its cell.** The note had a node's cell (its corner from its first code, its side
  from `SIDE2`). A cell's faces are where `floor((x − least) · scale)` put them, and `scale` is no power of two: a point
  can lie a rounding outside the cell its code names, so a bound from the cell can exceed a point's distance and pass a
  node that holds a nearer point. A box is its points' own least and greatest values; the squared distance to it, by
  the same arithmetic as a point's (`(lo − x)²` summed by axis in the same order), is never more than any of its
  points', because subtraction, squaring and a sum of non-negative terms round monotonely. So a node is passed only
  where none of its points could come before the `k`-th held. A node whose box lies exactly at the `k`-th distance is
  looked into: a point there of a smaller row comes first. The boxes cost `2 · dim` doubles a node slot (36 MB in 2D
  and 54 MB in 3D at Suo), made in two calls after the build (`treeBoxes` over the order's ranges, children before
  parents as the sums are; `treeTopBoxes` for the front).
- **The walk starts from the points about the query in the order.** Before the walk, the `k` points of the order on
  each side are offered (`NEAREST_WINDOW`): near in space by the codes, so the `k`-th distance is close to its last
  value from the start and the walk passes most nodes. The walk is the tree's own stackless one (down or past), in the
  links' order; the window's positions are not measured again. The answer does not depend on either: every candidate
  that could belong is measured, and the list is the `k` least by (distance, row).
- **Points at one place.** A leaf whose box is a point holds copies of one place, in ascending row (equal codes sort by
  the smaller row); once one is refused, every later one would be, and the scan stops. Without it, a dataset with
  thousands of copies of one place would measure every pair among them.
- **Units are runs of the order**, `WALK_POINTS` positions each (the Barnes-Hut walk's cut), so a unit's points and the
  nodes they read lie near each other; the lists are written in the order and put by row in a second call, as the
  space tree's sums are.
- **Every point weighs 1** where a program gives no masses (`treePhases({masses: null})`): the search needs no mass,
  and a buffer of ones would cost a row's bytes and a call.
- **The kept share's two lists are of one size.** `L` is the first `|H|` places of a row's layout list, so a cell
  whose graph row is short is compared with as many layout neighbours (t-SNE's share counted all 15 before; its rows
  hold 3 × perplexity, so no t-SNE result at the default perplexity is moved by it).
- **Crushed's two steps are marked, not sorted.** The cells within two steps of a cell are marked in a scratch of a
  value a cell, with the cell's row plus one: a mark left by another cell is never this one's, so nothing is cleared
  and no row is sorted. Its count is a row's entries times a row's on average (`entries² / n` in the stated work).
- **t-SNE draws nothing.** Its start is the latent's principal components and its layout's nearest are found exactly,
  so its seed is null at every size; the Seed option seeds its own neighbors' search alone, which their recipe
  records. Its recipe loses the seven `kept_*` keys of the approximate search; `kept_neighbors` stays.

#### Doublets: each sample's gene selection and the grouped PCA

- **One group is the earlier bytes, by construction and by witness.** Without `params.groups` there is one problem of
  every cell and every gene, and every index, loop and sum is the earlier one's in the same order. A run of one group given
  explicitly (every cell in group 0, each gene its own place) is the run without groups byte for byte
  (`tests/numerics-pca-groups.test.mjs`, every cut, both ways). The witness of every example of the four programs
  and of PCA's validation cases (Pancreas, the synthetic Cell Ranger file, as read and the other way) against the base
  commit: 157 of 157 runs the same bytes.
- **G groups are G runs.** Each group's scores, loadings, variances and ratios equal a run over that group's cells and
  genes alone to 1e-10 (the sums over cells fold the group's cells in other grains, so the last bits move); ranks,
  signs and the cells left out are the same.
- **Every group laid at the largest group's stride, at the run's block width `l`.** A unit's writes are declared from
  the shape alone (`program.js`), which holds numbers, not a group's sizes; so every group's region is `Gmost × l`
  (`Gmost × k` for the loadings), and a group narrower than `l` runs `l` columns whose last `l − l_g` are dead from
  the start (zero in the start block, `live` 0). A dead column adds no term to any sum (`block.js`: an entry of 0 adds
  nothing), the QR's reflectors of a zero column are the identity, and Rayleigh–Ritz reads only live columns in the
  same order, so a group computes the bits of its own width. At Suo every sample has `l_g = l = 40`.
- **What the traversals write is laid by stream gene, then group** (`mom`, `w`, `Zstream`, gene-major): a unit of a
  traversal owns a run of the stream's genes, and the genes of a run are not one range of a group's own genes in a
  form the shape can name. The dense steps read those through each group's genes (`geneOf`, built by the start) and
  write by group. So the moments are finished by gene runs (`moments`) and their sums by gene group (`variances`); a
  product's answer is zeroed by the traversal's first block (by cells) or the fold's first unit (by genes), not by
  `basis`. One group gives the earlier bytes either way.
- **A group of fewer than two cells with a total** ends the run as one problem of fewer than two cells does (rank 0):
  the method leaves such a sample out before it runs.
- **Pearson residuals are one problem's**: their residuals of no entry are grouped by the scope's distinct totals; no
  method asks for them in groups, and a run of groups refuses them by name.
- **`householderQr` reads its matrix from an offset** (one optional argument, 0 by default): each group's block is
  decomposed where it lies, with no copy.
- **No unit reads an output**: `group-medians`' kept codes are state with the output laid over them (the handed-over
  transport's comparison found a census reading a stale output on another worker).
- **The selection's normalisation reads every gene's total.** scanpy filters genes in fewer than 3 cells first and then
  normalises each cell over the kept genes; the chain scales each cell by its total over every gene (step 1) to its
  sample's median of those, and filters genes by the cells of the sample that hold them after the cells under 3 genes
  are left out. The difference is the counts of genes in fewer than 3 of a sample's cells, a fraction of a count a cell
  (the method's `differsFromReference` says so).
- **A unit's group is a whole number (2026-12-07).** PCA's Krylov program makes a unit's group (`groupOfUnit`, the
  fold's group) with `| 0`, not `Math.floor`: WebKit's compiler keeps `Math.floor`'s result a double, so the offsets
  made from it (`at`, `basisAt`) made every index of `linalg/block.js`'s `subtractRows` and `projectRows` a double. On
  the synthetic workflow's counts `orthogonalise` took 4,703 ms in WebKit against 339 before groups (40 calls, the
  same work), `close` 617 against 98, and PCA 7.5 s against its 2.6 s price; with `| 0`, 335 and 95 ms, PCA 2.76 s.
  Chromium and Firefox were not slowed, and the same kernels on the same offsets alone (JavaScriptCore's shell, a
  page) show no difference: only the program's own values do.

#### Doublets: the scores and the threshold

- **The simulation in PCA space.** A doublet's coordinates are its parents' weighted by
  their totals over the sample's selected genes, `(T_a·p_a + T_b·p_b)/(T_a + T_b)`, in float64 from the float32
  scores, rounded once. Every map from the counts normalised to a total to the components is affine, and an affine
  map keeps a mean whose weights sum to 1; so this is Scrublet's simulation in the counts then projected, under every
  setting of `mean_center` and `normalize_variance` (the test holds it to 1e-12 of the coordinates' scale, totals of
  0 included). `log_transform` and UMI subsampling break it and are not offered.
- **The pairs.** `⌊cells·ratio⌋` ordered pairs of the `cells²` grid, no pair twice, a cell with itself allowed:
  scanpy's `sample_comb`. Drawn by Floyd's algorithm (exactly one draw a pair, a uniform integer of up to 53 bits by
  rejection from `rng.js` draws keyed by seed, sample and step), so a pair set is as likely as any other, then sorted
  by `first·cells + second`, so the pairs (and the order of `doublet_scores_sim`) are one list whatever the drawing
  order. scikit-learn's tracking selection (scanpy's default path) draws with rejection over the grid instead; both
  are uniform over the sets, and neither is numpy's stream, so pairs differ from scanpy's and the comparison is
  against scanpy's seed spread. A sample of more than 94,906,265 cells is refused: its grid's keys pass 2^53, the
  integers a float64 holds (a real limit of the arithmetic, far past any sample).
- **The search.** Exact, per sample, at scanpy's adjusted k, `kAdj = round(k·(1 + m/cells))`
  with `k = round(0.5·√cells)` (both Python's round, half to even), the list being the point itself and its
  `kAdj − 1` nearest others (scanpy's `_get_indices_distances_from_sparse_matrix`, which `n = kAdj` in the score
  counts); a list never holds more than the sample's points (scanpy would raise there; it happens only with a given
  `n_neighbors` over a third of a small sample). `neighbors.c` `exact_rows` (no new kernel): a unit holds 256 query
  points' lists in scratch (`256 × (kAdj − 1)` entries, 0.77 MB at Suo's largest sample) and drops them once their
  simulated neighbours are counted, so no list of a sample is ever held whole (the prototype's 5.09 GB process held the
  approximate search's lists of every point). Ties go to the smaller point.
- **The score** is scanpy's lines in their order (`doubletScore`), bit for bit against numpy. The errors (`se_ld`) are
  not made: scanpy writes neither them nor the z-scores into the AnnData.
- **The threshold** follows scikit-image 0.25.2 step for step, bit for bit (`threshold-minimum.js`): numpy's
  histogram (its `linspace` edges, its index rule and its two corrections), the counts as float32, SciPy's
  `uniform_filter1d` of size 3 reflected (its C keeps a running float64 sum of the incoming less the outgoing value and
  writes the sum over 3 as float32: checked against SciPy 1.16.3 on 4,000 random arrays, where the other readings of
  the C (a running mean, a direct sum of three) differ), repeated until fewer than 3 maxima, at most 10,000 times,
  exactly 2 maxima and not the last smoothing, else no threshold. Values that are not finite are left out (scikit-image
  refuses an array with one).
- **What it answers.** Each cell's score at its scope row (NaN for a cell of no sample or no point), the call and a
  mask (no score, or a sample with no threshold: a missing `predicted_doublet`), each sample's simulated
  scores in its pairs' order (`uns['scrublet']`'s `doublet_scores_sim`), each sample's threshold, and its facts
  (cells, doublets, k, kAdj, components, cells called, doublets called) from which the rates scanpy logs are made.

#### Doublets: the method

- **Never pooled** (the owner's rule). `batch_key` is a required labeling with the explicit none "One sample"
  (`false`); null is refused by the form ("Needs a sample field", Run off), by the action, and by the kernel
  (`needs-samples`). One sample is every cell as one group (a page-made array of zeros), and is the same bytes as a
  sample field of one category (the validation test holds it), under scanpy's record of one sample.
- **A second part made from what the first made.** The grouped PCA and the scores take each sample's cells, genes and
  components as params, and the samples left out as groups of none: known only once `group-medians` and `hvg-select`
  ran, inside the same run. The engine's two-part chain handed a second part only lengths; it now lets a kernel say
  how its second part is made (`chain.js` `second: {inputs, make}`): the params of its steps and the arrays it hands
  them from the page, made of what the method reads of its first part. A price lays the second part out at the most
  it can be (each sample's cells in the scope, read from the sample field's codes by `sizedBy`; every gene a sample
  could select), so it never says less memory than the run holds; the run lays it out at what was made. Any later
  method whose later steps follow what its earlier steps found takes the same part.
- **Every gene in the second part's passes.** A sample's genes are known only once selected, and the pass a run reads
  is cut before it starts; so both passes of the second part read every gene, each cell's own sample's genes picked
  out by `member` (built in the page: every gene by every sample scored). At Suo this reads about a quarter more
  entries than the union of the selections would; the products of the non-member entries cost a membership test
  each (the grouped PCA's price). A pass cut at run time over the union is later work, not taken (it needs the pass's cut and its
  price to follow a selection made inside the run).
- **Leaving a sample out.** A sample with fewer than 2 cells scored (no component), whose doublets cannot be drawn at
  the ratio asked (fewer than 1, or more than its pairs), or whose selection keeps fewer than 2 genes, is left out:
  its cells have no score and no call, it has no record, the summary counts it and the score distribution's table and
  notes name it. scanpy fails on each of these. No sample left: refused (`no-samples`), at the plan where the scope's
  cells already say it, else at the run.
- **A sample keeps its own code in the scores** (as the scores program recommends): the pairs are drawn by the sample's code, so a
  sample's scores do not move when another is left out; the grouped steps number the samples scored only (a group of
  no component cannot be laid out). The validation test holds the scores of a sample bit for bit whether another is
  scored or left out.
- **The calls' mask.** `predicted_doublet` is scanpy's booleans where every cell has a call, and a nullable boolean
  (missing) where a cell has no score or its sample found no threshold. The mask is read into the page
  (`reads`), the calls given (handed to the store as they are): a kernel reads the values only of what it reads, never
  of what it gives, which the page hands as handoffs (the first build read the given mask, failed to store in the page,
  and the examples' helper, which read every given handoff first, did not see it: fixed there for every kernel).
- **The record** is scanpy's: by sample under `batches` with `batched_by`, or one sample's alone; each sample's
  `doublet_scores_sim` (float64), `parameters` (`expected_doublet_rate`, `sim_doublet_ratio`, its own `n_neighbors`,
  `random_state`) and `threshold` where found; no `doublet_parents`. A sample's key is its category, as a
  store can hold it (`portableNames`). `sc.pl.scrublet_score_distribution` draws it, from the copy and after the
  Python apply.
- **Options.** `expected_doublet_rate`, `threshold` (one for every sample, or each sample's own), and behind More
  options `sim_doublet_ratio`, `n_neighbors`, `n_prin_comps`, `mean_center`, `normalize_variance`, the matrix, the
  seed. Not offered: `log_transform` and `synthetic_doublet_umi_subsampling` (the simulation in components is exact only
  without them), `stdev_doublet_rate` (it sets only the scores' errors, which scanpy writes nowhere),
  `knn_dist_metric` (Euclidean), `use_approx_neighbors` (always exact), `get_doublet_neighbor_parents`. The recipe
  records the constants of scanpy's pipeline it runs (3 genes a cell, 3 cells a gene, seurat's cut-offs and bins, the
  profiles' total of 10^6, recorded as `profile_total`, not `target_sum`, which the Compute row reads as the session's
  Expression values target).
- **The diagnostic** "Doublets by sample" (`score-distribution`): the chosen sample's observed and simulated scores
  overlaid on log counts, its threshold drawn (scanpy's plot, a sample at a time; the sample with the most cells called
  first), and a table a sample: cells, scored, simulated, neighbours, threshold, called, and Scrublet's three rates
  (detected = called / scored; detectable = simulated above the threshold / simulated; their ratio, the overall rate).
  `compute.result` answers that table; the notes name the samples left out and those that found no threshold. A
  sample field gone since the run lists the record's samples without counts.

#### Condition enrichment's programs

- **No membership matrix.** The design had the membership as a sparse matrix and its transpose. The graph the
  neighbourhoods are read from is symmetric (the reader's check, `graph-input.js`) and holds no diagonal, so cell `j`
  is in neighbourhood `h` exactly where `j` is its index or `j`'s own row names the index: `nhood-counts` reads a
  neighbourhood from its index's row, `nhood-spread` a cell's neighbourhoods from its own row and the index cells'
  numbers (`nhoodOf`). At Suo that is about 2.2 M memberships not stored; a test counts them both ways and finds the
  same numbers.
- **The membership graph is the connectivities' pattern** (pertpy's `knn_graph = obsp['connectivities']`, set to
  1); the kth distance is from the neighbors result's distances (pertpy's), so the method needs both: Suo stores no
  distances, so the method makes neighbours first (C9).
- **`⌊prop · placed⌋` cells drawn.** miloR's count, measured: with R's own draws (`set.seed(s); sample(n, ⌊prop ·
  n⌋)`) `⌊⌋` reproduces every index cell at two seeds, while `round` (511.8 → 512) gains at one seed a cell miloR
  lacks. `Math.floor` of the float64 product is R's truncation of the same product; pertpy rounds, and the method's
  reference is miloR. The count is over the placed cells (a cell with a latent value that is not a number is never
  drawn and never an index). (A ceiling, the design's first answer, can step past a product that is a whole number in
  floating point: `⌈0.1 · 30⌉` is 4.)
- **The sample is the smallest draws, by cell.** A draw belongs to its cell, so the sample is one sample on any gang;
  the `m` smallest are found by two histograms of 16 bits and one scan (one unit, three scans of the cells, no sort
  and nothing made).
- **The refinement is miloR's, read as a black box.** miloR is GPL-3 and its source is not read: miloR 2.8.1 was run
  on He's subset (5,118 cells, scvi, 24 columns), writing its graph, index cells and neighbourhoods at seeds 1–5, R's
  `sample()` under the same seeds and BiocNeighbors' exact 30 nearest, and rules were tested against them. Its graph
  is the union of each cell's exact 30 nearest others in the `d` columns (edge for edge; the product's neighbors at
  `n_neighbors = 31`); a neighbourhood is its index and the index's row of that graph (418 of 418, 408 of 408 at seeds
  1 and 2). Of the refinements tried on R's own draws (seed 1, miloR 418 index cells of 63.79 cells on average), only
  one gives miloR's index cells exactly:

  | Median over / nearest among | Index cells | Shared with miloR's | Mean size |
  | --- | --- | --- | --- |
  | itself and its graph row / the same (the first build's) | 477 | 344 | 54.47 |
  | its graph row / the same (pertpy's) | 326 | 162 | 78.20 |
  | its 30 nearest / the same | 325 | 182 | 78.66 |
  | itself and its 30 nearest / the same | 448 | 374 | 59.18 |
  | itself and its 30 nearest / every cell | 444 | 374 | 59.04 |
  | **its 30 nearest / every cell** | **418** | **418** | **63.79** |

  With every cell drawn (`prop = 1`, the draw's order irrelevant) miloR makes 2,594 index cells; this rule, with the
  nearest sought within two steps, makes the same 2,594 (the first build's rule made 3,737, 2,582 shared).
- **Why the first build's neighbourhoods were smaller.** It took the median over the drawn cell and its symmetric row,
  and the nearest within that row. The symmetric row holds the cells that list the drawn cell as well as those it
  lists, so at a region's edge it reaches into the sparse side: the median moves less toward the dense middle, and
  the nearest is sought among fewer cells. Fewer drawn cells collapse onto one index, the indices sit in sparser
  places whose rows are shorter: smaller neighbourhoods (Suo's tenth 69 cells against miloR's 80; He 55.8 against
  64.6), each covering fewer cells, so two samplings shared fewer of them and agreed less. The test was never the
  cause: on the same neighbourhoods its numbers are miloR's.
- **The nearest cell within two steps of the lists, not among every cell.** miloR searches every cell; for each of
  Suo's 56,194 draws that is a brute pass of 7.6·10¹¹ multiply-adds in all (the program's whole refinement is
  1.3·10⁹), and the product has no other exact search in the latent's columns (its search of many columns is
  NN-descent). Two steps are the cells the lists can reach, about 931 distances a draw, and found miloR's cell on all
  but one of about 97,000 draws measured (He, Suo's tenth and Suo, exact 30 nearest by a k-d tree): among the drawn
  cell and its 30 nearest 97.6–98.4%, a greedy walk down the lists 99.1–99.6%, two steps 100%, 100% and 99.998%.
- **The median is numpy's, in float64**, selected in place in a scratch of the longest row the graph of distances can
  hold (`min(n, entries)`: the shape cannot know the longest row). The cell itself is never in its median; a duplicate
  of it (another cell at distance 0) is. pertpy takes the median of float32 values in float32.
- **The draws stay Cellucid's own**: a sampling is another sample of the same kind as miloR's, and only with every
  cell drawn are the index cells the same set.
- **The test is edgeR's quasi-likelihood test, as Milo fits it** (below); its refusals are the linear models' codes,
  worded by the method. A `census` call first answers what the fit would be made of, so the plan refuses fewer than 3
  neighbourhoods and a side of fewer than 2 samples kept by code before any fit.
- **A side** is the samples whose design holds a value other than 0 in the tested coefficient's column (the test
  condition) and those holding 0: the method's designs are two conditions with covariates.
- **The spatial FDR's edge.** pertpy divides by the cumulative weight; where the first p's all weigh 0 (a kth distance
  of 0) that is a division by 0 (an infinite or NaN adjustment numpy carries through its running minimum). Here a
  prefix of weight 0 adjusts to 1, and the running minimum is taken over numbers only.
- **Counts as state under the outputs.** A count is added to where it lies; a unit never reads an output, so the
  counts are state that the outputs lie over (`over`).
- **The neighbours: k = 30 other cells.** miloR's `buildGraph(k = 30)` gives a mean degree of 42.52 on the planted
  dataset; Cellucid's neighbours with scanpy's `n_neighbors = 31` (the cell itself one of them) give 42.52, with 30
  give 41.12. So "Milo's own neighbours at 30" is `n_neighbors = 31` as scanpy counts (the tests use 31).
- **miloR's recovery of the planted design is generated (2026-12-06).** `tests/numerics-abundance.test.mjs` holds
  the programs to at least miloR's least recovery (AUC, precision, recall over five refined samplings) of its planted
  design. That bar was numbers from a run by hand; it is now made by `scripts/generate-milo-reference.R`
  (`planted_programs` in `tests/fixtures/compute/milo-reference/reference.json`): the design is drawn by Cellucid's
  own stream in `tests/helpers/planted-enrichment.mjs` (the test and the generator import the one function), written
  for the run by node into a scratch folder, and run through the generator's `miloRun` (miloR 2.8.1's documented
  workflow, k = 30, seeds 1 to 5). The test takes the minimum of the five, unrounded.

#### edgeR's quasi-likelihood test

- **Built because Milo is fitted so** (the owner's choice). On a real design (a tenth of Suo, 25 samples by
  gestational age) limma-trend on the same neighbourhoods agreed with miloR's calls at a Jaccard of 0.46, where miloR
  agrees with itself across samplings at 0.81–0.84; the gap was the test, on libraries of 174 to 33,960 cells (voom
  did not close it). Condition enrichment now tests as Milo does; differential expression across samples offers
  this test beside limma-trend (why, in {doc}`../37_decisions_analysis`).
- **edgeR 3's quasi-likelihood, as Milo calls it.** edgeR 4's default `glmQLFit` is its new form (adjusted
  deviances, an NB dispersion of the top genes). miloR 2.8.1's `testNhoods` asks `glmQLFit` for its edgeR 3 form,
  with `robust = TRUE`, after `estimateDisp(dge, design)` (seen by tracing the edgeR calls it makes, nothing of
  either package's source read). Matching Milo means edgeR 3's pipeline; the trended dispersion is the one it fits at.
- **Built from the papers and the documentation, every gap closed by measuring edgeR as a black box.** The papers
  (McCarthy, Chen & Smyth 2012; Lund et al. 2012; Lun, Chen & Smyth 2016; Phipson et al. 2016) and the help pages
  state the steps. Where they leave a detail open, it was measured against edgeR 4.10.7 / limma 3.68.5 / locfit
  1.5-9.12 and is stated where it is built:
  - edgeR's deviance adds 1e-8 to a count and its mean (`2·1e-8·ln(1e-8/μ)` more than the exact deviance of a 0);
  - the Cox–Reid pivot of a singular `XᵀWX` (a fitted group of zeros) is 1e-20; a pivot that is a rounding residue
    (≤ 1e-10 of its diagonal) is taken as that;
  - `estimateDisp` keeps (and smooths over) the average log-CPM at the common dispersion, not at 0.05;
  - a row left out of the trend (sum under 5) takes the trend of the kept row of least average log-CPM;
  - locfit's tree halves a cell while `width > 0.8·min(h)` at its ends, `h` the ⌊n·span⌋-th neighbour distance, and
    interpolates a local-constant fit by straight lines;
  - `maximizeInterpolant` is the FMM spline's stationary points beside the largest value;
  - the Poisson bound applies where `s²_post·(1 + φ·min μ) < 1`;
  - `df.total = min(d₀ᵢ + dᵢ, Σ residual df)`;
  - the robust prior df: the moment estimate's d₀ where it is larger (and the moment estimate whole where that is
    infinite); the outliers' π capped at 1, the running-mean step only where d₀ is finite, `π·n·d` where infinite;
    the left-out values' prior read on the log scale between the others.
- **A row's fitted zeros are left out of its dispersion's likelihood** (2026-12-22), as edgeR leaves them out: tracing
  the likelihoods `estimateDisp` asks for shows the rows in groups by the samples that a fit at dispersion 0.05 puts at
  0 (count and mean under 1e-4), each group on its other samples and the columns of the design independent there, the
  groups with no residual degree of freedom not asked for, and each dispersion's fits started from the last one's
  (every one of 36 groups on pairs of small counts). A sample fitted at 0 makes `XᵀWX` singular, and the Cox–Reid term
  then follows where the fit stopped. A one-way layout is the same with and without them (a constant in each
  likelihood); pairs and covariates are not. Before, on 10 donors' samples of small counts with a covariate, p was up
  to 0.31 off edgeR's and changed by up to 0.30 with the samples' order.
- **Levenberg's stopping rule is edgeR's.** edgeR stops once a step's product with the score it was solved from is under
  1e-6 (measured on its iteration counts: 2,854 of 2,916 fits stop at that step, 12 of the others a step before or
  after, and 50 at a dispersion of 102.4, where edgeR's fit gives up). The fall of the deviance under 1e-6, the rule
  before, stops at another step in 684.
- **locfit's nearest rows are `⌊n·span + 1e-12⌋`** (2026-12-22): at 400 rows the span is 0.65 less a rounding, the product
  just under 260, and locfit takes 260.
- **The test's bars for a design fitted by Levenberg's damping are twice the measured differences** (below): F 3e-6
  absolute, dispersions 1.5e-7 relative, p 1.5e-4 absolute. A wide bar hid the fitted zeros left in: F's was 0.02, the
  dispersions' one in a hundred.
- **The design's last columns are what is tested**, one (Milo's condition) or several (any difference of several groups):
  the reduced design is without them, F their deviance difference a column on that many degrees of freedom, and a fit's
  coefficients are read from what it leaves in its scratch (`nbCoefficient`), so no fit is made twice for them.
- **One implementation.** The moment estimate the robust one starts from is `limma.js`'s `fitFDist` (exported as
  `fitFDistAlone`); TMM is `edger.js`'s; the prior count scaled by library is one function (`scaledPriorCountsInto`)
  for log-CPM and the quasi-likelihood; the median of a region is `order-stats.js` `medianInPlace` (given an offset);
  the F distribution's tails, density and quantile and the log-gamma ratio are `special.js`'s.
- **Parallel where the work is.** 21 fits a row (profiles) and three a row (fits) are 97% of the single-thread time;
  they run a block of 512 rows a unit over a shared state; the moderation, the trend and the FDR are one unit each.

#### The quality checks and the label tools: the methods

- **Layout quality's own neighbours** (`layout_quality_neighbors`, at `n_neighbors`), made first and reused while they
  fit, as t-SNE's are: Suo and Pancreas store no distances, and neighbours of another size are another result. A graph
  named outright is read by its distances; one of weights alone is refused (`no-distances`).
- **Both lists exact**: the layout's nearest by the space tree (`layout-neighbors`), the latent's as the row's shortest
  distances, ties to the smaller cell. Every count is a whole number and every value a cell's own: one result on any
  gang, either transport, every engine.
- **No groups option.** An input the chain does not read is refused by the method contract; the share by any field is
  `compute.result {by}`'s table.
- **A second layout is a generic option, not this method's.** Any method may declare an optional second input of a
  kind with an explicit none: `option-schema.js` takes `explicitNone` on an embedding as on a labeling
  (`EXPLICIT_NONE_KINDS`) and an embedding's `automatic: {otherDimensionOf}`; `define-method.js` gives the embedding
  kind its `none` and refuses an explicit none on an input of a kind a run always reads, and an Automatic of another
  option's other dimension that names no embedding input declared before it; the plan (`resolve.js`) reads none for
  `false` and the other dimension for that Automatic; the kernel is told each embedding by its input's role
  (`shape.embeddings`, which replaced `shape.embedding`: one embedding a kind could not tell two apart). The action
  parameter takes `false` beside a key and null, and a replay maps the key and leaves `false`. The parameter grid
  walks each such option at a key, at Automatic and at none, and from a base where it is named, so an output written
  only with two options (the second layout's torn, with Split) is held too.
- **One search of the latent, two of the layouts.** The latent's nearest are each row of the one graph; each layout has
  its own exact search and kept share, so each layout's columns are, byte for byte, what a run of it alone writes. The
  graph is filled once a layout, as t-SNE and the diffusion map fill a graph twice (no step reads another step's
  input).
- **The difference on the page.** Both shares are read into the page (`reads`) and the difference made there, a cell
  at a time: one float32 subtraction is no program's work. A layout alone reads its share into the page too, so one
  path makes the first column whether or not a second is read.
- **The other dimension by the key's token, not the display name.** `representation-names.js` drops the token for a
  menu's words; the plan needs a key it can read, so `candidates.js` (`otherDimensionEmbedding`) compares keys.
- **Label purity has no package function.** Its lines compute the same with NumPy's `bincount` (sequential sums in the
  stored order): the same bits.
- **Label propagation stops as scikit-learn stops**: at the first step whose summed change is under `tol` 1e-3, at
  most 30 steps, both recipe constants (`max_iter`, `tol`); the stop's sum is in one order whatever the gang, so one
  result. A `categories` input is read by the chain, so the cells read as no label are an input of the spreading, not
  a list of codes.
- **The price is of the most steps, said "up to".** A run that stops at 9 of 30 would otherwise teach a rate three
  times too small and price the next run of 30 at a third of its time. Palantir's refinements are the same case:
  `palantir-order`'s `update`, `step` and `correlate` are of the most, and a run is measured at the refinements it made
  ({doc}`11_run_queue_and_price` has the rule, and a repeat priced at the work done).
- **Each labeling is told to the kernel by its input's role** (`shape.labelings`, `{[role]: {key, categories} |
  null}`), as each embedding is in `shape.embeddings`: `groups`, `labels`, `samples`, `batches`, `reference`. `null`
  is a labeling read as none (every cell together), and `categories` is `null` for a labeling a step of the same run
  makes: the run plans its reader again at its turn, and the plan's signature (`planSignature`) holds every labeling,
  so a forecast step whose labeling's categories changed is not taken by the plan made at its turn. The plan held one
  labeling (`shape.labeling`), written by each labeling input in turn, so a method that reads two (label agreement's
  labeling and reference; batch mixing's batches and cell types; condition enrichment's samples and the fields it adjusts for) was told
  only the last. Labeling agreement now lays its table out over every category of each labeling (a category no cell of
  the scope holds is a row or column of zeros and matches nothing; the Pancreas validation against scikit-learn and
  scipy holds bit for bit); its `sizedBy`, its priced sizing and its measured series (`codes`) are gone, and its chain
  opens with no read. Batch mixing and condition enrichment keep their `sizedBy`: they read the categories present
  among the scope's cells and the samples' design, which no category count says.
- **A result made again from its recipe is planned once** (`recipePlans`), with every labeling it reads at hand: one
  that nothing shows any more is computed before, in a run of its own, and read as its result keeps it
  ({ref}`compute-record-remade-from-replaced`), and so is a `sizedBy` input. A labeling made in the reader's own run
  has no categories when the reader is planned: PAGA and the dendrogram threw on one, label purity and propagation
  refused as "no labels", and QC flags computed every cell together where its recipe said per sample. `abstractionsMade`, `labelingRead` and `planModality` take a method's first labeling input as
  the one its graph of groups, its sizes and its modality follow.

#### Batch mixing and condition enrichment: the methods

- **LISI's arithmetic is scib's** (`scib/metrics/lisi.py`, MIT, read): weights `exp(−β d)` on the plain distances, β by
  harmony's search (from 1, doubled or halved, bisected to 1e-5 of `log(perplexity)` or 51 evaluations), −1 where all
  the weight is on one neighbour. harmonypy's `compute_lisi` (GPL) is run only, as the reference.
- **Each cell's index is of its nearest cells in the latent space** (harmony's), not scib's graph LISI (each cell's 90
  nearest by shortest paths over a graph of 15 neighbours): the two differ cell by cell by construction. The lines say
  scib's `ilisi_graph`/`clisi_graph` with that difference written beside them; the method's reference row is scib.
- **Sized by its two labelings' codes** (`kernel.sizedBy`, roles `batch` and `labels`): the program's scratch holds a
  mass a category, and the scaled indices divide by the categories present, both values of the codes; each labeling is
  told by its role (`shape.labelings`, `batches` and `labels`). A field of fewer than two
  categories among the cells is refused (`one-batch`, `one-label`), and so is the cell types being the batch field
  (`same-field`).
- **The condition is one option of kind `comparison`** (`{field, reference, test}`), required: the field and the two
  compared, each named by what it is ({ref}`compute-record-trajectory-page`). It was a list of two whose first was the
  reference; the form's picker hands a list on in the field's order, so every sign could be the other way round from
  what was asked. The column's legend says at its two ends what each is more of (an output's `ends`).
- **The design is of samples** (superseded in part on 2026-12-22: of a sample's cells of one condition, the next
  bullets), read of the cells' codes on the page before the chain (`kernel.sizedBy`, roles
  `condition`, `samples`, `covariate`): each sample's condition and covariate, R's `model.matrix(~ covariate +
  condition)` over the samples of the two conditions, a row of NaN for every other sample, which the test leaves out
  (pertpy's design subset). `nhood-counts` counts each cell in its sample's column, as Milo counts. A sample of two
  conditions (superseded on 2026-12-22: it is two units, below), of two covariate values or of none, and a covariate
  that decides the condition (the design's rank by
  limma's rule, `limma.js` `designRank`: R's `qr`, LINPACK's `dqrdc2`, tolerance 1e-7, as `lmFit` and edgeR's fit take
  it), are refused before anything is made for the run.
- **The unit is a sample and a condition** (2026-12-22): `d1 · Liver`, as Composition names it, and as miloR's vignettes
  paste the fields into one id. A donor who gave both organs is two units, where the run used to be refused; where each
  sample has one condition the units are the samples and every number is what it was. Only samples with cells of the two
  conditions have a unit. The covariate has one value a unit, not a sample, so a batch may differ between a donor's two
  organs.
- **Pairs are fixed blocks** (2026-12-22): with `paired`, `~ sample + [covariate +] condition` over the samples with a
  unit of each condition, the design Cellucid's paired pseudobulk test fits. A sample of one condition is left out and
  counted, as Differential expression and Composition leave it out. miloR takes such samples into the fit, where on
  planted donors they moved its log fold changes by at most 0.08. Fewer than 2 pairs leave no residual degree of
  freedom (miloR stops there too), so they are refused before the run. Not taken: miloR's mixed model, `~ condition +
  (1|donor)`, which its documentation offers for repeated measures and which needs another solver.
- **Pairing is off by default** (2026-12-22, owner): one rule with Differential expression and Composition. Where samples
  have cells of both conditions the result's note says how many, that they counted as two samples each, and names Pair
  samples.
- **A column that says nothing is left out, as R's `lm` leaves it out** (2026-12-22): before the run, a covariate's value
  that the samples account for in a paired design; in the run, once a unit with no cell in any neighbourhood is left
  out, a donor's or a covariate value's column whose every unit went with it. One rule tells both (`designRank`). The
  run was refused there with a reason that was not the true one.
- **One module makes the design of every test of samples** (2026-12-22): `numerics/linear-models/design.js`, for
  Differential expression across samples and for this test. The test takes a list of fields to adjust for
  (`covariates`; it took one, `covariate`), under the name Differential expression gives it, **Adjust for**. Where they decide the condition together
  the refusal names those to take out (`termsToTakeOut`: each is taken in its turn, and one that would decide it is
  named). The numbers of one covariate are what they were (the miloR fixture, unchanged).
- **One rule says what a test of samples is adjusted for** (2026-12-23): `analysis/stats/sample-design.js` `sampleDesign`,
  which Differential expression and Composition ask, makes this test's design too (the test is its group A, the reference
  its group B), with its sentences (`sample-design-words.js`). A field that says nothing more and a sample with no value
  of one are left out and said: in the summary (`adjusted_for`, `fields_left_out`, `samples_without_value`), the notes and
  the step's sentence, which claims only what is in the model. Both refused the run before, so the same study with one
  missing age ran in Differential expression and stopped here. The recipe keeps the fields as asked, since it says what
  to run on another dataset, where a field may say something. The code beside the result drops the samples with no value
  (`complete.cases`) and names only the fields in the model: R's fits refuse a design that is not of full rank.
- **A number is adjusted for as a number** (2026-12-23): nothing in the method forbids it (edgeR's fit takes any column of
  `model.matrix`), and the miloR reference holds a design with an age and a donor who has none
  (`~ batch + age + condition`: p and spatial FDR within 4.3e-7). A list of labelings whose option says `numbers` takes a
  numeric field (`resolve.js` `fieldListed`; only for a kernel sized by it, which reads its values). Its values are read
  as the page holds them, in float32 where they are not whole, so a result does not depend on whether its cells were
  open or read from the file (`asPageHolds`). The column is the number less its mean, which the intercept takes up.
- **Several samples of one donor are said** (2026-12-22): the check and the sentence of every test of samples
  (`analysis/stats/replicate-checks.js`, `replicate-words.js`), on the form's line before Run and among the run's notes,
  where a correction says that its batches match another field (`resolve.js` `fieldsCaution`, `samples-of-donors.js`; an
  input says `testedBetween`).
- **One rank rule for a design** (2026-12-09): `designRank` serves limma's fit, edgeR's residual degrees of freedom and
  this check. There were three: limma's Householder at 1e-7, a copy of it in `nb-glm.js`, and a modified Gram–Schmidt at
  1e-9 here, which could call full rank a design limma then aliases (a column off by 1e-8).
- **A kernel declares the medians its summary takes, and the run takes them on a worker** (2026-12-10): a median over
  every cell is a selection the size of the dataset, and from 1.5 million cells two of them outlast a frame. Declared, the
  summary stays synchronous, and a test that runs a kernel in one thread computes the same medians with `medianInPlace`.
  Not chosen: an asynchronous summary (every summary would follow), and selecting the finite values on the page with
  only the median on the worker (40 % of the cost stayed on the page).
- **The sample field is required** (doublets' form): a test across cells is never made silently. No samples is the
  explicit none.
- **Two required options broke three generic assumptions**, fixed at their cause: the parameter grid gains a base with
  every required option named (one-at-a-time moves never name both), a probe of its own for each labeling (two
  labelings of one probe name one field) and for required categories; the methods contract sizes a field only where
  its option names one, places named categories as the plan does, and reads a maker's run once for every input it
  makes (`resolve.js` plans a maker once); its `otherValue` stays inside a share's bounds; an input the kernel is
  sized by counts as read.

#### Where the methods' lines run

- **One reference environment** (2026-12-10). `compute-references` pins umap-learn 0.5.12 and pynndescent 0.6.0, the
  versions scanpy 1.11.5 reads: pynndescent 0.7 (which umap-learn 0.6 requires) answers its neighbours as a `csr_array`,
  on which scanpy's own neighbours above 8,192 points call `getnnz`, and leaves an index's `n_search_trees` unset until a
  query, from which scanpy's `Ingest` builds its search forest. Every generator runs there, and each `--check` passes.
  The lines' runner still offers each chain to `datasets` first, which holds the same two versions.
- **scib in `palantir-ref`.** scib 1.1.7 is MIT, but requires igraph and leidenalg (GPL). Its wheel ships the graph
  LISI's C++ helper (`knn_graph.o`) built for Linux x86-64 only, which macOS cannot execute (`OSError: Exec format
  error`, raised past scib's `except RuntimeError`); the bootstrap compiles it from the wheel's own `knn_graph.cpp`
  with the command scib's README gives.

#### First class: the golden history, the first-class rows, the agents and the tool list

- **The tool ceiling is what the list measures with every tool merged**, raised on purpose in the change that adds the
  tools (below), as every wave before.
- **The strict-tool share counts only tools non-strict for the null rule.** Every Compute method's tool is non-strict
  by design (it takes options it does not list); of 223 tools, 20 are loose for that reason and 7 for the null rule,
  under the bar of 22.

#### Accepted on real data: He, PBMC and Pancreas

- **He, not Suo.** Suo's runs (doublets about 3.6 minutes in Chromium, the scale rows, workflow 3 with the cut) are
  the scale spec's and workflow 3's; the acceptance needs a dataset with samples and a condition one value a sample,
  which He has at an eighth of Suo's size, so the walk runs in each engine in minutes, three times for stability.
- **The bars are properties the method's definition states**, never numbers chosen for the walk: a share in [0, 1];
  the difference of two layouts' qualities their float32 difference rounded once; an inverse Simpson index between 1
  and the categories of its field; no cell propagated to a category whose cells were all read as unlabeled, and every
  labelled cell keeping its label; the cells that agree, are called doublets, or are significant, as the summary
  counts them; a sample's doublet rate the mean of its calls; each `by` table's groups the field's cells. The numbers
  against their references are the validation tests', the same bytes in every engine the determinism specs'.
- **Read back as shown.** The page shows a number in float32 (`getObsFieldData`); a column the file holds in float64
  (`doublet_score`, as scanpy writes it) is compared as the file's value rounded to float32, and a `by` table's mean
  (read from the result's own values) within float32's half unit and the additions' rounding.
- **What a walk waits for.** A categories option's list opens with its search emptied and the cursor in it, in the
  popover's `toggle` event, which every browser fires as a task after the list shows: text typed before that task is
  erased (shown in the three engines by typing in the same task as the opening click). The walk types once the search
  has the cursor, as a person does; the picker's late reset is older, on the known-regressions list.

### Measurements that justify it

#### A layout's nearest cells through the space tree; the kept share, torn and crushed

At Suo (561,947 cells, `X_umap_2d` and `X_umap_3d`), on a gang of 8 Node threads running the engine's own members,
three runs each, the median (one-minute load 7.6 to 15.7 over the runs; the machine shared):

| Layout | k | Shared memory | Handed over | Arena (shared) |
| --- | --- | --- | --- | --- |
| 2D | 14 | 0.29 s | 0.30 s | 182 MB |
| 2D | 15 | 0.20 s | 0.28 s | 187 MB |
| 2D | 42 | 0.69 s | 1.05 s | 308 MB |
| 3D | 14 | 0.41 s | 0.86 s | 216 MB |
| 3D | 15 | 0.41 s | 0.82 s | 220 MB |
| 3D | 42 | 1.03 s | 1.38 s | 342 MB |

The tree, its boxes, the walks and the lists by row are all in these times. The prototype of the same search measured before the build (a stack,
children nearest first, allocation in its loop) took 0.63 s in 2D and 1.26 s in 3D at k = 15. Handed over, each member
holds the whole arena (8 × 187 MB in 2D at 15; 2.7 GB in 3D at 42, under the 5 GiB bar for handed-over buffers).

Exactness at Suo: on 2,000 rows drawn at random, every list at k = 14, 15 and 42 in 2D and in 3D is the list a search
of every pair gives, ties to the smaller row: 2,000 of 2,000 each.

One thread, each call timed (load 6.1 to 6.9): the walk took 113 and 160 ns a neighbour in 2D (k 15, 42), 218 and 242
in 3D; the boxes 14 to 23 ns a row; the answer 5 to 8 ns a neighbour. The prior rates are their means; handed-over
ones half as much again, as the gangs took there. The kept share's count with Split at Suo (14 neighbours a row, lists
of 42) took 2.0 s on one thread against 0.17 s without (14 against 9.7 ns a count of its stated work).

t-SNE's other bytes: every kernel example of `tsne` and `draw-graph`, every example of `space-tree` and
`forceatlas2`, and planted t-SNE runs of 2,000 and 12,000 cells through their own neighbors give the same bytes and
summaries before and after; so does the kept share (the approximate search had found these layouts' nearest exactly
too, as the measurement before the build found at Suo, 0.0238).

#### Doublets: each sample's gene selection and the grouped PCA

Suo by `sample_ID` (561,947 cells, 5,103 genes of counts stored by genes, 25 samples of 321 to 62,569 cells), its
counts read into memory from cellucid-datasets' folder, the programs on a gang of eight V8 threads (Node 26) on shared
memory, the stream by genes in blocks of the app's size; alone (`HEAVY_ALONE=1`), three runs, the one-minute load 6.4
to 8.4:

| Step | Median | Before (the same chain on wave 2's programs, load 7.0–8.5) |
| --- | --- | --- |
| 1. Totals over every gene (`matrix-totals`) | 0.12 s | 0.13 s |
| 2. Each sample's median and scored cells (`group-medians`) | 0.012 s | (none: 0.17 s in plain JavaScript) |
| 3. Each (gene, sample)'s moments, to its sample's median (`hvg-pass`) | 0.13 s | 0.14 s (one target) |
| 4. Each sample's selection (`hvg-select`, `each`) | 0.013 s | 0.014 s (the batched rule) |
| 5. Each cell's total over its sample's genes (`matrix-totals`, groups) | 0.09 s | 0.02 s (over 415 genes) |
| 6. The grouped PCA, 30 components, z-scored norm values, streamed | 7.67 s | 3.32 s (one PCA of the 415 genes of the batched rule) |
| … held resident | 7.15 s | 2.73 s |

The selection finds 193 to 473 genes a sample, 1,625 genes in the union (35.2 M of its entries; 8.9 M of them, 25.4 %,
of a cell's own sample's genes, where the price's share by cells and genes says 24.8 %). Every sample takes 30
components (`l = 40`); the PCA's rank is 30 and the resident run gives the streamed run's bytes. The measurement before the build had estimated
13–15 s for one grouped pass from 25 separate runs (13.0 s summed, each reading only its sample's cells), plus a read
a traversal; the grouped pass takes 7.7 s with every traversal of the union stream.

The grouped PCA held an arena of 491 MB streamed and 743 MB resident, and 27 MB of scratch: the memory bar of 3 GiB on shared
memory holds with room.

Where the time goes (third run, streamed): the products' traversals 5.6 s (`cells` 2.03 s, `genes` 3.55 s, eleven
each), orthogonalisation 0.66 s, the 25 Rayleigh–Ritz steps 0.56 s, the rest under 0.2 s each. The products' readers
test every entry of the union stream against its cell's sample (`member`): an entry of a gene the sample does not read
costs about what 12 of the block's columns cost (`NON_MEMBER_COLUMNS`), read off these runs (by cells' reader about 32
ns a worker, by genes' about 43 ns, against 1.8 and 4.1 ns a column). With it the program's stated work at the stated
rates comes to 7.6 s against 7.6 s measured; without it, the products were priced at half their time.

New phases' rates, measured on two V8 threads under a load of 17–19 (`out/small-rates.jsonl`): `group-medians` keep 9
ns a cell, census 6, medians 13; `matrix-totals`' `rowGroups` 10; `pca-krylov`'s `census` 3 a cell and `variances`
26 a gene. The first run in the page replaces them.

#### Doublets: the scores and the threshold

Suo by `sample_ID` (25 samples of 321 to 62,569 scored cells, 30 components each, from the grouped chain above), the
program run from the page (`kernel-run.js` `runKernel`) in Chromium, the device at the machine's 10 cores (8 workers),
alone (`HEAVY_ALONE=1 HEAVY_LOAD=8`):

| Run | Shared memory | Handed over |
| --- | --- | --- |
| The largest sample alone (62,569 cells, 187,707 points, `kAdj` 375) | 32.5 s median of 34.5, 32.5, 32.5 (load 7–12.5) | 36.9 s (load 7.6–14.2) |
| Every sample (1,685,841 points, 5.84·10¹² distance terms) | **187.6 s** median of 187.6, 189.3, 180.8 (load 4–17.5) | 300.1 s (load 5.9–16.9) |
| Counted (the chain's plan, what the memory model holds it to) | 164 MB / 186 MB | 1.03 GB / 1.21 GB |
| Price before the run (the rates then stated) | 38.4 s / 211.7 s | 38.4 s / 211.7 s |

The search is 99.6% of the time; every other phase together under 0.3 s. Against the prototype's approximate search (218 s on 8
workers, a 5.09 GB process) the exact one is faster at Suo and counts 186 MB: a unit holds its 256 queries' lists
only. The rates now stated are those runs': the search 0.26 ns a distance term on shared memory, 0.41 handed over.
In Node (8 threads, shared, load 8–53): the largest sample 44.5 s, every sample 246 s, the process at 524 MB; handed
over on 4 threads, the largest 77.8 s, 692 MB. 181 cells are called over the 25 samples (0 to 41 a sample), every
sample finds a threshold (0.23 to 0.68).

PBMC 10k (one sample, 11,769 cells), the program on scanpy's own PCA coordinates (seed 0's pipeline up to its
manifold) for seeds 0–9, against scanpy 1.11.5's `pp.scrublet` seed 0, beside scanpy's seeds 1–9 against its seed 0:

| | scanpy's spread | Cellucid |
| --- | --- | --- |
| Spearman of the scores | 0.9785–0.9837 | 0.9768–0.9838 |
| Calls agreeing | 0.9972–0.9983 | 0.9971–0.9986 |
| Jaccard of the calls | 0.9458–0.9671 | 0.9443–0.9734 |
| Cells called | 582–600 | 582–599 |
| Threshold | 0.1856–0.1944 | 0.1877–0.1949 |

The same bytes on 1 and 8 threads on shared memory and 3 and 8 handed over.

#### Doublets: the method

- Its rules (`tests/compute-validation-scrublet.test.mjs`, planted cells): left out for each reason, unscored, named;
  one sample = a field of one category, the same bytes; a sample's scores bit for bit whether another is left out;
  the refusals in the method's words.
- Against scanpy on the synthetic Cell Ranger file of the fixtures (3,000 cells, six types), seeds 0–9 of each
  (`tests/fixtures/compute/scrublet-method-reference.json`): see the report's table; the test holds seed 0's
  Spearman, agreement and Jaccard against scanpy's seed 0 no lower than scanpy's own spread's least less its width,
  each sample's threshold within scanpy's seeds' range widened by its width, and the planted doublets' median recovery
  over 5 seeds no lower than scanpy's least seed.
- PBMC 10k (a measurement, too large for a contract test): see the report.

- PBMC 10k through the method on the page's engine in Node (8 worker threads, shared memory), seeds 0–9 against
  scanpy's spread (seeds 1–9 against seed 0): one sample Spearman 0.9768–0.9839 (scanpy 0.9785–0.9838), calls
  agreeing 0.9971–0.9986 (0.9972–0.9983), Jaccard 0.9443–0.9734 (0.9459–0.9671), called 582–599 (582–599), threshold
  0.1877–0.1949 (0.1856–0.1944); three samples Spearman 0.9557–0.9649 (0.9590–0.9656), Jaccard 0.8464–0.9186
  (0.8502–0.9165), each sample's threshold within scanpy's range give or take 0.007; 400 doublets planted: called
  0.5900–0.6075 of them (scanpy 0.5875–0.6100), their mean score percentile 0.8641–0.8685 (0.8638–0.8674). A run
  4.2–5.9 s (load 16–30).
- The synthetic file (the contract test's), seeds 0–9: one sample Spearman 0.9049–0.9343 (scanpy 0.8953–0.9269),
  threshold 0.2853–0.4291 (0.2886–0.4068), no cell called by either; three samples Spearman 0.8102–0.8795
  (0.8196–0.8785); 150 planted: called 0.680–0.720 (0.693–0.713), percentile 0.9140–0.9232 (0.9142–0.9205).
- Suo by `sample_ID` in Chromium, every cell (561,947, 25 samples), shared memory, the machine's 10 cores, one run
  alone (load 8.4 at the start, 7.5 to 40.3 during it: another project's session): 217.4 s from the dispatch to the
  result landed, priced 226.6 s (1.04×); the memory model counted 1.13 GB at most (the gang 0.90 GB, the reader's
  matrix pass 0.22 GB), priced 2.13 GB (the second part laid out at every gene a sample could select, 1.89×); no
  frame over 17 ms. 25 samples scored, 1,123,894 doublets simulated, 168 cells called, a threshold in every sample
  (0.23–0.68). The price's line: "X · 561,947 cells · about 3 min 47 s · reads the matrix 4 times, holding 336 MB ·
  2.0 GB".

#### Condition enrichment's programs

- **Suo** (561,947 cells, `sex` by `sample_ID`, 25 samples; Milo's own neighbours made first, k = 30 other cells, a
  graph of 26.7 M entries, 47.5 a cell): 44,336 neighbourhoods. Chromium, the page's path (`runKernel`), 8 workers,
  alone, the four programs with edgeR's test and miloR's refinement:

  | | Shared memory | Handed over |
  | --- | --- | --- |
  | The chain, ms (load) | 2,342 / 2,214 / 2,285 (3.6–5.5); 2,252 / 2,062 after the rates (2.1–2.9) | 3,388 / 2,590 / 2,709 (7.6–8.3); 3,200 / 2,599 after the rates (6.3–7.3) |
  | `neighborhoods` / its refinement | 664–832 / 583–662 ms | 951–1,715 / 771–934 ms (the first run of a page starts its pool) |
  | Its price after the rates | 682–718 ms | 886–922 ms |
  | Counted memory of the chain | 336 MB | 1.81 GB |
  | Longest frame | 17 ms | 17–33 ms |

  With the first build's refinement and limma-trend the chain took 1,026–1,185 ms shared (51,395 neighbourhoods); with
  edgeR's test and that refinement 2,193–2,400 ms (median 2,275) shared and 2,094–2,659 ms (median 2,153) handed. The
  refinement reads about 931 latent rows a draw where it read about 49 (one thread at Suo the program takes 5.7 s,
  was 1.3 s; memory-bound, random rows); the neighbourhoods are fewer, so the test after them is a little cheaper, and
  the chain stays about where it was on shared memory. Its rates: refine 4 ns (shared) and 5 ns (handed) a count, the
  count `d · (2k + 1 + k²)` a draw. The budget (3 s) holds on shared memory; the first handed-over run of a page takes
  3.2–3.4 s, of which starting its pool is part.
- **Memory**: the counted memory fell from 483 MB shared and 2.76 GB handed over (8 workers) once `neighborhoods` no
  longer holds the symmetric graph (about 107 MB a handed member), under the bars of 3 GiB and 5 GiB.
- **Determinism**: every example the same bytes in one thread, reversed, on gangs of 2 and 3 shared and 1 and 3
  handed, and in Chromium, Firefox and WebKit in four configurations (13 runs, one result); the chain at Suo the same
  bytes on 8 workers over both transports as in one thread.
- **Against miloR 2.8.1** (black box, its documented workflow, five of its own samplings each; Cellucid's chain on its
  own graph):
  - *the neighbourhoods*: with every cell drawn, the index cells on He's own neighbours are miloR's
    `makeNhoods(prop = 1)` index cells, cell for cell (2,594; before the refinement was miloR's, 3,737);
  - *He's subset* (5,118 cells, 12 samples by stage): Cellucid's own pairs of samplings, cells' log fold change r
    0.861–0.891 (median 0.874), calls Jaccard 0.438–0.524 (median 0.478); against miloR median r 0.871, Jaccard 0.486;
    miloR's own pairs 0.856–0.879 and 0.458–0.517. Before the refinement was miloR's, its own pairs' median r 0.848 was
    under miloR's least pair;
  - *a real design* (a tenth of Suo, 56,204 cells, 25 samples by gestational age ≥ 12 weeks against < 12): on miloR's
    own neighbourhoods Cellucid's test is miloR's (log fold change r 1.0000, p Spearman 1.0000, significant
    neighbourhoods and cells' calls Jaccard 1.0000; with limma-trend these were 0.902, 0.843, 0.46, 0.48: the test
    reaches libraries of 174 to 33,960 cells, where limma-trend's moderation parts from the quasi-likelihood's).
    Across samplings: 3,918–4,010 neighbourhoods of 80.1–81.1 cells (miloR 3,880–4,016 of 80.3–81.6; with the first
    refinement 4,715–4,806 of 69.1); own pairs r 0.9839–0.9868, Jaccard 0.807–0.836 (miloR's own 0.9829–0.9874,
    0.806–0.844); against miloR median r 0.9847, Jaccard 0.8252 (with the first refinement 0.9815 and 0.8038, under
    the 0.8058 bar). Every bar is miloR's own least-agreeing pair;
  - *a planted enrichment* (8,326 cells, 8 samples, a cluster's cells added to the test samples): own pairs r
    0.938–0.944, Jaccard 0.495–0.609 (miloR 0.935–0.945, 0.516–0.624); the median of five samplings AUC 0.9998,
    precision 0.966, recall 0.613 against miloR's least of five 0.9996, 0.925, 0.513; nothing called with nothing
    planted. miloR's five, made by the generator (`planted_programs`): AUC 0.99977, 0.99965, 0.99991, 0.99976,
    0.99978; precision 0.974, 0.969, 0.971, 0.925, 0.935; recall 0.673, 0.513, 0.644, 0.544, 0.604, the hand-run
    validation's numbers exactly; `--check` says the reference is current.

#### edgeR's quasi-likelihood test

- **Against edgeR 4.10.7 / limma 3.68.5** (`tests/fixtures/numerics/edger-ql-reference.json`): on one-way designs
  (pseudobulk's count cases, a planted shift with groups of zeros, near-Poisson counts with an infinite prior df and
  the Poisson bound, low dispersion, three groups, and condition enrichment's counts on a tenth of Suo: 4,806
  neighbourhoods × 25 samples) every number agrees to 2e-8 relative or better (TMM 5e-15; average log-CPM 1e-11 abs;
  dispersion 1e-8; deviance 1e-10; quasi-dispersions 2e-11; prior df 5e-11, its root aside; logFC 3e-11 abs; F 3e-8;
  p 2e-10). Designs fitted by Levenberg's damping (pairs, a batch, a continuous covariate, and 7 pairs of
  small counts beside a covariate in two orders of the donors): dispersion within 7e-8 and quasi-dispersions within 3e-7
  relative, deviance 5e-7, F 2e-6, logFC 2.1e-4 and p 7e-5 absolute (edgeR's own stopping points). On 18 more tables of 5
  to 20 pairs, with and without a covariate, p within 8e-6, but for the two whose TMM factors differ (below). The robust moderation alone through 16 branch cases: prior df 3.4e-7 (limma's root tolerance),
  prior 3e-9, posterior 4e-8. R's lowess: 3e-14.
- **Time at Suo** (51,395 neighbourhoods × 25 samples, `sex` by `sample_ID`; Chromium, 8 workers, alone, load 6.6–11):
  the test 1.37–1.39 s shared, 1.27–1.38 s handed (about 0.25 s with limma-trend). Phases (shared): census 7 ms,
  collect 163, profiles 530 (8 workers), trend 110, fits 71, test 240. One thread (Node): the test 5.4 s (profiles
  3.7–3.9 s of it). The test's own peak memory 65 MB.
- **A term for each donor**: a sample has a value in its own donor's columns and in the few every sample has. With every
  product of the columns made, a fit took the cube of the donors; without the products of zeros, and the columns in the
  order that leaves the factor the most zeros, the profiles and fits of 7,000 genes take, on one thread (Node, from the
  first 40 genes of each):

  | Donors | Two groups, paired: before | now | Four samples a donor, each compared with itself: before | now |
  | --- | --- | --- | --- | --- |
  | 8 | 30 s | 15 s | 71 s | 27 s |
  | 20 | 77 s | 34 s | 14 min | 58 s |
  | 40 | 4.8 min | 53 s | 2.5 h | 2.9 min |
  | 80 | 33 min | 1.7 min | 21 h | 11 min |

  Every number is within 7e-13 of what the full products gave (relative above 1): a sum of the same terms in another
  order. A one-way design, or one whose factor has no zeros, gives the same bits, in the same time.

#### The quality checks and the label tools: the methods

- **Layout quality**, Pancreas (3,696 cells): every cell's share, torn and crushed equal to numpy's by their
  definitions, in 2D (`X_umap`) and 3D (`X_umap_3d`), from each cell's 14 nearest in `X_pca`; scikit-learn's brute
  force finds the same 42 nearest in each layout for every cell; `X_umap` against `X_umap_3d`, every cell's
  difference equal to numpy's (`graph-tools-reference.json` `layout.versus`), each layout's columns and summary equal
  to a run of it alone, with and without Split. Suo (561,947 cells, Chromium, shared memory, 8 workers, alone,
  one-minute load 6.9 to 7.5): `X_umap_2d` alone with its own neighbours made first 5.52 s (neighbours 5.08 s, layout
  quality 0.37 s; priced 4.52 s before any run, 0.82×); `X_umap_2d` against `X_umap_3d`, the neighbours reused,
  1.85 s (priced 2.0 s, 1.08×; counted 0.47 GiB, the graph filled once a layout, 0.11 GiB each); with Split 2.91 s
  (priced 3.1 s, 1.07×; 0.61 GiB). Longest frame 17 ms. Shares 0.0228 (2D) and 0.0558 (3D), each what a run of that
  layout alone gave; with Split torn 0.937 / 0.861 and crushed 0.903 / 0.815: the 3D layout keeps more on every count.
- **Label purity**, Pancreas: every cell's purity of `clusters` and of `clusters_coarse` bit for bit with numpy's.
- **Label propagation**, Pancreas, `clusters` with four cells in five unlabelled and `Ngn3 low EP` read as none,
  against scikit-learn on the stored graph: the step count equal at α 0.2 (7 steps) and 0.99 (30), every reached
  cell's label equal, every confidence within float32's rounding of scikit-learn's share, each labelled cell its own
  label and share. Suo, the most steps (tol 0: 30 steps): 10 shared workers 10.97 s median, 4 handed 21.4 s; 9 steps
  at tol 1e-3: 3.34 s, the same time a step.
- **Labeling agreement**, Pancreas, `clusters` against `clusters_coarse` and `cell_type` (cells moved to none and to
  another category) against `clusters_coarse`, both matchings: ARI and NMI scikit-learn's bits, the cells scipy's
  `linear_sum_assignment` matches, the majority match's cells, every cell's flag and mask.
- **At Suo** (561,947 cells, Chromium, shared memory, 8 workers, alone, one run each, load 7.5 to 12.2; every frame
  17 ms, every count under 1 GiB): label purity of `cell_type` 2.09 s (priced 1.65 s, 0.35 GiB; mean 0.884, 39,890
  cells under 0.5); labeling agreement 0.07 s (0.03 GiB; ARI 0.383, NMI 0.744 of `cell_type` against
  `LVL2`); label propagation of `cell_type` with a tenth unlabelled 7.33 s in 11 steps (priced "up to about 15.5 s",
  0.95 GiB), and the most steps (30) 15.56 s (priced 15.79 s, 1.01× once measured); layout quality of `X_umap_2d` with
  Split and its own neighbours made first 6.46 s (priced 6.85 s), of `X_umap_3d` then 0.95 s (priced 1.04 s).

#### Batch mixing and condition enrichment: the methods

- **Batch mixing against harmonypy.** Pancreas's `X_pca`, its own neighbours (exact at this size), a planted batch
  field and two cluster fields (`scripts/generate-lisi-reference.py`, 11,088 cell values): every cell within the
  window scib's tolerance gives harmony's search at float64 distances and their float32 roundings, plus half a float32
  step; 8 cell values (0.07%) sit up to 2.7e-7 relative past that window, which the float32 arithmetic of the
  neighbour search's distances explains (bar: 2^-21 relative beyond it, and at most 0.1% of the cells). Largest
  relative difference 5.0e-6.
- **Condition enrichment by sample and condition against miloR 2.8.1** (2026-12-22): planted donors, 7 a condition and 6
  of them in both, on miloR's own 382 neighbourhoods; the largest difference of any neighbourhood
  (`scripts/generate-milo-reference.R`, `tests/compute-validation-condition-enrichment.test.mjs`):

  | Design | Significant | p and spatial FDR, relative | Log fold change, absolute | Calls that differ |
  | --- | --- | --- | --- | --- |
  | A donor of both conditions as two samples | 80 | 1.6e-8 | under 1e-6 | 0 |
  | Paired | 107 | 4.2e-7 | 1.6e-6 | 0 |
  | Paired, with a batch | 85 | 2.3e-8 | 1.0e-6 | 0 |

- **The same at Suo** (2026-12-22; Bone marrow against Liver by `sample_ID`, 561,947 cells, 6 donors in both and 10 in
  one; Chromium, 2 workers, an Intel Xeon Gold 6248R node shared with other jobs): the test 19.8 s unpaired (stated 18.6)
  and 52.6 and 64.7 s paired (stated 79 and 61; before each dispersion's fit started from the last one's, which halves
  a paired design's time in one thread), 0.81 GB counted. No neighbourhood is significant either way: it shows
  that the test runs at this size, not what pairing gains.
- **Batch mixing's memory.** The neighbour search at 91 counts 1.59 GiB shared on 8–10 workers (the measurement
  before the build, 6.44 GB, was a process with ten workers' arenas, not the model's count); handed over, the planner
  holds it in the room (7.75 GiB on 4 workers, 4.63 GiB on 2), a handed member holding every buffer but a pair's partner,
  its own parts of owned state and a graph held by rows whole ({doc}`05_engine_and_worker_gang`, which has the run's count since, 7.48 GiB on 8). The
  `lisi` program counts 0.53 GiB shared, 1.74 GiB handed (4 workers).
- **The summary's two medians** on the page's thread took 5.9 ms at 562 thousand cells, 16.7 at 842 thousand, 23.5 at
  1.5 million and 36.4 at 3 million (load 17); taken on a worker, the page copies each column once (0.4, 0.3, 0.5 and 1.1
  ms).
- **At Suo** (Chromium, the machine's 10 cores, alone, one run each; every price within 2× of its time, no frame over
  50 ms):

  | Row | Shared: time / price / counted | Handed over: time / price / counted |
  | --- | --- | --- |
  | Batch mixing's neighbours at 91, made first | 19.5 s / 15.4 s / 1.70 GiB | 47.4 s / 43.2 s / 6.30 GiB (3 workers) |
  | Batch mixing (`sample_ID`, `cell_type`) | 5.2 s / 6.3 s / 1.04 GiB | 5.6 s / 5.9 s / 3.83 GiB |
  | Condition enrichment's neighbours at 31, made first | 6.8 s / 8.7 s / 0.69 GiB | 10.2 s / 10.6 s / 5.05 GiB |

  The handed counts are of the build's day; {doc}`05_engine_and_worker_gang` has today's (7.48 and 4.93 GiB on 8 workers).
  Median iLISI 4.077 (scaled 0.128), cLISI 1.026 (scaled 0.9996), 25 batches, 69 types. The enrichment's own chain is
  above, with its programs.
- **Condition enrichment**: above, with its programs.

#### Where the methods' lines run

- scib and the four packages it added (leidenalg 0.12.0, pydot 4.0.1, scikit-misc 0.5.3 and a decorator package, 3.0.1): about
  7 MB in `palantir-ref` (936,924 → 944,080 KB, the compiled helper included); nothing pinned moved (the environment's
  `pip freeze` before and after differs by exactly these five lines; `pip check` clean).
- scib's LISI on Pancreas (`X_pca`, a batch planted on every other cell): scaled iLISI 0.926 at k0 = 90 and 0.791 at
  30; scaled cLISI of `clusters` 0.972 and 0.988.

#### First class: the golden history, the first-class rows, the agents and the tool list

The agents' tool list (`tests/fixtures/mcp-tools.json`, compact JSON):

| | Tools | Characters | Compute's tools | Compute's characters | Share | Instructions (local) |
|---|---|---|---|---|---|---|
| Wave 2b's commit (the ceiling 33,836) | 213 | 247,339 | 24 | 33,836 | 13.68% | 13,685 |
| Every tool of wave 3 but the first-class wording | 223 | 269,057 | 34 | 54,628 | 20.30% | 14,540 |
| Every tool of wave 3 | 223 | 268,988 | 34 | 54,559 | 20.28% | 15,093 |

Wave 3 adds ten tools (Compute's: dendrogram, gene score, cell cycle, doublets, layout quality, purity, propagation,
agreement, batch mixing, condition enrichment) and options to Leiden and `compute_result` (`by`). The plan estimated
+15,000 characters for the wave; the measured growth is +20,723 (+61% of Compute's 33,836; about +5,600 tokens), the
whole list +21,649 characters (+8.8%). The ceiling (`compute-tools-budget`'s `CEILING`) was then 54,559 (58,351
after wave 4, {ref}`compute-record-pictures-cards`). Condition
enrichment's tool fell by 69 characters once its maker is said once. The instructions grew 553 characters a surface
(the quality checks' clause).

### Tried and reverted

#### The vocabulary: a labeling's explicit none, the families, the reference rows

`type: ['string', 'boolean', 'null']` for the parameter: shorter, but it takes
`true`, which only the option's own check would refuse; the `oneOf` says the one value exactly.

#### A layout's nearest cells through the space tree; the kept share, torn and crushed

- The node's cell as its bound (the design's): not a bound under rounding (above).
- A walk that offers the query's own leaf first: a leaf holds at most `TREE_LEAF_POINTS` (16), fewer than `k` at
  Split's 42, and until `k` are held nothing is passed, so the walk would measure the tree's first leaves, far away;
  the order's window holds `2k`.

#### Doublets: each sample's gene selection and the grouped PCA

- Each group at its own block width, laid contiguously: the writes of a gene group of a group then depend on the
  group's width, which the shape does not hold; dropped for the dead-column padding, whose bits are the same.
- The traversals' moments and answer laid by group: a traversal's unit owns a run of the stream's genes, whose places
  in a group are not a range the shape can name; dropped for the gene-major layout and a gather in `close`.
- Copying a group's block to a scratch panel for each QR: a second copy of what the QR copies already; dropped for
  the offset argument.

#### Doublets: the scores and the threshold

- A uniform stride for each sample's pairs and points (as the grouped PCA lays groups at the largest one's): a
  dataset with one large sample and many small ones would hold the large sample's size once a sample. The per-sample
  phases take their sample's offsets as the call's arguments instead.

#### Condition enrichment's programs

- A planted enrichment that shifted the composition (the test samples drawing the first cluster three times as
  often, so every other cluster held fewer of their cells) called 26 neighbourhoods down beside 121 up: TMM trims to
  the middle of the log-ratios, which a third of the neighbourhoods moving shifts. That is TMM's behaviour (miloR's
  too), not a defect; the planted dataset adds the first cluster's cells to the test samples instead, every other
  cluster as many cells.
- A bar of "at least miloR's least over five samplings" for a single sampling fails a method as good as miloR's about
  one time in six by chance; the bar is the median of five samplings against miloR's least.
- The nearest cell among the drawn cell and its nearest only (98% of draws; He's index cells 0.982 Jaccard to
  miloR's), a greedy walk down the lists (99.1–99.6%), a triangle-inequality cut of the second step by each
  neighbour's kth distance (it cut no row at Suo: in 24 columns the bound is under the best distance for every
  neighbour), and a mark of the cells met to skip repeats (12% faster, but a scratch of every cell a worker and a mark
  a reused scratch cannot fool): dropped for the two steps.
- Each refinement rule was measured before the change with R's draws, miloR's graph and miloR's test on the
  neighbourhoods handed to it (He: the first build's rule mean size 55.78, own calls Jaccard 0.371–0.442, index
  Jaccard to miloR's at the same seed 0.628; the median of the 30 nearest with the nearest among it and them 64.42,
  0.442–0.514, 0.982; within two steps 64.64, 0.458–0.517, 1.000, miloR's own).

#### edgeR's quasi-likelihood test

- Fitting Levenberg's designs to the exact maximum (a step's product under 1e-10): p up to 8e-3 off edgeR's, 1e-6 with
  edgeR's rule.
- The F quantile by bisection: 7 µs a call by Newton's steps instead, and the round trip of a value already on the
  largest df skipped, took the moderation of Suo from 0.7 s to 0.25 s.

#### Where the methods' lines run

- `compute-references` offered scanpy's chains first, while it held pynndescent 0.7.0: two PBMC chains failed there
  (scanpy's neighbours after PCA; scrublet with its default approximate neighbours).
- `file("stdout")` as the R worker's channel: it opens a file named `stdout` in the working folder; the worker writes
  to the `stdout()` connection, which a `sink` does not divert.

### Known limits and open items

#### The vocabulary: a labeling's explicit none, the families, the reference rows

The form lists the fields in the context's order (`family-row.js` `labelingChoices`,
the file's order): sample-like fields first, as doublets' sample field asks, is the family
row's (`family-row.js` `labelingOrder`, built since).

`compute-run-contract`'s older cases of `neededOption` (a root, a pseudotime) still match its line rather than its
`option`.

#### A layout's nearest cells through the space tree; the kept share, torn and crushed

- A leaf whose points share every level of the codes (one deepest cell: a box side over 65,536 in 2D, over 1,024 in
  3D) but are not at one place is measured whole for each of its points: quadratic in its size. At Suo the largest
  deepest cell holds 2 points in 2D and 6 in 3D (a side of 0.00044 and 0.021 of the layout's units), none more than a
  leaf; no two cells are at one place.
- The kept share's `k` is a whole number: a method that wants "each cell's whole graph row" passes the graph's longest
  row (known before the chain, from the neighbors' record or by `sizedBy`).

#### The label programs and the assignment

- Label spreading on handed-over buffers holds both snapshots in every member (3.5 GiB on 4 workers at Suo): the
  room, not the program, sets how many workers it takes there.
- The table of labeling agreement is `categories × reference categories` integers and its assignment cubic in the
  smaller count of categories present: milliseconds for hundreds, seconds past a few thousand.

#### Doublets: each sample's gene selection and the grouped PCA

- The price of a grouped product assumes each group's entries in proportion to its cells and genes
  (`memberEntries`); a group of denser genes than the stream's average is priced low by its share.
- `moments`' stated rate is a gene's of one group (1,000 ns); with groups its count is every (gene, group) pair, most
  of which are not members and cost a test (2–40 ns a pair measured): the price of that phase is high by that factor,
  under 0.1 s at Suo.
- `NON_MEMBER_COLUMNS` is one number for both readers (by cells the test costs nearer 18 columns, by genes nearer
  10): the products' price is within 20 % of their time at Suo either way.

#### Doublets: the scores and the threshold

- The pairs are not numpy's, so no run equals a scanpy seed; the validation is against scanpy's spread over seeds.

#### Doublets: the method

- The second part's passes read every gene (above).

#### Condition enrichment's programs

- The nearest cell to a drawn cell's median is sought within two steps of the lists; miloR's search of every cell can
  find another (once in about 97,000 draws measured; with approximate lists at Suo's size, the lists' own recall
  bounds it too).
- The draws are Cellucid's, so a sampling's index cells are not miloR's at the same seed; only with every cell drawn
  are they the same set.

#### edgeR's quasi-likelihood test

- A design that is no one-way layout (pairs, or other fields beside the condition) is fitted by Levenberg's damping,
  which stops near the maximum: on the same factors a log fold change is within 4e-4 of edgeR's and a p within 7e-5. One-way designs (Milo's `~ condition`) agree to 2e-8 relative or better.
- TMM trims the rows by the ranks of their log ratios, and equal ratios of small counts can differ in the last bit of
  their logarithm: where such a tie stands at the edge of the trimming, that bit decides which rows are left out, in
  edgeR as here, and the two need not agree. Of 418 random count tables 2 differed, a sample's factor by 8% (24 samples,
  a mean count of 1: p up to 0.03 off) and by 0.15%.
- A tree of locfit's that would need more than 100 fit points stops halving, as locfit's `maxk` does; at the spans
  the trend takes it holds a few dozen.

#### The quality checks and the label tools: the methods

- Layout quality's own neighbours of a large dataset (more than about 5,600 cells: Suo) are Cellucid's approximate
  search, held to a mean recall of 0.95 against the exact lists: the share is of those lists, as scanpy's would be of
  its own approximate ones.
- The other dimension of a layout is found by the key's dimensions token alone (`X_tsne` beside an `X_tsne_3d` is
  found; two bases that differ otherwise are not compared by Automatic: name the second layout).

#### Batch mixing and condition enrichment: the methods

- Batch mixing reads one labeling of cell types; a perplexity over the scope's other cells reads every cell (the
  program says how many cells were held off the target).
- Batch mixing's neighbour search handed over holds nearly the whole arena in each member, so the run counts 7.48 GiB on
  8 workers at k = 91 at Suo, over the 5 GiB bar by design ({doc}`05_engine_and_worker_gang`, Known limits); condition
  enrichment counts 4.93 GiB, under it. Earlier ({doc}`ledger`): 6.30 GiB at k = 91 and 5.05 at 31.
- Condition enrichment adjusts for categories only, no number; the two categories in the form are taken in the field's order (an agent
  or a package names the order). A design the codes alone refuse is refused before its neighbours are made; a refusal
  of one that they cannot decide (fewer than 3
  neighbourhoods, a side of fewer than 2 samples kept) comes after its neighbours are made.
- A donor's two samples are fixed blocks, so a paired test of few pairs has little power: each donor costs a column.

#### Where the methods' lines run

- scry's lines (the deviance selection) are in no chain: no reference environment installs scry.
- An R chain sees the cells' fields and latent spaces, not the expression matrix: a later R reference reading counts
  extends the export.

#### First class: the golden history, the first-class rows, the agents and the tool list

- Batch mixing and condition enrichment need a sample field Pancreas does not hold: scanpy's reading of them is held by
  cellucid-python's golden test and by the first-class `anndata` walk (anndata and both packages), not by a Pancreas
  copy.
- The enrichment's stored twin is a stand-in of the same shape, not miloR's numbers.

#### Accepted on real data: He, PBMC and Pancreas

- Not timed: the times at Suo are the scale spec's. The R side (Seurat, SingleCellExperiment) of a saved folder is
  workflow 3's and the first-class matrix's.
- Found by the walk and fixed: a save into the folder said "Saved" before it kept the folder's handle again, so a
  reload in that window lost the folder; the handle is now kept first (a contract test holds the order). Older, on
  the known-regressions list: the categories list's late reset (above), and a long default text cut at the narrowest
  sidebar.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The explicit none, the families, the reference rows | `app/analysis/options/option-schema.js` (`explicitNone`, `required`), `resolve.js` (`labelingKeyOf`), `methods/define-method.js` (`METHOD_FAMILIES`, `REFERENCE_PACKAGES`), `ui/family-row.js` | `analysis-options-schema-contract`, `compute-methods-contract` |
| The references | `scripts/compute-references.lock`, `scripts/palantir-reference.lock`, `.environments/milor-ref` (offline) | the fixtures they write |
| A layout's nearest cells | `numerics/space-tree.js`, `numerics/programs/space-tree.js`, `numerics/programs/layout-neighbors.js`, `numerics/programs/kept-share.js` | `numerics-space-tree`, `numerics-tsne` |
| The label programs | `numerics/programs/label-purity.js`, `label-spreading.js`, `label-agreement.js`, `numerics/linalg/assignment.js`, `numerics/det-math.js` (`logRounded`) | `numerics-labels`, `numerics-det-math` |
| Doublets | `numerics/programs/group-medians.js`, `hvg-pass.js`, `hvg-select.js` (`each`), `matrix-totals.js` (groups), `pca-krylov.js` (groups), `scrublet-scores.js`, `numerics/threshold-minimum.js`; `app/compute/methods/scrublet.js`, `kernels/scrublet.js`, `chain.js` (`second`), `diagnostics.js` (`score-distribution`) | `numerics-pca-groups`, `compute-validation-scrublet`; `scripts/generate-scrublet-reference.py` |
| Condition enrichment's programs | `numerics/programs/neighborhoods.js`, `nhood-counts.js`, `abundance-test.js`, `nhood-spread.js` | `numerics-abundance`, `compute-validation-condition-enrichment`; `scripts/generate-milo-reference.R` |
| edgeR's quasi-likelihood test | `numerics/linear-models/edger-ql.js`, `nb-glm.js`, `nb-dispersion.js`, `limma-robust.js`, `numerics/lowess.js` | `numerics-edger-ql`; `scripts/generate-edger-ql-reference.R` |
| The quality checks and the label tools | `app/compute/methods/{layout-quality,label-purity,label-propagation,label-agreement}.js` and their `kernels/`; `app/analysis/options/option-schema.js` (`EXPLICIT_NONE_KINDS`, `otherDimensionOf`), `resolve.js` (`shape.embeddings`), `candidates.js` (`otherDimensionEmbedding`); `numerics/program.js` (`atMost`, `workAtMost`), `app/worker-pool/kernel-run.js` (`upTo`) | `compute-validation-layout-quality`, `-label-purity`, `-label-propagation`, `-label-agreement`; `scripts/generate-graph-tools-reference.py` |
| Batch mixing and condition enrichment | `app/compute/methods/{batch-mixing,condition-enrichment}.js` and their `kernels/` (`sizedBy`, `designOf`) | `compute-validation-batch-mixing`, `compute-validation-condition-enrichment`; `scripts/generate-lisi-reference.py`, `scripts/generate-milo-reference.R` |
| The methods' lines | `scripts/generate-method-lines.py`, `scripts/lib/method-line-cases.mjs`, `scripts/lib/method-lines-worker.R`; `methods/define-method.js` (`referencePackage`) | `compute-method-lines-contract` |
| First class | the golden generator's "Quality" branch, `scripts/generate-quality-fixtures.py`, `scripts/check-scanpy-reads-copy.py`; `app/agent/instructions.js`, the data guard; `app/actions/targets/names.js` (`quoteName`) | `compute-methods-contract`, `compute-first-class-*`, `agent-refusal-marking-contract`, `compute-tools-budget`, cellucid-python's and cellucid-r's golden tests |
| Lane B's acceptance | `tests/browser/helpers/private-folder.mjs` (a dataset's folder opened from the private file system, saved into, copied out, its own files' bytes checked), `tests/browser/helpers/compute-workflow.mjs` | browser `compute-quality.spec` (He, PBMC 10k, Pancreas; in the CI viewer job) |
