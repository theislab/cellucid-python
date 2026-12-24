# Decision record: Compute, statistics over a tissue

## At a glance

- **What it is.** The methods of the row **Tissue**: what follows from where the cells of a section lie. The first is
  which cells lie beside which (squidpy's `gr.spatial_neighbors_knn`, `_radius` and `_grid`); every other counts over it
  or over the same sections.
- **Where it lives.** `app/compute/methods/tissue.js` and `kernels/tissue.js` (what every method over a tissue declares
  and begins with), the files `tissue-neighbors.js`,
  `neighborhood-enrichment.js`, `co-occurrence.js`, `neighborhood-change.js`, `spatial-genes.js` and `niches.js` in both folders;
  `numerics/section-tree.js` (the search), `numerics/programs/section-tree.js` (its tree, as a program's calls),
  `numerics/programs/tissue-neighbors.js`, `edge-types.js`, `edge-groups.js`, `pair-changes.js`, `autocorrelation.js`, `typed-tree.js`, `tissue-composition.js`,
  `pair-rings.js` and `kmeans.js`; `analysis/plots/types/line-plot.js`.
  The reference: `scripts/generate-spatial-reference.py`.
  Tests: `numerics-tissue-neighbors`, `numerics-edge-types`, `numerics-edge-groups`, `numerics-pair-changes`, `numerics-autocorrelation`, `numerics-tissue-composition`, `numerics-pair-rings`, `numerics-kmeans`,
  `compute-validation-tissue-neighbors`, `compute-validation-neighborhood-enrichment`, `compute-validation-co-occurrence`,
  `compute-validation-neighborhood-change`, `compute-validation-spatial-genes`,
  `compute-validation-niches`; browser `compute-first-class-tissue.spec`.
- **What binds it.** No two cells of two sections are ever counted together, wherever the file's coordinates put them.
- **Related.** The array that is a tissue and its sections side by side: {doc}`18_embeddings`. A chain in two parts:
  {doc}`11_run_queue_and_price`.

(compute-record-tissue)=
## The sections, and the cells beside each cell

### What it does now

**The input.** A method over a tissue reads the places (an embedding option with `automatic: {tissue: true}`: the tissue
the view in focus shows, else the first; of sections laid side by side, the array they are of), the field that names the
sections (`automatic: 'section'`) and the field those names are counted within (`automatic: {withinSectionsOf}`).
`candidates.js` finds the two fields: those of the newest result that has sections, so one tissue has the same sections in
every method; else by name (`field-roles.js` `sectionField`, `sectionsWithinField`). A named embedding that is no tissue is
refused. The recipe holds the fields it took, `section_key: false` for one section.

**The search.** The sections are laid side by side first (`section-grid`, the program the method of that name runs), in
float32, for one reason: one tree over them all then finds a section's cells near each other. The tree is `space-tree`'s,
with the box of each node and, of each leaf, which sections it holds. A cell's walk (`section-tree.js` `nearestInSection`,
`withinInSection`) prunes by those boxes with a slack for the rounding of the laid places, passes over cells of other
sections, and takes every distance from the cells' own coordinates in float64. So where the sections were laid changes no
neighbor and no distance.

**The rules.** `nearest`: the k nearest others, an equal distance to the smaller row. `within`: every other at the
distance or nearer. `grid`: the k nearest closer than 1.3 times the section's median distance to them, which drops the far
ones a spot at the edge finds, then ring by ring; the distances are steps. Within a distance and over several rings the
number of edges is known once they are counted, so those are chains in two parts: count, then write at that size.

### Decisions and why

- **A graph of places is a structure of its own** (`obsp.adjacency`), and never the data mapping's neighbor graph: UMAP
  and Leiden of it would draw and cut the tissue's map and call it cell types. It is directed, as squidpy's is: B being
  among the nearest of A does not make A one of B's.
- **squidpy's keys.** `spatial_connectivities`, `spatial_distances` and the record `spatial_neighbors`, so squidpy reads a
  saved file and Cellucid reads squidpy's.
- **One section field and one it is counted within**, where squidpy takes one column (`library_key`): files number the
  slices of each donor, and a person should not have to make a column first. The lines join the two.
- **A field of donors with no field of sections is refused** (`needs-section`), not taken for the sections nor passed over:
  the first is a guess, the second pools the donors where nothing shows it.
- **The section is found, not asked for.** A section left out joins cells that only lie on top of each other, and nothing in
  the result shows it. So Automatic names the field on the form, where it is read before the run.
- **The scale is in the recipe.** A distance in micrometers, asked or answered, is of the length of a unit the file or the
  person says; with another length it is another result.
- **No Delaunay triangulation.** It joins cells across holes and along the edge of the tissue, which is then pruned by a
  distance; the nearest cells and a distance say the same without it.

### Measurements that justify it

On 378,918 cells in 31 sections (the aging mouse brain, MERFISH, CELLxGENE), 8 workers of an EPYC 9745 against squidpy
1.8.4 on 8 threads: the 6 nearest 0.33 s and 82 MB against 0.78 s and 0.65 GB; the 30 nearest 0.66 s against 2.1 s; every
cell within 100 units (16.5 million edges) 0.54 s and 226 MB against 3.6 s and 1.9 GB. The graphs are equal row for row but
for one cell whose sixth and seventh neighbors are equally far. On 1,136,754 cells: the 6 nearest 0.72 s, the 30 nearest
1.8 s, within 100 units (49.6 million edges) 1.6 s. In a page that shares no memory between its workers, as a notebook's,
the 6 nearest of these take 1.2 s and 1.7 GB on 14 workers, where they took 6.6 GB ({doc}`05_engine_and_worker_gang`, "A
result on the first member alone").

### Known limits and open items

- A section whose cells all lie at one place has every distance 0 and joins each to the first k.

(compute-record-neighborhood-enrichment)=
## Neighborhood enrichment

### What it does now

**The graph.** An input of a graph with `tissue: true` never reads the data mapping's neighbors. Left to Automatic
(`candidates.js` `automaticTissueGraph`) it is the newest tissue neighbors of the same cells and sections, else the
file's `spatial_connectivities`, else tissue neighbors made first at their defaults. So a person who made neighbors
within 100 µm counts over those without naming them, and a graph of other sections is never picked up.

**The numbers.** `edge-types` counts the edges from each type to each, within the sections, and takes the mean and the
variance of each count over every way of dealing a section's types out again, from the pairs of edges that share no
cell, a start, an end, or the end of one with the start of the other. The sections are dealt out apart, so their means
and variances add. Every sum before the last is of whole numbers: the bytes do not depend on the number of workers.

**The sections, each by itself.** `edge-groups` counts the same edges section by section and says, for each pair, in how
many sections chance gives five edges or more and in how many of those there are more than chance gives.

**The record** is squidpy's (`zscore`, `count`) with `mean`, `sd`, `log2`, `sections`, `sections_above` and `cells`
beside, under squidpy's key, a structure of its own (`uns.pairs`) that follows the field it is by.

### Decisions and why

- **The closed form, not shuffles.** squidpy's z is an estimate of this one: with its 1,000 shuffles its spread alone is
  known to about 2 percent, differs from seed to seed, and costs a walk of the graph a shuffle. There is no number of
  shuffles to choose and no seed to write down.
- **The types are dealt out within sections**, as squidpy does given `library_key`: over all of them, two types that are
  common in the same sections would be neighbors by that alone.
- **The plot is the log2 of the ratio, not the z.** The z grows with the number of cells, so between two datasets, or
  between a common and a rare type of one, it compares sizes. The z is in the table.
- **A pair chance gives fewer than five edges is drawn with a dot, not left out**: an empty square reads as none seen.
- **No p.** The cells of a section are no replicates; a p of a pair would be of the shuffles, and next to nothing for
  every pair of a section of some thousand cells.

### Measurements that justify it

On the same 378,918 cells of 13 types, the same machine and 8 workers: over the 6 nearest cells (2.3 million edges)
60 ms and 19 MB against squidpy's 2.8 s with 1,000 shuffles and 27 s with 10,000; over every cell within 100 units
(16.5 million edges) 0.18 s and 76 MB against 4.5 s with 1,000. The counts are equal to the edge. The z of 10,000 shuffles
lies within 0.6 percent of the one here in the median pair and 3.8 percent in the furthest (r = 0.99999), that of 1,000
within 1.5 and 7.2.

### Known limits and open items

- The labels are dealt out over a section as a whole. Where a section holds two tissues, types of one are enriched with
  each other for that; name the parts as the section field, or run on the cells of one.

(compute-record-co-occurrence)=
## Co-occurrence

### What it does now

**The pairs.** `pair-rings` visits every pair of cells of one section within the greatest distance, over the same tree as
the niches' (`typed-tree`: the cells with a type). Cells that lie together, up to 64 no farther apart than a quarter of
the distance, are searched for at once: their walk finds the runs of the tree within reach of any of them, and each pair of
a run is measured from the cells' own coordinates in float64 and counted at the first distance that holds it. The counts of
a range of cells are kept apart from those of the others and added at the end, whole numbers in every case.

**The ratio.** With `C` the pairs of a section that near, each counted from both cells, and `m` those that start from a
type, squidpy's ratio is `C(a, b) M / (m(a) m(b))`, `M` their sum. Over several sections it is `Σ C(a, b)` over
`Σ m(a) m(b) / M`: the sections' own ratios, each weighed by the pairs chance gives it.

**The greatest distance**, left empty, is 20 times the median cell's distance to its nearest, to two digits. It is found in
the run; the recipe says it was left to the cells, the record and the details which it was.

**The price** follows how many pairs there will be, so the plan reads the places first (`sizedBy`): every pair of 2,048
cells, evenly taken, by the first bits of its squared distance. No number of the result reads that sample.

**The record** is squidpy's (`occ`, `interval`) with `count`, `mean` and `cells` beside, under squidpy's key.

**The plot** (`lineplot`) is a curve a type in the color the view draws its cells in (`own-groups.js` `categoryKeyNow`),
on a logarithmic axis. It has no legend: a name stands beside its curve where that runs clear of the others, as many as
have room, and past eight curves those with a name stand out.

### Decisions and why

- **The distance follows the cells, not 200 µm.** A file whose scale nobody said has no micrometers, and a spot of a Visium
  section lies 100 µm from the next, a cell 10. Twenty spacings holds a few hundred cells in each.
- **Each distance holds the nearer ones**, as squidpy's. A ring alone says better where a pair is, but its numbers would
  not be the ones a paper that cites squidpy shows; `count` and `mean` give the rings by a difference.
- **No value where chance gives no pair**, where squidpy writes 0: a 0 reads as never near.
- **No curve under five pairs by chance**, the bound of the enrichment's dot. The record holds every value.
- **No z and no p**, as squidpy. The pairs of one section are not independent, and conditions are compared by
  neighborhood change.

### Measurements that justify it

On the same 378,918 cells of 13 types, the same machine and 8 workers against squidpy run on each section with 8 threads
(it takes no sections; over all the cells as one it visits every pair of them): up to 200 units, 32 million pairs, 0.38 s
and 65 MB against 9.5 to 12.7 s and 0.8 GiB for the process; at the distance left to the cells, 290 units and 65 million
pairs, 0.57 s; up to 500, 181 million pairs, 1.0 s. With 43 types 0.39 s against 16.8 s and 3.9 GiB. On 1,136,754 cells
up to 200 units 1.0 s and 180 MB. One pair of the 32 million is counted at another distance than squidpy's, which compares
in single precision; where chance gives five pairs or more the ratios agree to 9e-6, and at 290 units to 9e-5.

### Known limits and open items

- Pairs near the edge of a section have fewer places around them. Chance is of the pairs seen, so the ratio is not biased
  by it, but a type that lives at the edge has fewer pairs than its cells suggest.
- A distance that holds much of a large section visits every pair of it: 10 billion pairs for 100,000 cells.

(compute-record-neighborhood-change)=
## Neighborhood change

### What it does now

**A unit** is a sample's cells of one of the two conditions, as condition enrichment's. The fields are crossed on the page
before the chain is laid out (`sizedBy`, `crossedFields`), so the number of units and of their sections is known; a
section whose cells are of two units is counted as two, one of each, and an edge between two units is neither's.

**A unit's value** for two types is the log2 of the edges seen over those chance gives, both summed over its sections
(`edge-groups`), half an edge added to each. It has none where chance gives under five edges. The edges of two types are
the mean of those from the one to the other and back.

**The test** (`pair-changes`): limma's `lmFit` of every pair's values on the condition, paired on the sample and the
condition, then `eBayes(robust = TRUE)`, and Benjamini and Hochberg over the pairs tested. It is Composition's test of
the cell types, and one function makes both (`limma-robust.js` `testVaryingRows`).

**The record** (`uns['<cell types>_nhood_change']`, `uns.pairs`) holds every unit's values, so the plot of one type draws
its points from the record and a person can test them another way.

### Decisions and why

- **Samples are the replicates, named by the person.** The cells of a section are not independent, and several sections of
  one donor are one donor. A field guessed by its name could be the sections; the test would then count a donor several
  times, and nothing in the result would show it.
- **The ratio, not the count or the z.** A count follows the number of cells and the shares of the types; the z grows with
  the section. Chance is that of the unit's own cells, so a type that only grows more common changes nothing.
- **Five edges by chance.** Below that a ratio is mostly the noise of its count, and one such sample moves the t of the
  others. The pair is then left without a value in that sample, not at zero.
- **Half an edge added**, so a pair never seen in a sample has a finite ratio and counts in the test.
- **The moderated t, not Welch's.** With three to six donors a side a pair's own variance is a poor guess, and Welch's t
  finds next to nothing. The pairs say how much a pair usually varies between donors, and a pair that varies far more
  keeps its own variance (`robust = TRUE`). One test, not two beside each other: two answers to one question.
- **A pair counts once**, where the enrichment, which tests nothing across samples, keeps both directions. Of a graph that
  joins both ways the two are one number; of each cell's six nearest they are nearly so (below), and counted apart they
  would double the family and the shared variance would be of the same values twice.
- **A pair that does not vary** has no test and no part in the shared variance, as a cell type in Composition.

### Measurements that justify it

On the same 378,918 cells, the donors of 90 weeks (5) against those of 4 weeks (4), the same machine and 8 workers: the
fields crossed in 6 ms, the edges of 23 sections counted in 16 ms (17 MB), 79 pairs tested in 40 ms, 740 (43 types) in
50 ms. On 1,136,754 cells, 27 donors: 14, 32 and 27 ms. Every ratio agrees with NumPy's to 1e-13, t and p with limma's to 1e-8, on
planted tissues.

The same donors by both tests, at an adjusted p under 0.05:

| Types | Pairs | Welch's t | Moderated t | Both |
|---|---|---|---|---|
| 13 | 79 | 3 | 10 | 2 |
| 43 | 740 | 0 | 6 | 0 |

Of the 14 found by the moderated t alone, 12 have every old donor on one side of every young one, and in the other two one
young donor reaches the old: T cells beside oligodendrocytes (young −1.5, −4.2 and −2.3; old 0.1 to 0.6) had an adjusted
p of 0.20 by Welch's t and 0.016 by this one. The one Welch's t found alone is a change of 0.13 between microglia and
neurons, whose nine values happen to lie close together.

Where nothing changes, on the same tissue (the share of pairs with p < 0.05, and of runs with any pair called; 400 runs
with 13 types, 1,000 with 43, 150 of cells dealt anew):

| What is dealt by chance | Types | A side | Welch's or the paired t | Moderated t |
|---|---|---|---|---|
| Donors, each about its age's mean, to two sides | 13 | 3 | 3.5 %, 0.5 % | 5.2 %, 7.3 % |
| | 13 | 6 | 4.4 %, 2.3 % | 4.6 %, 4.0 % |
| | 43 | 3 | 3.4 %, 1.4 % | 5.0 %, 5.2 % |
| | 43 | 6 | 4.6 %, 1.3 % | 5.1 %, 5.9 % |
| Which of a donor's two sections is the test's, paired | 13 | 3 pairs | 4.2 %, 4.3 % | 4.5 %, 2.3 % |
| | 43 | 5 pairs | 4.5 %, 4.1 % | 4.6 %, 3.2 % |
| The types of the cells within each section | 13 | 3 | 3.2 %, 0.7 % | 4.6 %, 4.7 % |
| | 43 | 6 | 4.0 %, 1.3 % | 4.8 %, 2.7 % |

So the pairs, dependent as they are, keep the 5 % for each pair, and a run in which nothing changes calls one in about one
of twenty. The two directions of the six nearest: a correlation of
0.99 over all values, and of 0.95 (13 types) and 0.93 (43) of a donor's distance from its age's mean. With both counted, a
pair was called in 6.3 to 8.5 % of the runs with 13 types, against 4.0 to 7.3 % with each pair once.

Of planted changes (120 pairs, one in five changed 2.8-fold, donors that differ alike, by pair, or more in one condition),
three donors a side find 2 to 4 % by Welch's t and 40 to 72 % by the moderated one, five a side 50 to 69 % and 76 to
93 %; of the pairs called, under 5 % are false by both.

### Known limits and open items

- Two conditions at a time. A trend over three ages, or a covariate, is a model; the values are in the record for one.
- Of few pairs the shared variance is itself a guess: with ten (four types) and three donors a side, 9.5 % of 400 simulated
  runs in which nothing changes call a pair (3.5 % by Welch's t), with thirty 7 %; each pair's own 5 % holds.
- The prior has no trend: a pair of few edges varies more by chance than one of many, and both are drawn toward one variance.

(compute-record-spatial-genes)=
## Spatially variable genes

### What it does now

**The number** is squidpy's Moran's I, each row of the graph made to sum to 1, with each value about the mean of its own
section. `autocorrelation` reads the matrix as a stream and sums over the cells that hold a value of a gene; what
centering takes from those sums has a closed form, so a sparse gene costs what it holds. By genes (a Cellucid-ready
file) a worker lays one gene out over the cells at a time; where a block holds fewer genes than there are workers, the
workers share the cells of each. By cells no gene is whole in a block, so as many genes are laid out as half the room
holds, and the matrix is read once for each such round.

**Chance** is a normal law about each section's own mean, whose mean and variance of I are exact. The p-value is
squidpy's: one tail, on the side the score lies on.

**It writes** three columns of `var`: `moranI`, of a structure of its own (`var.ranking`, a column the genes rank by),
and its two p-values. The place of the highest value is kept with the element (`about.highest`), so the landing colors
the view by the first gene, and a row offers it, without reading the column.

### Decisions and why

- **Centered in each section.** Over every section together a gene that differs between donors or slides scores as one
  that follows the tissue. The reference has no such option; its lines center the values first.
- **Every gene by default.** Selecting variable genes first loses the genes this is for: few cells, close together.
- **Genes in fewer than 10 cells have no score.** Two neighbors that hold the only counts of a gene give it a high one.
- **Columns of `var`, not `uns['moranI']`.** A table in the order of its scores is matched to the genes by name only.
- **The note says to read the order** where more than half of the genes differ from chance, as in any large section.
- **One tail**, as squidpy: a gene below chance has a small p too, and is not counted among those that follow the tissue.

### Measurements that justify it

On the same 378,918 cells and 374 genes (every value stored), the same machine and 8 workers: 1.0 s and 73 MB beside the
matrix read by genes, 1.1 s and 640 MB read by cells, against squidpy's 6.5 s and 7.1 GB at its peak. On squidpy's own
graph the scores agree to 4e-12. Over all 31 sections together *Cd19* scores 0.20 and is among the first 50 genes; within
them it scores 0.03, and 6 of the first 50 are others. On 1,136,754 cells: 4.5 s by genes, 3.3 s by cells. With 18,000
genes on the 378,918 cells (371 million values): 6.2 s by genes, 18 s by cells.

### Known limits and open items

- A matrix stored by cells is read again for each round: about a dozen times for 18,000 genes of 378,918 cells in 2 GB.
  A Cellucid-ready file is read once.
- Not offered: Geary's C (the same question, the same answer), and models of a gene over space (SpatialDE, nnSVG,
  SPARK-X), which cost far more and rank the strong genes alike.

(compute-record-niches)=
## Niches

### What it does now

**The surroundings.** `tissue-composition` counts, for each cell, the types of its nearest cells in its section, itself
one of them, and writes their shares (`obsm['X_niche_shares']`, one column a type). It walks the same tree as tissue
neighbors and keeps no graph: 30 neighbors of each cell are read once and only their types are wanted. A cell of no type has no
surroundings and is in nobody else's. A section of fewer cells than asked for gives each of its cells the whole section.

**The groups.** `kmeans` puts the shares in groups: ten starts by k-means++, each cell to the nearest mean until the
means stay, the start with the least spread kept. The groups are numbered by size, so that `0` is the largest.

**The record** (`uns['niche']`) holds what each niche is made of, the shares of the types among all the surroundings,
and how many cells each has. The plot reads it, not the cells.

### Decisions and why

- **The shares are `X_niche_shares`, not `X_niche`.** A Seurat object names a reduction by its key less `X_`: beside a
  column `niche`, a reduction `niche` answers `object[["niche"]]` in its place.
- **Shares of types and k-means, not a graph of surroundings.** On the sections of the aging brain it is the closest of
  what was tried to the regions the authors drew, ahead of Leiden on the same shares and of the neighbors' mean
  components. It is also the one a person can check: a niche is a list of shares.
- **Ten niches.** The method's first paper took ten, and no rule finds the number: the spread falls with each one more.
- **Ten starts.** Two single starts agree on about two thirds of the cells (adjusted Rand index 0.65 to 0.70 with the
  best of them); two runs of ten starts on nearly all (0.98 and more). A niche that changes with the seed is none.
- **The cell is one of its own nearest**, as in the first paper: a cell alone in another tissue is then a little unlike
  the cells around it.
- **The reach is said.** Thirty cells are near in the middle of a section and far at its edge, and a niche of a sparse
  tissue is wider than one of a dense: the row says the median distance to the last of them.
- **Distances are left out by proof, not by a guess.** Over the rounds each cell keeps the most its own mean and the
  least every other can be away (Elkan). What is kept leaves room for the rounding, so a cell is in the group it would
  be in with every distance made, and the tests compare the two.
- **The guide advises the finest cell types one trusts.** With 13 types the niches agree with the authors' regions at
  0.38 (adjusted Rand index), with the 43 finer ones of the same file at 0.65.

### Measurements that justify it

On the same 378,918 cells and 31 sections, the same machine and 8 workers, 30 nearest and 10 niches of 13 types: the
shares 0.5 to 0.7 s and 55 MB, ten starts of k-means 2.3 to 2.6 s and 41 MB, against 2.6 s of squidpy's graph with its
sums and 1.8 to 6.4 s of scikit-learn, 1.2 GB at the peak. The shares are the reference's for every cell. The spread
within the niches is 9,033.03 against 9,032.93 to 9,033.06 of four runs of scikit-learn, whose niches hold the same cells
(adjusted Rand index 0.98 to 1.0); started at the means found here it stops after one round. With the 43 finer types
k-means takes 5.2 s against 3.2 s. On 1,136,754 cells of 13 types: 1.1 to 1.3 s and 165 MB for the shares, 6.8 s and
123 MB for the niches, against 7.8 s and 5.5 to 6.0 s, 2.7 GB.

### Known limits and open items

- k-means looks for round groups of a like spread. A thin layer beside a broad one can be cut in two before the layer is
  a niche of its own; asking for more niches finds it.
- What each cell keeps over the rounds is 4 bytes a niche: 15 MB for 378,918 cells and 10 niches.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The sections and the tissue an option finds | `app/compute/candidates.js` (`automaticEmbedding`, `automaticLabelingKey`), `app/utils/field-roles.js` (`sectionField`, `sectionsWithinField`) | `compute-run-contract`, `field-roles` |
| The search within a section | `numerics/section-tree.js`, `numerics/programs/section-tree.js` | `numerics-tissue-neighbors` (every pair compared) |
| The median of what a search finds, counted by the workers that found it | `numerics/programs/walk-median.js` | `numerics-order-stats` (against a sort) |
| The graph a method counts over | `app/compute/candidates.js` (`automaticTissueGraph`), `app/compute/methods/tissue.js` (`TISSUE_GRAPH_INPUT`) | `compute-run-contract` |
| Neighborhood enrichment | `app/compute/methods/neighborhood-enrichment.js`, `kernels/neighborhood-enrichment.js`, `numerics/programs/edge-types.js`, `diagnostics.js` (`typePairs`) | `numerics-edge-types` (every deal of small graphs), `compute-validation-neighborhood-enrichment` (squidpy), `compute-diagnostics-contract` |
| Co-occurrence | `app/compute/methods/co-occurrence.js`, `kernels/co-occurrence.js`, `numerics/programs/pair-rings.js`, `numerics/programs/typed-tree.js`, `diagnostics.js` (`typeCurves`), `analysis/plots/types/line-plot.js` | `numerics-pair-rings` (every pair), `compute-validation-co-occurrence` (squidpy, SciPy), `compute-diagnostics-contract`, `plot-types-contract` |
| Neighborhood change | `app/compute/methods/neighborhood-change.js`, `kernels/neighborhood-change.js`, `numerics/programs/edge-groups.js`, `numerics/programs/pair-changes.js`, `numerics/linear-models/limma-robust.js` (`testVaryingRows`), `diagnostics.js` (`typeChanges`) | `numerics-edge-groups`, `numerics-pair-changes` (limma), `compute-validation-neighborhood-change` (NumPy's ratios, limma's test), `compute-diagnostics-contract` |
| Spatially variable genes | `app/compute/methods/spatial-genes.js`, `kernels/spatial-genes.js`, `numerics/programs/autocorrelation.js`, `diagnostics.js` (`geneRanking`), `landing.js` (`leadingGene`) | `numerics-autocorrelation` (the whole matrices), `compute-validation-spatial-genes` (squidpy), `compute-run-contract` |
| Niches | `app/compute/methods/niches.js`, `kernels/niches.js`, `numerics/programs/tissue-composition.js`, `numerics/programs/kmeans.js`, `diagnostics.js` (`nicheComposition`) | `numerics-tissue-composition` (every pair compared), `numerics-kmeans` (every distance made), `compute-validation-niches` (squidpy and scikit-learn) |
| Tissue neighbors | `app/compute/methods/tissue-neighbors.js`, `kernels/tissue-neighbors.js`, `numerics/programs/tissue-neighbors.js` | `numerics-tissue-neighbors`, `compute-validation-tissue-neighbors` (squidpy) |
