# Decision record: Compute, corrections for batches (Integration)

## At a glance

- **What it is.** The family Integration: Harmony (a latent space with the cells of a kind moved onto each other across
  batches), BBKNN (a neighbor graph with each cell's nearest cells in every batch) and ComBat (principal components of values with each gene's mean and spread evened out between batches); how the next
  steps take a correction; Carry over, which computes the old results again on it; batch mixing before and after; and
  the note where another field splits the cells as the batches do.
- **Where it lives.** `app/compute/methods/{harmony,bbknn,combat,batch-mixing}.js` and their `kernels/`, `kernels/batches.js`,
  `app/compute/{carry-over,batches-alike,landing}.js`; `numerics/programs/harmony.js`, `{set-search,balanced-lists,graph-trim}.js`,
  `combat-moments.js`, `combat-lines.js`, `pca-krylov.js` (a line a gene and batch). Tests:
  `compute-integration-contract`, `compute-carry-over-contract`, `compute-validation-{harmony,bbknn,combat,batch-mixing}`,
  `numerics-harmony`; browser `compute-integration.spec`, `compute-harmony.spec`, `compute-first-class-integration.spec`.
- **What binds it.** A correction becomes what Automatic reads, and one left to Automatic starts from what was there
  before any correction. The corrected matrix is never made. An old result never gives way to one carried over. Batch
  mixing refuses a graph corrected for batches.
- **Numbers now.** A run of Harmony is one more seed of harmonypy 2.1.0: on He it keeps as many of the nearest cells of
  harmonypy's seeds as they keep of one another. BBKNN's lists, weights and edges are bbknn 1.6.0's own with its exact
  search where every cell is compared, and hold 0.995 of its neighbors on He; ComBat's scales and shifts are scanpy
  1.12.6's to 5e-13.
- **Related.** The search in every batch: {doc}`04_neighbor_search`. PCA: {doc}`15_prepare_methods`. LISI:
  {doc}`20_quality_and_graph_tools`. What the methods do for a person: {doc}`../../h_analysis/14_compute_methods`.

(compute-record-integration)=
## Integration: Harmony, BBKNN, ComBat, what follows a correction, and how it is judged

### What it does now

#### What the next steps read

A correction's output says `mapped: 'replace'`: its landing makes it the data mapping's latent space or neighbor graph,
whatever was mapped, in the same step, so the Data mapping panel shows it and Undo brings back what was there. A
corrected latent space lets the mapped graph go unless that graph was computed from it; a corrected graph leaves the
latent space as it is. The next UMAP or clusters left to Automatic then make their neighbors on the corrected cells
first, as on any dataset with no graph.

An input that says `uncorrected: true` (a correction's own latent space) reads, left to Automatic, the mapped latent
space or, where that is a correction made here, what it was made from, back to the first that is none; so two methods
correct the same space and can be compared. No correction puts another out of date.

The expression is untouched: colors, tests and plots read the stored values after a correction as before it.

#### Harmony

One program, `harmony`, reads a latent space and each cell's batch in every field, and answers the corrected space. Its
steps are harmonypy 2's (Korsunsky et al. 2019, with the changes of Patikas et al. 2026), stated in full in
`scripts/lib/harmony_statement.py`: clusters of the cells' directions, soft shares that pull each cluster towards every
batch's part of the cells, a ridge regression of the original rows in each cluster, and again until the objective falls
by less than `epsilon_harmony`.

- **Tables by combination.** The sums an iteration needs are taken over the *combinations* of the fields' batches the
  cells have. The kernel counts them before the run (`crossed` in `kernels/batches.js`, as ComBat counts its strata),
  so fields nested in one another cost what the finest of them does.
- **A round in parallel.** harmonypy shuffles every cell and moves a twentieth at a time. Here each run of neighboring
  rows deals its own cells to the twenty blocks, by draws that are a function of the seed, the round and the run; so a
  worker needs no other's cells and the bytes do not depend on how many there are.
- **What a number means.** `batches` in the summary is the combinations; the record lists each field's batches with
  their cells and how far they moved, as a share of the spread of the space; `improvement_by_iteration` is what the stop
  is decided by. A batch none of whose cells has a finite row is not in the record.
- **Its price** is of `max_iter_harmony` iterations and says "up to".

#### BBKNN

The batch field gives each batch's cells in a row (`kernels/batches.js`), `set-search` finds every cell's nearest cells
in each batch ({doc}`04_neighbor_search`), `balanced-lists` joins a cell's lists by distance, the weights are UMAP's as
of any neighbors result, and `graph-trim` keeps an edge only where its weight is among the `trim` heaviest of both its
cells (ten times a cell's neighbors unless told). The record names the batches in `uns[<name>]['params']['bbknn']`, as
bbknn's own does, by which batch mixing knows a stored graph of its kind.

#### ComBat

Within one batch, and one combination of the fields kept (a *stratum*), ComBat's correction of a gene is a straight line:
`corrected = scale · value + shift`. So the dense corrected matrix, every cell by every gene, is two small tables:

1. `combat-moments` sums each gene's values and squares a stratum in one traversal of the matrix;
2. `combat-lines` solves the least squares on batches and fields kept, scales by the pooled variance, iterates each
   batch's priors to 1e-4 and writes the two tables;
3. PCA's program (`pca-krylov`) applies the line of its gene and batch to each value it reads. The shift enters the
   implicit centering, so a zero of the sparse matrix stays implicit and a pass costs what PCA's costs.

What is written is PCA's (`X_pca_combat`, `PCs_combat`, the record) with `varm['combat_scale']`, a column a batch, and
`varm['combat_shift']`, a column a stratum (`d1 & B cell`), NaN on the genes not used. The Python and R golden tests
rebuild the corrected values from the two tables an apply wrote, and hold the components to them.

#### Before and after, in one run

Batch mixing measures a second latent space beside the first (`compare_to`), by the same steps at the same options: the
columns `<batch>_lisi_before` and `<labels>_lisi_before`, both medians in the numbers and in the notification, and the
plot of both by cell type. Automatic compares only where the space measured is a corrected one, made here or known by its
name (`comparedLatentKey`). A graph corrected for batches is refused under Neighbors, one made here and one a file stores.

#### Carry over

`carriedOver` (`app/compute/carry-over.js`) says from the state alone what a correction put out of date, `carryRequests`
names each new result against the file, and the run dispatches ordinary actions as one group of the history. What is
carried: all that read the space the correction started from, directly or through another result, and, while the data
mapping names the correction, all that were left to Automatic and read something else than what the mapping names now.

A result is there already when one with its method, options and cells stands on what it would read (`equalOf`). Several
can: neighbors a person computed twice on the corrected space, or neighbors that stand in for the graph the file stores.
All of them count (`alike`), whichever of them what follows read, and the mapped one, else the last of every cell, serves
what is still to be made (`done`). Neighbors in place of a file's graph are of every cell, as that graph is, also where
the clusters that read it are of some.

A carried result is named by what the correction's name adds to that of what it corrected (`addedName`): `leiden_combat`
for `X_pca_combat`, of `X_pca` and of a `pca_2` numbered past the file's own alike. A press with nothing left to make says
why (`CarryPlan.nothing`), since the card of a correction's run outlasts what it offers.

The property held over mixtures of graphs stored, computed before and computed by hand, of clusters left to Automatic
and named, and of a carry stopped after its first result: after a carry a second look offers nothing, and no result that
was there is replaced.

Where a corrected space and a corrected graph are both mapped, the line above the Computed list offers the last one
computed that leaves anything to carry.

#### The batches match another field

An input that says `batches: true` is compared, before Run and in the run, with every other categorical field of the
cells that can have as many categories: where each category of one is exactly one of the other, no method can tell the two
apart (`batches-alike.js`). The form's line says "Batches match another field", its tip and the result's notes name the
field, and nothing is refused. Not compared: a field the run names itself, a field whose name says it is the sample, and
an ontology's term ids, which repeat another field by design. Compared and not said: a field whose every category holds the
name of its batch, as whole words ("D12", "D12_lung_atlas"), for it is the batches again. A batch named by a number or one
letter is no such name, since any category may hold it; and batches named by their condition ("treated 1") are said, since
there the condition is what goes. Donors nested in conditions raise nothing.

A refusal a person can bring about by an option has a few words for the status line beside its sentence
(`refusalLines`): "One batch only", "12 cells have no batch".

### Decisions and why

| Date | Decision | Why | Rejected |
| --- | --- | --- | --- |
| 2026-12-22 | A correction replaces the mapped latent space or graph | Mapped only where nothing was, a correction after a PCA, a UMAP and clusters would be ignored in silence | A question after each run; a switch in the form |
| 2026-12-22 | A correction left to Automatic starts from what was there before any | A second method, or a second run, would correct the corrected | The mapped space, whatever it is |
| 2026-12-22 | The dense ComBat matrix is neither made nor stored (owner) | It holds a value for every cell and gene, 8 GB for a million cells and 2,000 genes in float32; the tables hold the same | A layer; the expression replaced |
| 2026-12-22 | ComBat ends in components | What the next steps read is a latent space, and with no matrix kept a PCA could not follow by itself | ComBat and PCA as two steps |
| 2026-12-22 | Harmony is held to harmonypy in two steps: a statement in float64 numpy to harmonypy where its draws cannot matter, the program to the statement with its own draws; whole runs as one more seed | harmonypy's draws are its C++ library's, which nothing else can make, and its source is not read (GPL) | Agreement of whole runs alone, which would hide a wrong step |
| 2026-12-22 | Harmony's blocks are dealt within runs of rows, not over all cells | A shuffle of every cell is a step no worker can share, each round; the parts a block holds are the same | One shuffle a round |
| 2026-12-22 | Harmony counts as a batch the cells alike in every field | Ten donors on two chemistries are ten batches, not twelve | The sum of the fields' categories |
| 2026-12-22 | A batch of one cell is corrected by Harmony and noted | harmonypy does; its correction is held back by the penalty, and the cell's place is not to be relied on | A refusal, as BBKNN and ComBat have |
| 2026-12-22 | BBKNN is held to bbknn's exact search (`cKDTree`) | Its default (annoy) is approximate and misses many of the nearest cells | Agreement in distribution with the default |
| 2026-12-22 | A gene that never varies within the batches is set aside | In scanpy one such gene makes the iteration's change NaN, which ends it for every batch after one pass | scanpy's behaviour |
| 2026-12-22 | A field kept that repeats part of another is fitted once; one that follows the batches is refused | scanpy inverts a singular matrix in both cases; only the first has an answer | Both refused |
| 2026-12-22 | Batch mixing compares latent spaces only | Over BBKNN's graph the mixing is high by construction; a graph's before would be found another way than its after | LISI over graph distances (another method) |
| 2026-12-22 | Carry over is no action: it dispatches those a person would | A history, a session and a replay hold ordinary steps | One action that makes many results |
| 2026-12-22 | An old result never gives way to one carried | It is kept to be compared with; its name may be the one the new result would take | Replacing by name |
| 2026-12-22 | Whether something is carried is asked of all results alike, not of one that stands for them | With one, clusters carried on neighbors computed twice were offered again, and a second press replaced the new UMAP | One stand-in a graph |
| 2026-12-22 | Batch and condition alike is a note, not a refusal | Only the person knows whether what that field says may go | A refusal; silence |
| 2026-12-22 | A field that repeats the batches is told by its categories | Atlases join a sample's name with its study under any field name; four of the five sample datasets hold such a field, and a line that warns on each of them is read on none | A longer list of field names |

### Measurements that justify it

Harmony against harmonypy 2.1.0, by its float64 statement, on six planted sets (one to three fields, a fixed penalty, a
single cluster, more clusters than kinds, kinds only one batch holds), and the program against the statement with the
program's own draws, on those and on 5,000 cells each of Heart and He:

| What | Bar | Worst measured |
| --- | --- | --- |
| Statement: one correction from harmonypy's own shares of the cells | 1e-6 of the correction | 4.4e-7 |
| Statement: five iterations from harmonypy's starting clusters, all cells moved at once | 5e-5 of the correction | 1.5e-6 |
| Statement: the objective of each of those iterations | 1e-5 relative | 8.9e-6 |
| Program: the corrected cells | 1e-6 of the correction | 6.0e-8 |
| Program: iterations, and whether it settled | the same | the same |

A whole run is held as one more seed. On all of He (12 samples, 50 components, 100 clusters), corrected in the page and by
harmonypy at four seeds, from the page's own components:

| | harmonypy, among its seeds | The page, with them |
| --- | --- | --- |
| Iterations | 6 each | 6 |
| Share of a cell's 30 nearest cells kept (uncorrected: 0.46) | 0.926 to 0.944 | 0.934 to 0.944 |
| Median LISI of the samples, by harmonypy | 4.006 to 4.013 | 4.018 |
| Median LISI of the cell types, by harmonypy | 1.891 to 1.904 | 1.896 |

Another order of the cells is one more seed too, the draws going by a cell's place. On 5,000 cells of the heart by donor and
of the lung, corrected at eight seeds in the file's order and at eight in as many others, by the program and by harmonypy, two
runs keep on average 0.79 and 0.84 of each other's nearest cells, whichever of the four sets the two are of.

The page's own Batch mixing gives its space the same two medians, and each cell the same LISI (correlation above 0.9999).

BBKNN on He, against bbknn 1.6.0's exact search on the page's components, 3 neighbors in each of the 12 samples: 0.9955 of
its neighbors are found and 87% of the cells have every one of them; the page's own estimate says 0.9957. Where both hold a
neighbor its distance is the same to 1.2e-5.

ComBat against scanpy 1.12.6:

| What | Bar | Measured |
| --- | --- | --- |
| Each gene's scale and shift, 5 cases | 1e-6 relative | 1.1e-13 and 4.4e-13 |
| Passes of the iteration, each batch, 5 cases | the same | the same |
| Components, planted counts, two fields kept | PCA's own bars | subspace 0.9999992, neighbors 0.9987, variance 1.8e-8 |
| Components, Pancreas | PCA's own bars | subspace 1.0000000, neighbors 1.0000, variance 3.8e-11 |

ComBat moves a gene by one line a batch, the same in every cell type, so what differs from type to type between batches
stays. This is why the guide sends a person to Batch mixing before relying on any correction, with the sample where it
shows:

He (71,650 cells, 12 samples, 128 cell types; stored in priority order), the page's own 4,000 genes and 50 components, the
median cell's LISI of the samples and of the cell types:

| Space | Samples (of 12) | Cell types (of 128) |
| --- | --- | --- |
| Uncorrected components | 2.54 | 1.18 |
| ComBat | 2.12 | 1.29 |
| Harmony | 4.02 | 1.90 |
| ComBat, 5, 15 or 128 cell types kept | 2.00, 2.03, 2.35 | 1.22, 1.25, 1.10 |
| The file's scVI space | 4.33 | 2.07 |
| UMAP of the uncorrected components, of ComBat's, of BBKNN's graph | 3.21, 2.98, 4.01 | 1.30, 1.47, 1.75 |

A layout is no measure of a space: its row only sets BBKNN, which has no space to measure, beside the others.

These rest on no order of ours. The store was read with anndata, each value beside its own row, and corrected with scanpy
1.12.6: each of the 50 components of the page, uncorrected and corrected, is scanpy's cell by cell (correlation above
0.99999). harmonypy 2.1.0 then measured scanpy's own components and gives the first two rows again (2.54 and 1.18, 2.12 and
1.29). On the page's components and on the scVI space its value and the page's agree cell by cell (correlation above
0.9996). The page's search is approximate: in the uncorrected components it reached 0.999 of the neighbors and half the
cells differ by less than 10⁻⁶; in the scVI space it reached 0.987, and half differ by less than 0.001.

What a run takes there, from Run to the result in the page (Chromium, two workers, AMD EPYC 9745, the median of three):
PCA with its gene selection 25 s, ComBat 23 s, BBKNN with 3 in each batch 9 s, Batch mixing with its comparison 29 s.
Harmony, on six nodes of older Intel Xeons, took 10.6 to 12.7 s for its 6 iterations where the form said up to 15 s, and
BBKNN 14.6 to 19.6 s on the same nodes.

The comparison of batch mixing is a second search and a second index: 20,000 cells 4.4 s against 8.4 s, Kanemaru's
131,636 27.9 s against 54.5 s, 416 against 657 MB, neighbors included.

### Tried and reverted

- *The approximate walk of `neighbor-search` over each batch* for BBKNN: between batches it ends at cells near only
  their own batch ({doc}`04_neighbor_search`).
- *Carry over with one stand-in for a file's graph*, the mapped neighbors of the corrected space: once clusters had been
  carried on other neighbors they were offered for ever, and pressing again replaced them. Over 108 mixtures of what the
  old results read, 28 failed; none does now.
- *Neighbors in a file graph's place on the cells of their first reader*: clusters of every cell that came second then
  stood on neighbors of some.

### Known limits and open items

- What BBKNN did is judged by eye: no index here measures a graph's mixing before and after.
- How well a correction mixes the batches of a sample dataset is measured on one, He. The numbers of Kanemaru, Garcia and Suo are
  not stated here.
- On He, ComBat brings the samples no nearer. Which of the others gain from it is open.
- Harmony's options hold for every batch field alike; harmonypy takes one strength a field and one penalty a batch.
- ComBat's fields kept are categorical; scanpy takes numbers too. Fields that cross into tens of thousands of
  combinations hold the page's thread about 0.1 s before Run (52,947 planted).
- A price of a carry is that of the same runs on what is there now.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The family's declarations | `app/compute/methods/define-method.js` (`mapped`, `uncorrected`, `against`, `batches`, `refusalLines`, `answer`), `methods/shared.js` (`BATCH_REFUSALS`, `BATCH_REFUSAL_LINES`), `kernels/batches.js` | `compute-registry-contract`, `compute-integration-contract` |
| What the next steps read | `app/compute/landing.js`, `candidates.js` (`comparedLatentKey`), `resolve.js` | `compute-integration-contract` |
| Harmony | `app/compute/{methods,kernels}/harmony.js`, `kernels/batches.js` (`crossed`); `numerics/programs/harmony.js` | `compute-validation-harmony`, `numerics-harmony`, browser `compute-harmony.spec`; `scripts/generate-integration-reference.py`, `scripts/lib/harmony_statement.py` |
| BBKNN | `app/compute/{methods,kernels}/bbknn.js`; `numerics/programs/{set-search,balanced-lists,graph-trim}.js` | `compute-validation-bbknn`, `numerics-neighbors`; `scripts/generate-integration-reference.py` |
| ComBat | `app/compute/{methods,kernels}/combat.js`, `methods/components.js`; `numerics/programs/{combat-moments,combat-lines,pca-krylov}.js` | `compute-validation-combat`; `scripts/generate-integration-reference.py` |
| Before and after | `app/compute/{methods,kernels}/batch-mixing.js`, `diagnostics.js` | `compute-validation-batch-mixing`, `compute-integration-contract` |
| Carry over | `app/compute/carry-over.js`, `ui/carry-over.js`, `ui/computed-list.js` | `compute-carry-over-contract`; browser `compute-rows.spec`, `compute-integration.spec` |
| Batches that match another field | `app/compute/batches-alike.js`, `utils/field-names.js` (`namesTheSample`), `app/utils/field-roles.js` (`namesTermIds`), `ui/family-row.js` | `compute-integration-contract`, `field-roles`; browser `compute-status-line.spec` |
| First class | the golden generator's "Integration" branch, `scripts/generate-integration-fixtures.py` | browser `compute-first-class-integration.spec`; cellucid-python's `test_session_computed.py`, cellucid-r's `test-session-computed.R` |
