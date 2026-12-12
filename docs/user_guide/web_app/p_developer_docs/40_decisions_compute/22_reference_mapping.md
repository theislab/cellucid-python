# Decision record: Compute, reference mapping (`tl.ingest`)

## At a glance

- **What it is.** scanpy's `tl.ingest` in the browser: the open dataset's cells (the query) projected on a second
  dataset's principal components (the reference), labelled by a vote of their nearest reference cells with a
  confidence, and placed on the reference's embedding by UMAP's transform. It reads the reference beside the shown
  dataset by a reader of its own, with inputs from two datasets (sources), PCA that keeps its means, and a query phase
  of the neighbor search.
- **Where it lives.** `app/compute/reference.js`, `app/compute/methods/ingest.js`, `app/compute/kernels/ingest.js`,
  `app/compute/resolve.js` (`referenceOf`); `numerics/programs/pca-krylov.js` (`mode: 'project'`),
  `neighbor-search.js` (`queries`), `query-weights.js`, `label-vote.js`, `umap-layout.js` (`mode: 'transform'`). Tests:
  `compute-reference-contract`, `compute-validation-ingest`; browser `compute-ingest.spec`,
  `compute-first-class-reference.spec`.
- **What binds it.** A reference client is the page's in nothing (2026-12-07). The reference is a second source,
  planned by a resolver over it with the same rules (2026-12-08). At Automatic, PCA is made on the reference when no
  latent space it holds has loadings (2026-12-08). No price before the reference is open, and that is no refusal
  (2026-12-08). The neighbours left to Automatic are the reference graph's, and a run carries several labelings over
  one search (2026-12-10).
- **Numbers now.** On Pancreas split in two, label accuracy 0.919913 against scanpy's 0.920455 (every seed); scanpy's
  bar on Suo split by donor is 0.7109.
- **Related.** The search and its query phase: {doc}`04_neighbor_search`. PCA and its record:
  {doc}`15_prepare_methods`. The layout: {doc}`03_numeric_library`. The run's plans and prices:
  {doc}`11_run_queue_and_price`.

(compute-record-reference-mapping)=
## Reference mapping: the reference and its reader, sources, the projection, the query search, the weights and the vote, the transform, the method

Wave 4's second lane: scanpy's `tl.ingest` in the browser. The cells of the dataset open (the *query*) are projected
on a second dataset's principal components (the *reference*), labelled by their nearest reference cells with a
confidence, and placed on the reference's embedding by umap-learn's transform. It needed a second dataset read beside
the shown one by a reader of its own (the reference and its leases), a method whose inputs come from two datasets
(sources), PCA that keeps the numbers a projection needs and a projection mode, a query phase of the neighbour search,
the transform's weights and a label vote, a transform mode of the UMAP layout, and the method that chains them. It
stands on {ref}`compute-record-prepare` (PCA, its record), {ref}`compute-record-neighbors` (the search),
{ref}`compute-record-embeddings` (the layout) and {ref}`compute-record-run` (plans, prices, the run's stages). The
user guide's section is {ref}`compute-ingest`.

### What it does now

#### The reference and its reader

A method that maps the dataset open onto another names that other dataset as `dataset.open` names one: a sample, a
dataset of My datasets (a file or folder of this computer, a link, a sample, or a dataset a Cellucid server served), a
link, or a server's address. `app/compute/reference.js` (`createReferences`) resolves the name
(`resolveDatasetName`) and opens the reference through the page's own function for that kind of name
(`datasetNaming().readerSourceOf` in `app/ui/modules/dataset-open-action.js`: a sample's
`LocalDemoDataSource.readerSourceOf`, a link's `readerSourceOfLink`, a served dataset's `servedReaderSource` asked
of its server by `readerSourceOfServer`, a local file read again through its kept handle or picked). Every one of them
hands the reader one shape, a *reader source* (`ReaderSource`, `data/anndata-reader-client.js`), so a reference reads
every format the page reads and is refused in the page's words; there is no second opening path.

The reference is read by a reader of its own (`AnnDataReaderClient.open(…, {reference: {cellSubset}})`) that is the
page's in nothing: it neither clears nor writes the page's read activity log, never takes the next opening's cell
subset request, never reads or writes the host link memory, keeps its own request concurrency, never adopts or ends
the spare worker the page's next opening expects, tells no matrix-share listener, and says nothing in the page's
opening progress (a whole-read notice becomes one of its own notes). A client is a reference from its first opening
or never. Its reads, a file its host serves only whole included, count in one Transfers entry of its own, keyed
`reference:<url>` (`referenceTransferKey`) and labelled "Reference: <title>"; its worker is counted by the memory
budget under the label `reference` (`connectMemoryWorker(worker, {label})`), against the same allowance as the
page's readers. Nothing is capped.

A **lease** is one holder's hold on an open reference: a compute form while its row names the reference, a run from
its plan to its end. It carries the reference's identity (`{id, version, persists}`, by the page's own rule), its
digest, a frozen description read from metadata only (obs fields, mapping candidates, each slot's stored keys,
`uns['pca'|'neighbors'|'umap']['params']`), its adapter and reader. Holders of one reference (the same name, cells and
modality) share one reader; the last release closes it; a holder that stops waiting leaves the opening, and an
opening no holder waits for stops and closes the reader it had begun. `reference_cells` (a share or a count) opens a
uniform subsample of the reference; `reference_modality` one modality of a MuData (its launch default when empty). A
served dataset opens with the launch defaults its server states, a modality asked winning.

Waits on the person while a reference opens (a sign-in, the object of a file holding several, the browser's leave to
read a kept file) are the asking run's (`claimWaitsOnPerson`): the browser's leave is asked only in the person's own
run; an agent's run is refused `needs-person`. Once the reference is open, a sign-in its reads meet during a run is the
run's too: from its turn on, the run claims the reference's reader and the open dataset's (`run.js` `claimReads`), and
each reader passes its claims to the sign-in it asks for. Firefox and Safari keep no file handle, so a file the person picks for
a reference (the form's Pick…) is held for the tab (`references.hold`), checked against My datasets (its name, a
file's size).

#### Sources: a method that reads a reference

A method says it reads a reference in its declaration: the four options of `REFERENCE_OPTIONS` (`reference`, of the
option kind `dataset`; `reference_kind`, `reference_cells`, `reference_modality`) and inputs of `source:
'reference'`. Its action follows from that (`readsAnotherDataset`, `methodAction`): it opens links (`opensLinks`)
and asks about its download at the handler (`confirm: 'large-download'`); nothing names a method.

The plan stage opens the reference (`run.js` `leaseFor`): a link an agent names that the person has not seen in this
tab is asked about first, before anything is requested; then the lease is acquired with the dispatch's origin and
held to the dispatch's end. The reference's inputs are planned by a resolver over the reference
(`resolve.js` `referenceOf(lease)`, over `reference-source.js` `referenceStateOf`: its fields read lazily, its launch
defaults as its data mapping, its open cells, the page's expression transform), by exactly the rules of an input of
the dataset open, and merged into the open side's plan: the inputs (each `source: 'reference'`), `shape.reference`,
the notes and the bytes. The run fills every input through the source it names (`MethodPlan.sources`, `sourceOf`);
the price reads a pass's facts through its source (`matrixFactsOf`). What the reference lacks (its PCA) is planned on
the reference as plans with no step of their own (`MethodPlan.inner`), made there first on the run's ticket, stored in
the reference's computed store under the reference's own recipe key (`<digest>|cells:…|modality:…`), mounted on its
reader and read as a stored array; no chain link crosses two readers. Those results are kept for the dataset open
while the holder `mapped:<query id>` names them (a holder of kind `history`, `referenceHolder`), with the reference
results the history already reads (`refs.js` `referenceResultsOf`). An agent's run is asked about the reference's
download once the reference is open and its size known (`askReferenceDownload`: its reads and what `inner`
downloads; a file of this computer downloads nothing). Before the lease opens, a plan is partial (`requires`) and a
price is refused with its own code (`resolve.js` `PRICED_ONCE_OPEN`), which the method's row reads as no refusal: its
line says "Priced once open", the sentence behind its (i), and Run stays on; the run prices at its plan. One rule opens
a reference for a run and for a making alike (`run.js` `openReference`, which `leaseFor` and `make` call): a link the
person has not seen in this tab is asked about through the dispatcher's `confirmLink`, which asks an agent only.

**The reference's components at Automatic.** The first latent space of the reference (the one named, then the others)
whose decomposition is found (its maker's loadings: made in the run, computed, or stored under the maker's keys, as
scanpy's `X_pca` with `varm['PCs']`) is read; where none has one, PCA is made on the reference first (an inner plan:
highly variable genes, then PCA, priced and kept by its recipe under the reference's identity), whatever latent spaces
it stores. So every sample can be a reference: their launch latents (`scvi`, `scanvi`) hold no loadings. A latent
space named that holds none is refused `no-basis`. The method's requires sentence says it: "Computes PCA on the
reference first when it holds none."

**Made again from its recipe.** A result of a method that reads a reference is made again as any result is (a session
of recipes opened, a kept result evicted for room, a figure card's Make, an agent's `compute.make`): the making opens
the reference the recipe names (`reference`, `reference_kind`, `reference_cells`, `reference_modality`) by the run's
rule, reads the recipe's inputs of the reference with the reference's own resolver (`referenceSide`, one home for a
run and a making), makes there what the run made there first (a basis the reference lacks, found kept in the
reference's store or made), computes the result, and lets the reference go. A `compute.make` by an agent declares
`opensLinks`, so a making onto an unseen link is asked first; the person's own Make and a session's making act for the
person and are not asked, as their runs are not. Each input of the reference must read where the recipe read it (its
key, and the reference's identity in `from.file`); otherwise the making is refused ("its reference … is not the
dataset it read, which has changed since"). The holder a plan reads the reference through travels with the plan
(`sources.reference.lease`), so what a run makes on the reference first is kept by the plan's own holder in a run and in
a making alike.

An option of the reference's arrays (`labels`, `embedding`, `reference_pcs`) carries `source: 'reference'` too: the
option schema checks it against `context.reference`, and its action parameter carries no `x-array`, so a replay never
maps it as one of the open dataset's arrays.

#### The basis: PCA keeps its means, and projects

PCA's record (`uns['pca']`) keeps `mean` (each selected gene's mean the values were centred by, when centred) and
`std` (the divisor they were scaled by, when scaled; 1 for a gene that never varies, as `sc.pp.scale` divides it),
float32 on every gene of the axis, NaN outside the selection. scanpy's record keeps neither. `pca-krylov` gained
`mode: 'project'`: a stream's cells projected on given components (`basis`, genes × k, a gene the basis lacks a row of
0), centred by given means, the cells' own or none, scaled by given or own standard deviations, the scores summed in
ascending selected gene with the same implicit centring `XV − 1(μᵀV)` as the components' own. PCA's own cells
projected on its own loadings, means and stds are its scores bit for bit. Given numbers that cannot be used (a
loading or mean that is not finite, a divisor not finite or below 0) end a projection before any traversal, counted
(`givenUnusable`); a divisor of 0 divides by 1. A projection refuses Pearson residuals and groups.

#### The query search

`neighbor-search` takes `queries`: the latent's last rows are query cells, the rows before them the reference. The
reference's own search (finite check, locality order, forest, rounds, settle) runs over its rows alone as on a latent
of those rows; with no queries the program is what it was, byte for byte. The order tree records its splits (four
integers a reference cell: the two cells a split's plane lies between, and its children's split positions) and where
each cell lies in the order. Each query row follows the recorded splits to its leaf (`queryLeaves`: `query_leaves`,
`scripts/wasm-numerics/neighbors.c`) by the same arithmetic the cells were split by (a query equal to a reference cell
is on that cell's side of every plane). The queries are then put in the order of their leaves (`queryOrder`: a counting
sort, the queries in no leaf first, within a leaf in their own order), so queries walked one after another read the
same reference rows. Each then walks (`query`: `query_walk`): it evaluates its leaf and walks the reference's lists best
first (their first `max(2k − 1, 29)` columns), keeping the `kappaQuery = max(k, 24)` nearest and expanding a cell while
it is within `1 + ε` (ε 0.1) of the farthest kept. Ties go to the smaller cell and each query's walk is sequential, so
the result depends on the latent and the parameters alone: the rows are put back in the queries' own order
(`queryPlace`), and no walk reads what another writes, so the order of the walks changes the time alone. The placed rows
lie over the forest, dead before the first query is walked, where they fit, else in buffers of their own; the search
holds 16 bytes more a query for the order. Its recall is measured on 2,000 query rows against `exact_rows`, and
reported; under the bar (0.95 mean, 0.80 first percentile) the summary says so and the run is not refused. Under
33,500 query cells (`EXACT_BELOW_QUERIES`, `neighborProgramFor(cells, queries)`), at any reference size,
`neighbor-exact` searches each query against every reference row instead.

**How many neighbours.** Left to Automatic (`n_neighbors: null`), as many as the reference's graph records it was made
with (`n_neighbors` in the neighbors record of the graph its data mapping names, else of scanpy's `connectivities`),
else 15 (`kernels/ingest.js` `INGEST_NEIGHBORS`), as scanpy's ingest reads `uns['neighbors']['params']['n_neighbors']`.
The recipe keeps the number used, and the method's scanpy lines read the same record.

#### The weights and the vote

`numerics/umap-strength.js` is the one home of UMAP's membership strength: the bisection for a cell's scale `σ`
(`umapSigma`, to within 1e-5 of `log2(k)`, at most 64 evaluations, never under a caller's floor), the target and a
neighbour's strength in float32. The neighbour graph's `umap` kernel calls it for a cell's own neighbours, and
`QUERY_WEIGHTS` (`numerics/programs/query-weights.js`) for a transform, in umap-learn's `UMAP.transform` arithmetic: `ρ
= 0`, the sum from the second neighbour (umap-learn's loop starts at its second column), the floor a thousandth of the
mean of every distance of the run (float64 sums over fixed row ranges, added in their order), every neighbour weighted
`exp(−d/σ)`. It writes the weights aligned with the lists and the transform's graph (`indptr`, `indices`, `data`: the
reference's rows empty, a query row its weights over 0 nearest first), laid over the dead distances.

`LABEL_VOTE` (`numerics/programs/label-vote.js`) votes one labeling a step: each query cell's reference neighbours
vote, a neighbour of no category not voting. A run that carries several labelings chains one step a labeling over the
same lists and weights, so each labeling's labels and confidence are those a run carrying it alone makes, bit for bit. The vote is uniform by default, as scanpy's (`mode()[0]`: the most
votes, equal counts to the smaller code); `weigh: 'membership'` weighs each vote by its `QUERY_WEIGHTS` weight. The
confidence is the winner's share of the votes cast (of the weight, weighed), float32. A cell with no vote has code −1
and confidence NaN.

#### The placement: UMAP's transform

`umap-layout` gained `mode: 'transform'` with `fixed` (the reference's cells, the first rows, their rows of the graph
empty). `start` holds the reference's embedding alone, as the file stores it, and is not stretched: the reference's
rows of the output are the start's bytes, and the curve `a`, `b` acts on the scale the embedding was made at. The curve
is read from the record the UMAP method names for the embedding's key (`methods/umap.js` `umapRecordKeys`: `X_umap`'s is
`umap`, `X_umap_3d`'s `umap_3d`, `X_umap_2`'s `umap_2`, and a record under the embedding's own key, as a key given
makes), the first that keeps both `a` and `b`; with none (another method's embedding, a UMAP whose record was not kept)
the transform places with umap-learn's default curve (spread 1, `min_dist` 0.5). A query
cell starts at its neighbours' positions weighted by their weights (`init_graph_transform`), or at a neighbour of
weight exactly 1; a neighbour with no place adds nothing, and a cell with none left has no place. The epochs move query
cells only: a firing pulls its cell once (the fixed end does not move) and its pushes come from reference cells only,
at `TRANSFORM_ALPHA` 0.25 (umap-learn's `initial_alpha / 4`), for `TRANSFORM_EPOCHS` 100 at every size. A query cell's
place is therefore a function of its own entries and the reference; no query cell moves another.

#### The method `ingest`

`compute.ingest` ("Reference mapping", family `reference`; `app/compute/methods/ingest.js`, kernel
`app/compute/kernels/ingest.js`) chains: the reference's loadings gathered in the query's gene order
(`rows-gather`, new in `latent-columns.js`); the reference projected (its totals, its loadings in its own order,
`pca-krylov` `project` centred by its own means); where the query is centred or scaled by the reference's, those
moments gathered in the query's gene order; the query projected (`center`: `own`, the default, or `given`; `none` for
a basis of no centring); both stacked (`latent-stack`, new); the search (exact under 33,500 queries, else the walk of
`querySearchParams` with the run's seed); `query-weights`, a `label-vote` a labeling carried and the `umap-layout`
transform. **Labels carried** is a list of the reference's labelings (option and input kind `labelings`; Automatic one,
the reference's cell types else its clusters; `false` none); each is an instance of the input (`labels.0`, `labels.1`,
…) and of the outputs `labels` and `confidence` (`each: {list: 'labels'}`), so the plan, the price, the recipe and the
fills read each as a labeling. Its summary's label numbers (`voted`, `unlabelled`, `votes_tied`, `confidence_mean`,
`share_under_half`) are lists, a value a labeling in its order. It writes each
label under the reference's key with `<labels>_confidence` beside it (the confidence's key follows its label's,
whatever number or name the label took: `cell_type_2_confidence`, `cell_type_mapped_confidence`; a set's key may
follow another output's with an ending, `{follows: 'labels', ending: '_confidence'}` in `define-method.js`, instance by
instance where both are written once a labeling), the
projection as `X_pca`, the placement under the
reference embedding's key and `uns['ingest']` (the parameters, the reference's public identity, the basis and its
genes, the search and its recall, the keys carried, and two 64 × 64 grids of the reference's and the query's density
on the embedding's first two axes). Genes are matched by id (an Ensembl version suffix left out) or by name,
upper-cased, whichever shares more of the basis (a tie the ids'); a key held twice on either side drops every gene
under it. Each side's values follow PCA's rule (log1p of counts at the Expression values target, else as stored); the
reference's are those its record names, else inferred from its matrix (`assumed`, said in a note). Its diagnostics
are `confidence` (a box of every cell's confidence by label, of the labeling its `labeling` pick names where several
were carried, `marks: 'cells'`) and `placement` (the record's grids as
shares of each side's cells, a pick between them, `marks: 'cells'` and `rows: 'cells'`: a bin of 4,096 may hold one
cell and the bins' edges are the cells' extremes, so under names and summaries only its picture is refused and its
table is left out of `compute.result`'s tables). Refusals: `no-basis`, `no-shared-genes`,
`pearson`, `no-labels-no-embedding`, `embedding-dims`, `no-cells`; the reference registry and the run refuse an
unknown or unreachable reference and what needs the person.

#### Held first-class, in the golden, and told to the agents

The first-class matrix (`tests/browser/helpers/compute-first-class.mjs`) gains five rows on a fixture of their own
(`tests/browser/fixtures/compute-reference-first-class.h5ad`, made by `scripts/generate-reference-fixtures.py`): 400
cells mapped by scanpy's `tl.ingest` onto 400 other cells of the same planted model (`compute-reference.h5ad`, with
scanpy's PCA and its loadings, and its UMAP), named by its link. Each element the mapping writes is walked against the
file's own twin, scanpy's: the labels as a clustering, their confidence as numbers of the cells, the projection as a
latent space, the placement as an embedding, the record and its placement diagnostic; each taken back and brought
again, read again after a subsample, reopened from a session with its values and from its recipe alone (which opens the
reference again), saved as AnnData, read by anndata and applied by cellucid-python and cellucid-r. The golden history's
branch "Quality" ends with the T and NK cells mapped onto a planted reference under the name `mapped`
(`cell_type_mapped`, `cell_type_mapped_confidence`, `X_pca_mapped`, `X_umap_mapped`, `ingest_mapped`): under the
reference's own keys the result would take `X_umap_2` and replace that branch's UMAP there, which its apply rows do not
model. The agents' instructions say how a reference is named (as Open names a dataset) and what its confidence is.

### Decisions and why

#### The reference

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | One function per kind of name, shared with the page's opening; one `ReaderSource` shape | A reference then reads every format the page reads and is refused in its words; a second opening path would drift | A reference opener of its own |
| 2026-12-07 | A reference client is the page's in nothing, by one flag fixed at its first opening | The page's opening state (activity, next cells, link memory, spare worker, progress) must not move when a computation reads another dataset; a client that could turn into a reference later could be turned by accident | A flag per call |
| 2026-12-07 | Its own Transfers key, `reference:<url>` | Keyed by the bare URL it would restart the page's entry of the same file, and the two readers' totals would overwrite each other | The URL |
| 2026-12-08 | The reference's source maker begins its Transfers entry and keys every whole download (`TransferCounting`, `wholeFileOf`'s `transferKey`) | The download is the first byte read, made while the source is made, and the log counts only into an entry that exists | Beginning the entry after the source is made (it dropped the download's bytes) |
| 2026-12-08 | A served dataset is a reference: its server asked again (`readerSourceOfServer`), never through the page's connection | The page's `RemoteDataSource` holds one connection and one open store, the page's; a reference read through it would replace or close the page's dataset | Refusing a served dataset |
| 2026-12-08 | The server's launch defaults are the reference's | A served dataset states which matrix, latent and modality it is read with; without them a reference would read it otherwise than the page does | The file's own `uns['cellucid']` alone |
| 2026-12-07 | A file picked in Firefox or Safari is held for the tab, checked against My datasets (LD Q-B6) | Those browsers keep no file handle; checking the name and size keeps a pick of the wrong file from being read as the listed one | Keeping nothing (a pick for every run) |
| 2026-12-07 | `reference_cells` offered, every cell by default; a share never costs more than a larger share (LD Q-B12) | Fewer reference cells read and compute less; the share rule holds by the price's existing share check over the new parts | No share |

#### Sources

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-08 | The reference is a second source, planned by a resolver over it with the same rules | An input of the reference is found, refused and priced as any input; one fill code | A second resolver of its own kind |
| 2026-12-08 | What a reference lacks is made there as plans with no step (`inner`), kept by recipe under the reference's identity and held by `mapped:<query id>` (LD W4-Q2) | A second mapping onto the same reference reuses its PCA; no step of the dataset open's history is about another dataset; no chain link crosses two readers | A step in the query's history; mapping through a shared latent of the same name |
| 2026-12-08 | Link confirmation and the download question derived from a `dataset` option, in `methodAction` | Generic: no special case keyed to one method | A method part declared by the method (`opensLinks` on its definition) |
| 2026-12-08 | `main.js` makes the registry and hands it to `installCompute` | `app/compute/` (layer 2) may not import `app/ui/` (layer 3) | Compute building it |
| 2026-12-08 | No price before the reference is open, and that is no refusal: "Priced once open", Run on (LD 29 Q2) | The plan opens it; a price that opened references would download for an estimate; a link reference opens only when its method runs, so a refused price must not turn Run off | Opening for a price; reading the missing price as a refusal (Run off for every link) |
| 2026-12-08 | At Automatic, PCA is made on the reference when no latent space it holds has loadings, whatever latents it stores (LD 29 Q1) | W4-Q2: "its stored loadings when it has them, otherwise a PCA computed on the reference"; every sample stores a latent with no loadings and was refused `no-basis` | Refusing a reference whose latents hold no loadings |
| 2026-12-08 | A result made again opens its reference by the run's one rule (`openReference`), planned by the run's resolver (`referenceSide`); an agent's making asks about an unseen link (LD 30) | One home for a run and a making; a making that opened no reference planned every input against the dataset open | A making's own opening; never asking an agent's making |
| 2026-12-08 | A reference that changed since is refused for a making | A result made again must be the same values; running the step again on the new version is a replay, which says the version changed | Making it from the new version |

#### The basis and the projection

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | PCA's record keeps `mean` and `std` (LD Q-B2) | A projection onto the components needs the numbers they were made with, and a reference read again may not give the same ones; they are the program's own moments. PCA's fingerprint moved, and with it scrublet's (its kernel imports `pca-krylov`): kept results of both are made again once | Recomputing the moments at projection time; float64 in the record |
| 2026-12-07 | `pca-krylov`'s `mode: 'project'`, one program for components and projections | The reference's scores and the query's are the same per-cell sums with the same centring, so the reference projected on its own PCA is its scores bit for bit | A second program kept equal by hand |
| 2026-12-07 | The query centred by its own means by default; the reference's an option (`center: 'reference'`) (LD 7) | S3: the query's means beat the reference's by 0.0034 at Suo and 0.0028 at Pancreas, against scanpy's seed spread of 0.0003 and 0.0006; the reference's means missed scanpy's lowest of five seeds on both | The reference's means by default (the design note's first proposal) |
| 2026-12-08 | The reference is projected in every run, never read from its stored `X_pca` (LD 28) | Both sides are one program's arithmetic, so a query that is the reference lands on it to the bit, and the reference's means are that projection's moments; S3's chain projected both sides too (about 1.4 s at Suo for the reference) | Stored scores where the matrix is not read: an input the defaults never read is refused by the method contract |
| 2026-12-07 | `var['means']` is never read | scanpy's `var['means']` is the gene selection's mean, not PCA's centre | Reading it as the centre |
| 2026-12-07 | Pearson-residual components refused (LD Q-B8) | Their projection needs the reference's gene totals and θ, which a query does not hold | Residuals of the query's own totals |
| 2026-12-08 | Genes matched by id or by name, whichever shares more; a key held twice drops its genes | Datasets of one organism name genes by Ensembl id or by symbol; a duplicated key cannot be placed, and keeping the first would be a silent choice | scanpy's rule (the same genes in the same order) |

#### The search

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | One program: `neighbor-search` takes `queries`, a count of trailing rows | The reference's lists, order tree and recall are the self search's own phases; a range would leave rows that are neither | A `query-search` program (a copy of eight phases); a range `[q0, q1)` |
| 2026-12-07 | The walk starts at the leaf of the order tree a query falls in, by the recorded splits (LD Q-B5) | A query equal to a reference cell reaches its leaf and finds it first at distance 0; no second tree | A tree of its own for the queries (S3's prototype: 0.5 s at Suo) |
| 2026-12-07 | `max(2k − 1, 29)` columns walked | At k 5, lists of 9 columns gave a mean recall of 0.73 to 0.81 at any breadth (Suo); 29 gave 0.987 / P1 0.80 | `2k − 1` alone |
| 2026-12-08 | `kappaQuery = max(k, 24)` (LD 7, F3) | The smallest breadth that meets the bar with margin at Suo and Pancreas: κ 15 to 22 keep the first percentile at exactly 0.800; κ 24 is the first at 0.867 | κ 15 (no margin); κ 30 = 2k (the same first percentile, about 0.8 s more) |
| 2026-12-07 | ε 0.1 | pynndescent's default; ε 0.3 at κ 15 reached 0.989 / 0.867 in 3.5 times the time, and a wider κ buys the same recall for less | ε 0.2 or 0.3 |
| 2026-12-08 | The exact search under 37,500 query cells, at any reference size (LD 7, F4) | The walk costs the reference's own search and a little a query; the exact search a pair: they cross at a count of queries (Firefox, the slowest engine, at about 37,600 at Suo's reference); one number for every engine because which program runs changes the result | `n_ref · n_query` (S3's 31 M guess); a size of the reference too |
| 2026-12-09 | The queries walked in the order of their leaves, and the exact search under 33,500 query cells (in place of 37,500) | Queries walked one after another then read the same reference rows: the walk at Suo's halves takes 2.0 to 2.1 s in place of 4.0 (shared, 8 workers) and 3.0 to 3.1 in place of 5.7 (handed, 6), the same bytes. The crossing with the exact search fell with it, in Firefox (the slowest engine) from about 35,700 queries to 33,800, rounded down to 500 by the rule of 2026-12-08 | The queries in their own order; a sort by a space-filling curve of the query rows (a second order beside the one the tree's leaves already give) |
| 2026-12-10 | The transform's curve is read from the record the UMAP method's keys rule names for the embedding's key | A placement on a second UMAP took the first one's curve from `uns['umap']` | Always `uns['umap']` |
| 2026-12-10 | The neighbours left to Automatic are the reference graph's recorded `n_neighbors`, else 15 | scanpy's ingest reads the reference's graph record; a reference made with 30 neighbours was mapped with 15 | A fixed 15 |
| 2026-12-10 | The ingest reference's five seeds set umap-learn's `transform_seed` | scanpy's `Ingest` leaves it at 42 whatever the `random_state`, so five seeds were one placement and the bar was one draw | One seed |
| 2026-12-07 | Under the recall bar the summary says so; the run is not refused | As the self search | A refusal |

#### The weights and the vote

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | `umap-strength.js` beside `perplexity.js`, called by both graph programs | The self graph and the transform differ only in `ρ`, the first neighbour summed and the floor, each a caller's argument | A copy of the bisection |
| 2026-12-07 | `σ` from the second neighbour, `ρ = 0`, the floor from every distance | umap-learn's transform arithmetic; the weights are then umap-learn's (below) | Summing every neighbour (another `σ`) |
| 2026-12-08 | `QUERY_WEIGHTS` writes the transform's graph, its columns laid over the dead distances (LD 13) | It holds every number the graph needs; no further pass and no copy program; 16.8 MB of the 86 MB saved at Suo | A program between the two; a pointer array built on the page |
| 2026-12-07 | The uniform vote by default (LD Q-B1) | S3: the membership-weighted vote was no better on Suo or Pancreas | Membership by default |
| 2026-12-08 | Confidence = the winner's share of the vote it won by (LD 13) | What a person reads beside the label; under the uniform vote a share of the `k` neighbours that carry a label (a reference cell with none casts no vote) | A share of membership weight under a uniform vote |
| 2026-12-08 | One carried labeling a run (LD 27 Q2) | No input kind reads several labelings of one dataset; a second labeling is a second run, which reuses the kept basis | A list of labelings in one run (an open item) |
| 2026-12-10 | A list of labelings a run, one search and one weighting, a vote a labeling | Cell types at two levels are carried by one mapping; the search and the placement, the run's cost, are made once. An input kind `labelings` planned as one labeling input a key keeps every reader of a labeling (the fill, the price, the data guard, the recipe) unchanged; one `label-vote` step a labeling keeps each bit for bit its run alone | One labeling a run, a second labeling a second run; a vote program over several codes arrays at once |
| 2026-12-10 | The summary's label numbers renamed to lists (`voted`, `votes_tied`) | A summary key has one type across methods, and `labelled` and `tied` are integers of other methods | A summary per labeling under its own key |

#### The transform

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | A mode of `umap-layout` (`{mode: 'transform', fixed}`) | One home for UMAP's forces and schedule; every layout and `umap` kernel example kept its digests | A second program copying the epoch loop |
| 2026-12-07 | No stretch, one pull, pushes from the reference, α / 4 (S3 F2) | umap-learn's transform on all three; the layout kernel used unchanged placed worse than its own start (Suo labels 0.708 at the start, 0.668 after 100 epochs), each of the three a cause | The layout kernel as it is |
| 2026-12-07 | `start` holds the fixed rows only, `fixed` a parameter checked against it | A start of the wrong length is refused by name rather than read as another split | `fixed` read off the start's length (a full-length start would fix every row) |
| 2026-12-07 | 100 epochs at every size (LD Q-B4, LD 8) | 100 placed as well as 30 or better at both sizes (Pancreas +0.003 labels, Suo +0.0007), and at Suo better than scanpy's own 30; one count is one less rule | umap-learn's 30 above 10,000 query cells |

#### The method

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-08 | scanpy's keys: the label under the reference's key, `X_pca`, the placement under the reference embedding's key (LD Q-B9); `<labels>_confidence` beside | scanpy and its readers find a mapped result where they expect it; one set of keys, numbered together on a dataset holding any | Keys of Cellucid's own |
| 2026-12-08 | The confidence's key follows its label's key (LD 30) | `cell_type_2_confidence` beside `cell_type_2` reads as the label's; the second label's number had landed after `_confidence` | Numbering each key alone |
| 2026-12-07 | The density grids in `uns['ingest']` (LD Q-B11) | The placement's diagnostic reads them from the result alone, and a saved copy keeps them | Computing them when the plot is drawn |
| 2026-12-08 | The label bar on Pancreas is scanpy's vote over the exact neighbours of its own projection, scanpy's five seeds beside; the placement keeps scanpy's lowest of five seeds (LD 27 Q3) | scanpy's five seeds agree here, and its approximate lists (recall 0.991) differ from the exact ones on one cell, which they label right by chance; ours equals the exact-list vote to the cell | scanpy's lowest seed as the label bar (missed by that one cell) |
| 2026-12-07 | The exact small case reworded (LD Q-B3) | A query equal to the reference gets the reference's own neighbour vote (itself among its neighbours) and lands within the transform's tolerance of its own place; "every label kept" is not what scanpy does either | Every label kept |

### Measurements that justify it

Every number is from this machine (10 cores, 16 GB, shared with other work); loads are the one-minute average.

**scanpy's ingest, the bar** (S3, scanpy 1.11.5, Suo split by donor into 281,099 reference and 280,848 query cells,
Pancreas by a hash of the position into 1,848 and 1,848). Suo, one run (load 3.8–10.3, peak 4.89 GiB): accuracy
0.7109; ingest 82.5 s (projection 3.9 s, neighbours 11.5 s, labels 15.3 s, UMAP transform 47.8 s) after the
reference's neighbours (35.2 s) and UMAP (171.8 s). Five seeds: Suo 0.7107–0.7110 (spread 0.0003), Pancreas
0.9096–0.9102 (0.0006). S3's prototype chain: Suo 0.7089 centred by the reference's means and 0.7123 by the query's;
Pancreas 0.9085 and 0.9113.

**The projection** (BN1, Node, the matrix in memory, 8 members, median of 3, load 6.5–9.2). The Suo query over the
reference's 4,000 genes and 50 components: shared 345 ms (given centre, by cells), 482 ms (given, by genes), 585 ms
(own, by cells: two traversals), 620 ms (own, by genes: one); handed 581, 570, 1,074 and 790 ms. One member: 2.2 to
4.3 s. Reference PCA 13.0 s shared, 16.7 s handed. The reference's own cells projected are its PCA scores bit for bit
on both transports; the shift between the query's own means and the reference's has norm 1.967. Pancreas: 25 to 50 ms.

**The search** (BN2, Chromium, alone, three runs, k 15, the query's own means). Suo: the reference's own search at k
29 3.93–4.18 s shared (8 workers), 5.49–5.98 s handed (6 workers); the queries (κ 24) 7.65–7.98 s shared, of which the
walk 3.93–4.11 s, and 11.08–12.64 s handed; recall 0.9861 mean / 0.867 first percentile (the reference's means 0.9863
/ 0.867); load 7.3–18.3. κ 30 side by side: 9.13–9.93 s, recall 0.9885 / 0.867. The breadth (Node, recall the data's):
at k 15 and 29 columns, κ 15 to 22 gave 0.977–0.985 / 0.800, κ 24 0.986 / 0.867, κ 30 0.989 / 0.867. Pancreas: 0.998 /
0.93 at κ 15–18, 0.998 / 1.0 from κ 20. The exact line, each engine's page, Suo's reference against its query cells
(medians of 3, walk / exact): 1,000 queries 3,856 / 393 ms (Chromium); 32,000 5,193 / 4,776 (Chromium), 6,447 / 5,509
(Firefox); 36,000 5,676 / 5,379 and 40,000 5,802 / 6,257 (Firefox); 64,000 5,807 / 8,671 (Chromium). Smaller references
differ by tens of milliseconds near the line. The exact search of queries runs at 0.5–0.6 ns a pair at Suo's
reference.

**The queries in leaf order** (2026-12-09, Chromium, alone, three runs each, load 7.9 to 9.0; Suo's 281,099 reference cells
against 280,848 query cells, 50 columns, k 15, κ 24):

| | Before, shared (8) | After, shared (8) | Before, handed (6) | After, handed (6) |
| --- | --- | --- | --- | --- |
| The walk (`query`) | 3,976–4,011 ms | 2,028–2,105 ms | 5,691–5,722 ms | 3,017–3,078 ms |
| The leaves, the order, the placement | (in the walk) | 72–75, 3.3–3.5, 4.4–4.8 ms | (in the walk) | 144–157, 4.3–4.7, 15.0–15.4 ms |
| The whole search | 7,799–7,936 ms | 5,947–6,095 ms | 11,275–11,412 ms | 9,057–9,104 ms |

Every example's bytes are the same before and after (297 of 297 digests), and Suo's recall to the last digit (0.98613 mean,
0.86667 first percentile). The rates stated from these runs (one worker's ns a count, shared / handed): `query` 1.7 / 1.9
(3.3 / 3.9 before), `queryLeaves` 3 / 4.7, `queryOrder` 6.2 / 8, `queryPlace` 8.3 / 22. The count of queries from which the
exact search is dearer, before and after: Firefox 35,691 and 33,807 (load 8.6–12.1, 8.2–9.8), Chromium 34,678 and 31,455
(9–16, 12.7–20.6). The same code measured about 37,600 in Firefox on 2026-12-08: about 2,000 queries of noise between
sessions, and each pair here ran back to back. Between 33,500 and 37,500 queries the two programs are within 5 % of each
other in both engines.

**The weights and the vote** (BN3). The split of `umap-strength.js` moved no byte: 41 of 41 example digests the same,
and the `umap` kernel's time the same (medians 2,068 and 2,065 ms on Suo-sized lists). Against umap-learn's own
transform graph (scanpy 1.11.5, umap-learn 0.5.12): Pancreas 24,003 of 27,720 weights the same bits, every one within
4 float32 steps; Suo 3,367,091 of 4,212,720 the same bits, 96.4 % within one step, the farthest 1.5e-6 absolute: the
bisection's own tolerance, met a step apart where the distances differ in their last bits. The vote on the same
neighbours is scanpy's for every cell: Pancreas 1,848 of 1,848 (9 ties), Suo 280,848 of 280,848 (7,147 ties); accuracy
Pancreas 0.9102, Suo 0.7117 (scanpy's lowest of five seeds 0.7107); membership-weighted 0.9107 and 0.7128. Confidence
(uniform share): Suo median 0.80, tenth percentile 0.467; Pancreas 0.933 and 0.600. Time at Suo on 8 workers (load
7.4–7.6): `QUERY_WEIGHTS` 350–411 ms shared, 337–434 ms handed; the uniform vote 11–20 ms and 13–25 ms; arenas 69.7 MB
and 20.3 MB shared (693 MB and 162 MB handed: each member a copy).

**The transform** (BN4, Node, load 22–34, so the times are upper bounds). Quality by S3's two measures: the label of
each query cell by its 15 nearest reference cells on the 2-D embedding (`labels`), and the share of its 15 nearest
in PC space that stay among its 15 nearest on the embedding (`kept`); each against the embedding's own ceiling.

| | Pancreas labels (ceiling 0.9058) | Pancreas kept (ceiling 0.2813) | Suo labels (ceiling 0.8644) |
| --- | --- | --- | --- |
| The stored embedding of the query cells | 0.9107 | 0.2844 | 0.8430 |
| The start (ours equals umap-learn's to 5e-7 and 7e-7) | 0.8837 | 0.2834 | 0.7000 |
| Ours, 30 epochs (five seeds) | 0.8966 | 0.3032 | 0.7041 |
| umap-learn, 30 epochs (five seeds) | 0.8944 | 0.3015 | 0.7040 |
| Ours, 100 epochs (five seeds) | 0.8992 | 0.3082 | 0.7048 |
| umap-learn, 100 epochs (five seeds) | 0.8994 | 0.3074 | 0.7049 |

Suo's stored UMAP is scANVI's, not one made from these neighbours, so its `kept` (ceiling 0.0088) is noise and only
its labels are compared. Every seed of ours at 100 epochs is at or above every seed at 30. On the fixture
`graph-reference.json` the layout kernel used unchanged keeps 0.287 after 30 epochs and 0.304 after 100, under its
start's 0.311; the transform mode keeps 0.352 and 0.365, umap-learn's layout of every cell 0.365. Time at Suo, 8
threads: 100 epochs 6.2–6.9 s shared (8.7–9.2 s handed; S3 alone: 3.1–3.3 s shared, 7.8–8.5 s handed), 214.9 million
firings, 47.3 MB of arena; umap-learn took 106 s for 100 epochs at 4.4 GB.

**The method** (BM1). Pancreas split in two, scanpy's own `seurat` 2,000 genes and ARPACK PCA of 50 components, the
stored `X_umap` (`scripts/generate-ingest-reference.py`, `tests/fixtures/compute/ingest-reference/`):

| | Ours (the query's means, exact search, the reference projected in the run) | scanpy 1.11.5, the lowest of five seeds | scanpy's vote over exact lists | The reference's ceiling |
| --- | --- | --- | --- | --- |
| Label accuracy | 0.919913 | 0.920455 (every seed) | 0.919913 | — |
| Neighbourhood kept on the placement | 0.329185 | 0.326118 (to 0.329401) | — | 0.294517 |
| Labels around each placed cell | 0.911255 | 0.904221 (to 0.910173) | — | 0.899351 |

Earlier ({doc}`ledger`): 0.328824 and 0.907468 at every seed, when the five seeds placed the cells alike.

Centred by the reference's means: accuracy 0.919913. Planned and run as the page runs it, onto a reference storing
scanpy's components the labels, confidence, projection and placement equal the kernel's on what the plan hands it, to
the byte; onto a reference with none, gene selection and PCA are made on it first and the labels equal the kernel's
on the loadings made (accuracy 0.9167 on Cellucid's own components). **The exact case** (a query that is the
reference: 300 planted cells and Pancreas's first 1,000): each cell's first neighbour in the run's exact search is
itself at distance 0, every label equals an independent count of its neighbours' votes, and on Pancreas (15
neighbours, 100 epochs) the median cell moves 0.384 from its own place, under the median distance from a cell to its
15th neighbour on the embedding (0.692): it lands among its own neighbours (farthest 2.44; 90th percentile 0.68, 99th
1.12). That is the transform's tolerance the exact case is held to. At Suo, the parts this chain runs: S3's whole
chain about 28 s shared and 39 s handed in Node (gene selection, PCA, projection, the reference's graph, the search,
labels, 100 epochs); the browser's whole run at Suo is the scale row's. The agents' tool `compute_ingest` was 2,635
characters at wave 4's end (the Compute tools 58,351 with it, the ceiling; {ref}`compute-record-pictures-cards`); the
neighbours left to Automatic and the list of labelings have added 183 to the Compute tools since. Earlier
({doc}`ledger`): 2,629 and 58,315 when the method was built, before wave 4's last tools and fixes.

**A sample as the reference** (the Pancreas pair, end to end): a reference storing scanpy's `X_pca` with
`varm['PCs']` beside an `X_scVI` reads scanpy's components (the kernel's numbers to the byte); one storing an `X_pca`
with no loadings and an `X_scVI` has PCA made first (accuracy 0.9167, the kernel's labels on the loadings made).

### Tried and reverted

- **The layout kernel as the transform** (S3's stand-in): it stretched the start, pulled both ends and pushed from
  every vertex at the full rate, and placed worse than its own start on both datasets. The transform mode takes
  umap-learn's three rules.
- **A tree of the queries' own for the start** (S3: 4 trees at κ 15 and 14 columns, 0.942 / 0.667): the columns
  walked matter more than the start; the order tree already built is the start.
- **The walk at `2k − 1` columns for every k**: it fails the bar under k 15.
- **κ = 2k = 30**: the same first percentile as κ 24 at Suo, for about 0.8 s more.
- **Beginning the reference's Transfers entry after its source is made**: a whole download happens while the source
  is made, and its bytes were dropped.
- **Opening a served reference through the page's server connection**: it would replace or close the page's dataset.
- **Placing the planted exact case "near its own place" with a bound**: a planted embedding is no layout of the cells'
  projection, so the bound is held on Pancreas's stored UMAP only.
- **The ingest generator in the datasets environment**, while `compute-references` held pynndescent 0.7.0, which
  breaks scanpy 1.11.5's `Ingest` (the index's `n_search_trees` unset). The environment now pins umap-learn 0.5.12 and
  pynndescent 0.6.0, the versions scanpy 1.11.5 reads, and every reference generator runs there
  (`scripts/compute-references.lock`).
- **A first test of the two-neighbour weight** expected the scale search to run out; it converges, at a `σ` about 10⁵
  times the distance. Only a row of one neighbour runs out.

### Known limits and open items

- **One carried labeling a run.** Carrying several (cell type and its coarse level) takes a run each; the second
  reuses the kept basis but searches and votes again. The fix is an input kind "a list of labelings", one `codes`
  array a labeling, one vote a labeling over the same lists.
- **The reference's colours are not carried** (`carried-colors.js` reads the page's views).
- **The query's projection streams every gene of its matrix**: the basis's genes are a gather's rows, not a gene
  selection of the plan. A stream of the shared genes alone is a follow-up, to be measured at Suo.
- **The walk is about half the search at Suo** (about 4 s of 8 s shared, 14 µs a query, about 1,170 distances each),
  mostly memory reads scattered over a 56 MB latent and 34 MB of lists. Walking the queries in the order of the leaves
  they fall in would have neighbouring queries read the same rows; it changes no result, only the time.
- **The projection's new phases are priced at the rates of their nearest components' analogues** (`centres`,
  `project`, `projectMean`, `projectFold`): the price is 1.1 to 3.5 times under the times measured until the scale
  step measures them.
- **A projection by cells with its own centre reads the matrix twice** (the moments, then the scores); fusing them
  would hold the unfinished scores in float64 (`n × k`, 112 MB at Suo's reference).
- **A row with fewer than `k` neighbours** (a reference of fewer cells than `k`) is weighed by what it holds against
  `log2(k)`; a row of one neighbour weighs it 1. Under `membership`, a cell whose voting neighbours all weigh 0 has no
  label.
- **The confidence is the vote's, not the placement's**: a query cell far from every reference cell can win its vote
  unanimously and is pulled to its neighbours' mean, as in umap-learn.
- **`TRANSFORM_ALPHA` assumes the reference embedding was made at umap-learn's default rate (1)**: a file records
  `a` and `b` of a UMAP, not its learning rate.
- **The rule's breadth is measured at 50 dimensions and on two datasets** (Suo, Pancreas).
- **A served reference is read while its server runs**: a stopped server fails the opening with the server's own
  wording.
- **The transform's epoch rate** stated in the program (76 shared, 110 handed, from the layout's own quiet-machine
  measurement) stays until the page restates it; at load 22–34 the epoch measured 126–130 and 166–173.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The reference and its leases | `app/compute/reference.js`; each kind of name: `app/ui/modules/dataset-open-action.js` (`datasetNaming`), `data/sources/anndata-catalog.js` (`readerSourceOf`), `data/link-source.js` (`readerSourceOfLink`), `data/served-anndata.js` (`servedReaderSource`), `data/remote-source.js` (`readerSourceOfServer`), `data/whole-download.js` (`transferKey`); the reader: `data/anndata-reader-client.js` (`open(…, {reference})`, `referenceTransferKey`), `data/memory-budget.js` (`connectMemoryWorker(…, {label})`) | `compute-reference-contract` |
| Sources | `app/compute/methods/define-method.js` (`REFERENCE_OPTIONS`, `INPUT_SOURCES`, `readsAnotherDataset`), `app/compute/resolve.js` (`referenceOf`, `decompositionOf`, `inner`), `app/compute/reference-source.js`, `app/compute/run.js` (`leaseFor`, `sourceOf`, `askReferenceDownload`), `app/compute/price.js` (`matrixFactsOf`, `withInner`), `app/actions/definitions/compute.js` (`methodAction`), `app/analysis/options/option-schema.js` (kind `dataset`, `source`) | `compute-resolve-contract`, `compute-run-contract`, `compute-methods-contract`, `analysis-options-schema-contract` |
| PCA's means and the projection | `numerics/programs/pca-krylov.js` (`mode: 'project'`), `app/compute/kernels/pca.js` (the record's `mean`, `std`) | `compute-validation-pca`, `numerics-pca-groups` |
| The query search | `numerics/programs/neighbor-search.js` (`queries`, `querySearchParams`, `neighborProgramFor`, `EXACT_BELOW_QUERIES`), `neighbor-exact.js`, `scripts/wasm-numerics/neighbors.c` (`query_leaves`, `query_walk`; its twin `tests/helpers/neighbors-twin.mjs`) | `numerics-neighbors`, `numerics-graph` |
| The weights and the vote | `numerics/umap-strength.js`, `numerics/programs/neighbor-weights.js`, `query-weights.js`, `label-vote.js` | `numerics-graph`, `numerics-labels` |
| The transform | `numerics/programs/umap-layout.js` (`mode: 'transform'`, `TRANSFORM_ALPHA`, `TRANSFORM_EPOCHS`) | `numerics-umap` |
| Made again, first-class, golden | `app/compute/run.js` (`openReference`, `make`), `app/compute/resolve.js` (`referenceSide`), `app/compute/computed-data.js` (`make`); `scripts/generate-reference-fixtures.py` | `compute-first-class-reference.spec`, `history-golden-fixture`; Python `test_session_computed.py`, R `test-sessions.R` |
| The method | `app/compute/methods/ingest.js`, `app/compute/kernels/ingest.js` (`sharedGenes`), `numerics/programs/latent-columns.js` (`latent-stack`, `rows-gather`), `app/compute/diagnostics.js` (`confidence`, `placement`), `app/compute/ui/reference-field.js`, `app/compute/ui/family-row.js` (`holdReference`), `app/analysis/ui/components/render-options-form.js` (the `dataset` control); its references against scanpy `scripts/generate-ingest-reference.py` → `tests/fixtures/compute/ingest-reference/` | `compute-validation-ingest`, `compute-diagnostics-contract`, the kernel examples in the determinism spec |
