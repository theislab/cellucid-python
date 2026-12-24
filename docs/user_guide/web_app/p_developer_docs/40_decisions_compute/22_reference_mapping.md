# Decision record: Compute, reference mapping (`tl.ingest`)

## At a glance

- **What it is.** scanpy's `tl.ingest` in the browser: the open dataset's cells (the query) projected on a second
  dataset's principal components (the reference), labelled by a vote of their nearest reference cells with a
  confidence, and placed on the reference's embedding by UMAP's transform. It reads the reference beside the shown
  dataset by a reader of its own, with inputs from two datasets (sources), PCA that keeps its means, and the search of
  one set of cells in another (`set-search`).
- **Where it lives.** `app/compute/reference.js`, `app/compute/methods/ingest.js`, `app/compute/kernels/ingest.js`,
  `app/compute/resolve.js` (`referenceOf`); `numerics/programs/pca-krylov.js` (`mode: 'project'`),
  `set-search.js`, `query-weights.js`, `label-vote.js`, `umap-layout.js` (`mode: 'transform'`). Tests:
  `compute-reference-contract`, `compute-validation-ingest`; browser `compute-ingest.spec`,
  `compute-first-class-reference.spec`.
- **What binds it.** The cells are centred by the reference's means, and by their own, scanpy's way, where asked
  (2026-12-22). A reference client is the page's in nothing (2026-12-07). The reference is a second source,
  planned by a resolver over it with the same rules (2026-12-08). At Automatic, PCA is made on the reference when no
  latent space it holds has loadings (2026-12-08). No price before the reference is open, and that is no refusal
  (2026-12-08). The cells and the reference are compared on the component genes both hold, and how many that is is said
  before the run and after it (2026-12-22). The neighbours left to Automatic are the reference graph's, and a run carries several labelings over
  one search (2026-12-10).
- **Numbers now.** On Pancreas split in two, label accuracy 0.919913 by either centring against scanpy's 0.920455
  (every seed); on Suo split by donor 0.7800 (0.7845 centred as scanpy centres) against 0.7642, scanpy's lowest of five
  seeds. On 63 mappings of one dataset onto another the reference's means are right more often in 39, the cells' own in
  11. With a study's own 2,000 most variable genes alone, 29 mappings are right at a median of 0.907, 0.917 with every
  gene.
- **Related.** The search in sets, which BBKNN reads too: {doc}`04_neighbor_search`. PCA and its record:
  {doc}`15_prepare_methods`. The layout: {doc}`03_numeric_library`. The run's plans and prices:
  {doc}`11_run_queue_and_price`.

(compute-record-reference-mapping)=
## Reference mapping: the reference and its reader, sources, the projection, the query search, the weights and the vote, the transform, the method

Wave 4's second lane: scanpy's `tl.ingest` in the browser. The cells of the dataset open (the *query*) are projected
on a second dataset's principal components (the *reference*), labelled by their nearest reference cells with a
confidence, and placed on the reference's embedding by umap-learn's transform. It needed a second dataset read beside
the shown one by a reader of its own (the reference and its leases), a method whose inputs come from two datasets
(sources), PCA that keeps the numbers a projection needs and a projection mode, a search of the query's cells in the reference,
the transform's weights and a label vote, a transform mode of the UMAP layout, and the method that chains them. It
stands on {ref}`compute-record-prepare` (PCA, its record), {ref}`compute-record-neighbors` (the search),
{ref}`compute-record-embeddings` (the layout) and {ref}`compute-record-run` (plans, prices, the run's stages). The
user guide's section is {ref}`compute-ingest`.

### What it does now

#### The reference and its reader

A method that maps the dataset open onto another names that other dataset as `dataset.open` names one: a sample, a
dataset of My datasets (a file or folder of this computer, a link, or a dataset a Cellucid server served), a
link, or a server's address. `app/compute/reference.js` (`createReferences`) resolves the name
(`findDatasetName`) and opens the reference through the page's own function for that kind of name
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

The search is `set-search` ({doc}`04_neighbor_search`, "The search in several sets") with one set, the reference, and
`queries`: the stacked latent's rows before the queries are the set, the rows after them the queries. The reference is
cut into partitions, and each query is compared with those that can hold a near cell, measured on 2,000 of the queries.
A reference under 4,096 cells is compared whole, and so is any reference when fewer than about `4,000 + 12·√cells`
queries ask of it (10,350 at a reference of 280,000 cells): cutting it and measuring the sample would then cost more
than half of comparing everything. The run says which (`exact`: `searchesWhole`), and the recall it reports is the
sample's, found as every query's neighbours are. Under the bar (0.95 mean, 0.80 first percentile) the summary says so
and the run is not refused. The search draws nothing that a seed would move, so the run's seed is the placement's alone:
a run that places nothing has none, and its result is the same under every seed.

A second search asks how far the cells lie (`kernels/ingest.js` `outsideSearch`, `shareOutside`): 300 of the
reference's cells and 300 of the query's, evenly spaced, each compared with the whole reference, by an order that names
those rows of the same stacked latent. A query cell farther from its k-th nearest than 99 % of the sampled reference
cells from their k-th nearest other lies outside; the share that does is the summary's `share_outside`.

The notes hold one line of a mapping to check (`methods/ingest.js` `mappingToCheck`), which the row, a script and an
agent read alike. It speaks where the mean confidence of a labeling is under 0.8 (`CONFIDENCE_SAID`; of several, the
least sure's) or half of the cells lie outside (`OUTSIDE_SAID`), and says the confidence first where both do. Where the
two numbers come from: "What tells a failed mapping", below.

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

`compute.ingest` ("Reference mapping", family `cell-types`; `app/compute/methods/ingest.js`, kernel
`app/compute/kernels/ingest.js`) chains: the reference's loadings gathered in the query's gene order
(`rows-gather`, new in `latent-columns.js`); the reference projected (its totals, its loadings in its own order,
`pca-krylov` `project` centred by its own means); where the query is centred or scaled by the reference's, those
moments gathered in the query's gene order, each from where its gene lies in the reference's matrix (`genesOf`); both
projected on the genes both matrices hold; the
query projected (`center`: `given`, the default, or `own`; `none` for a basis of no centring); both stacked (`latent-stack`, new); the search (`set-search`, the reference its one set);
`query-weights`, a `label-vote` a labeling carried and the `umap-layout`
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
under it (`twice`, the component genes dropped so: `named_twice` in the recipe, the summary and the record, and said in
the result's note). The names are read as the file gives them, before the data mapping makes them unique
({ref}`analysis-names-of-several-genes`): PBMC 10k shares 2,627 of the Pancreas sample's component genes, and
four more (`IGF2`, `PINX1`, `PRSS50`, `RGS5`) are names it gives to two genes. Each side's values follow PCA's rule (log1p of counts at the Expression values target, else as stored); the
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
reference's own keys the whole set would be numbered past that branch's UMAP. The agents' instructions say how a reference is named (as Open names a dataset) and what its confidence is.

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
| 2026-12-07 | A file picked in Firefox or Safari is held for the tab, checked against My datasets | Those browsers keep no file handle; checking the name and size keeps a pick of the wrong file from being read as the listed one | Keeping nothing (a pick for every run) |
| 2026-12-07 | `reference_cells` offered, every cell by default; a share never costs more than a larger share | Fewer reference cells read and compute less; the share rule holds by the price's existing share check over the new parts | No share |

#### Sources

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-08 | The reference is a second source, planned by a resolver over it with the same rules | An input of the reference is found, refused and priced as any input; one fill code | A second resolver of its own kind |
| 2026-12-08 | What a reference lacks is made there as plans with no step (`inner`), kept by recipe under the reference's identity and held by `mapped:<query id>` | A second mapping onto the same reference reuses its PCA; no step of the dataset open's history is about another dataset; no chain link crosses two readers | A step in the query's history; mapping through a shared latent of the same name |
| 2026-12-08 | Link confirmation and the download question derived from a `dataset` option, in `methodAction` | Generic: no special case keyed to one method | A method part declared by the method (`opensLinks` on its definition) |
| 2026-12-08 | `main.js` makes the registry and hands it to `installCompute` | `app/compute/` (layer 2) may not import `app/ui/` (layer 3) | Compute building it |
| 2026-12-08 | No price before the reference is open, and that is no refusal: "Priced once open", Run on | The plan opens it; a price that opened references would download for an estimate; a link reference opens only when its method runs, so a refused price must not turn Run off | Opening for a price; reading the missing price as a refusal (Run off for every link) |
| 2026-12-08 | At Automatic, PCA is made on the reference when no latent space it holds has loadings, whatever latents it stores | The rule was "its stored loadings when it has them, otherwise a PCA computed on the reference"; every sample stores a latent with no loadings and was refused `no-basis` | Refusing a reference whose latents hold no loadings |
| 2026-12-08 | A result made again opens its reference by the run's one rule (`openReference`), planned by the run's resolver (`referenceSide`); an agent's making asks about an unseen link | One home for a run and a making; a making that opened no reference planned every input against the dataset open | A making's own opening; never asking an agent's making |
| 2026-12-08 | A reference that changed since is refused for a making | A result made again must be the same values; running the step again on the new version is a replay, which says the version changed | Making it from the new version |

#### The basis and the projection

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | PCA's record keeps `mean` and `std` | A projection onto the components needs the numbers they were made with, and a reference read again may not give the same ones; they are the program's own moments. PCA's fingerprint moved, and with it scrublet's (its kernel imports `pca-krylov`): kept results of both are made again once | Recomputing the moments at projection time; float64 in the record |
| 2026-12-07 | `pca-krylov`'s `mode: 'project'`, one program for components and projections | The reference's scores and the query's are the same per-cell sums with the same centring, so the reference projected on its own PCA is its scores bit for bit | A second program kept equal by hand |
| 2026-12-22 | The query centred by the reference's means by default; its own, scanpy's, an option (`center: 'query'`) | Where the two datasets hold other shares of the types, the query's own means take that difference out with the rest and move its cells to where other types lie: on 63 mappings of studies, organs, protocols and donors the reference's means label more cells right in 39, the query's own in 11, and 13 are alike ("The centring", below); a cell then lies where its own values put it, whichever cells are mapped with it; and the confidence tells a good mapping from a bad one. The query's own means are ahead by 0.0045 on Suo's donor halves in the page (0.0034 in the prototype), by 0.0028 on Pancreas in the prototype and by nothing there now, and by much only where two datasets of the same types in the same shares differ as a whole | The query's own means by default, scanpy's way (the default to this day, chosen on donor halves of one dataset, where the shares are alike); a warning where the two centrings disagree: under the reference's means it speaks on 9 good mappings of the 35 |
| 2026-12-22 | The reference's means and divisors are found by where a gene lies in the reference's matrix | The loadings may be stored on another axis than the matrix read (scanpy's usual object: `varm` on `var`, counts in `raw`), and taking the means by the loadings' rows gave the query another gene's | The means by the loadings' rows |
| 2026-12-22 | A component gene that either matrix lacks is left out of both projections, whichever way the cells are centred | scanpy's way (its ingest needs both objects on one set of genes, and its tutorial takes their intersection first). Left out of the cells' side alone, the gene stays in every reference cell's place: the cells, whatever they are, lie by the reference's cells that hold least of it, and agree on their label ("Genes missing", below). Where no gene is missing no byte moves | One side alone: Symphony gives such a gene a scaled value of 0 in the query and leaves the reference as it was built, and Seurat (so Azimuth, which stands on it) does the same where it is given the reference's own reduction, though its default takes the variable features both datasets hold; the components computed again on the genes left, as scanpy's tutorial does: a little better where few are left, but a gene selection and PCA of the reference for every dataset mapped, where the ones kept serve them all |
| 2026-12-23 | A result says when most of its cells lie outside the reference (`share_outside` from 0.5 on), by distance, and names the mean confidence in the same line; it refuses nothing | Of the 39 mappings between studies of Pancreas by the reference's means it would speak on 13: eight with under half of the labels right, one with half, and four with 85 to 98 %. It is silent on five with under half right, all onto Jimenez, whose own cells lie far apart. So the line states what was measured and sends the reader to the confidence, which goes with the share right far better ("What tells a failed mapping") | Words that call the labels wrong; the whole of both sides measured, whose cost grows with both; a sample of the reference to measure against, in which a rare type has no neighbours of its own and would look far |
| 2026-12-23 | A result says when a labeling's mean confidence is under 0.8, in one line with the cells outside; the words are "check", and the labels are carried all the same | Of the same 39 mappings 14 had at most half of the labels right: 13 of them lie under 0.8, and the 14th (0.88) has most of its cells outside, so one of the two signs speaks on each. The three others under it had 61 to 65 % right, and none with more. Labels one level too fine are said too, on mappings that are good ("A reference with many close subtypes"), so the line says that a label may be a neighboring type's and sends the reader to the marker genes | Two lines, which read as two warnings of one thing; "wrong", false for close subtypes; the bar only on coarse labelings, which a run cannot know; how far the confidence lies under that of the reference's own cells, which tells a failed mapping from unsure subtypes on what was measured ("A reference with many close subtypes"), but is a second number to read and its bar has a margin of 0.03 only |
| 2026-12-22 | How many of the component genes both hold is said before the run (`kernel.geneOverlap`, on the status line where some are missing; `DecompositionFacts.selection`, of a gene selection made on the reference before read where it is kept) and after it, and after it alone where the run makes the components first or their record names no genes; no share of them refuses a run | A person sees a poor overlap before trusting the labels; with under 900 of 2,000 held between 14 and 94 % of the labels are right, and with 1,359 held 40 % were ("Genes missing"), so a share would refuse good mappings and pass bad ones | A refusal or a warning under a fixed share |
| 2026-12-08 | The reference is projected in every run, never read from its stored `X_pca` | Both sides are one program's arithmetic, so a query that is the reference lands on it to the bit, and the reference's means are that projection's moments; the prototype projected both sides too (about 1.4 s at Suo for the reference) | Stored scores where the matrix is not read: an input the defaults never read is refused by the method contract |
| 2026-12-07 | `var['means']` is never read | scanpy's `var['means']` is the gene selection's mean, not PCA's centre | Reading it as the centre |
| 2026-12-07 | Pearson-residual components refused | Their projection needs the reference's gene totals and θ, which a query does not hold | Residuals of the query's own totals |
| 2026-12-22 | The names matched are the file's own, not those made unique | Made unique, the first of two genes named `RGS5` took the reference's `RGS5`, whichever of the two it was | Leaving it: 4 genes of 2,631 |
| 2026-12-08 | Genes matched by id or by name, whichever shares more; a key held twice drops its genes | Datasets of one organism name genes by Ensembl id or by symbol; a duplicated key cannot be placed, and keeping the first would be a silent choice | scanpy's rule (the same genes in the same order) |

#### The search

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-22 | The query's cells are searched by partitions of the reference (`set-search`), not by a walk over the reference's own neighbour graph | The walk enters the graph where a query falls and follows near neighbours: between donors it can end among cells that are near only their own donor, with none of the query's nearest. On Suo split by donor 2.4 % of the cells found none, on Heart mapped the other way round 6.6 %, and 12 % took another label than their true nearest cells give; the partitions leave no more than 1 in 10,000 without on any pair measured, in less time on seven of the ten pairs below and at most 1.3 times it on the others, and in less memory on nine | The walk, wider: κ 48 and 96 leave 2.2 and 2.0 % of Suo's cells with none, for 1.1 and 1.4 times the time |
| 2026-12-22 | One search for a mapping and for BBKNN | The same question: the nearest cells of a set the query is not in | A search of the mapping's own |
| 2026-12-22 | A search compares whole where cutting would not pay twice over, by the reference's cells and the queries' | Both decide it: cutting and sampling cost a number of comparisons a reference cell, whatever the queries. One rule for every engine, because which way it goes changes the result | One count of queries for every reference |
| 2026-12-10 | The transform's curve is read from the record the UMAP method's keys rule names for the embedding's key | A placement on a second UMAP took the first one's curve from `uns['umap']` | Always `uns['umap']` |
| 2026-12-10 | The neighbours left to Automatic are the reference graph's recorded `n_neighbors`, else 15 | scanpy's ingest reads the reference's graph record; a reference made with 30 neighbours was mapped with 15 | A fixed 15 |
| 2026-12-10 | The ingest reference's five seeds set umap-learn's `transform_seed` | scanpy's `Ingest` leaves it at 42 whatever the `random_state`, so five seeds were one placement and the bar was one draw | One seed |
| 2026-12-07 | Under the recall bar the summary says so; the run is not refused | As the self search | A refusal |

#### The weights and the vote

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | `umap-strength.js` beside `perplexity.js`, called by both graph programs | The self graph and the transform differ only in `ρ`, the first neighbour summed and the floor, each a caller's argument | A copy of the bisection |
| 2026-12-07 | `σ` from the second neighbour, `ρ = 0`, the floor from every distance | umap-learn's transform arithmetic; the weights are then umap-learn's (below) | Summing every neighbour (another `σ`) |
| 2026-12-08 | `QUERY_WEIGHTS` writes the transform's graph, its columns laid over the dead distances | It holds every number the graph needs; no further pass and no copy program; 16.8 MB of the 86 MB saved at Suo | A program between the two; a pointer array built on the page |
| 2026-12-07 | The uniform vote by default | In the prototype, the membership-weighted vote was no better on Suo or Pancreas | Membership by default |
| 2026-12-08 | Confidence = the winner's share of the vote it won by | What a person reads beside the label; under the uniform vote a share of the `k` neighbours that carry a label (a reference cell with none casts no vote) | A share of membership weight under a uniform vote |
| 2026-12-08 | One carried labeling a run | No input kind reads several labelings of one dataset; a second labeling is a second run, which reuses the kept basis | A list of labelings in one run (an open item) |
| 2026-12-10 | A list of labelings a run, one search and one weighting, a vote a labeling | Cell types at two levels are carried by one mapping; the search and the placement, the run's cost, are made once. An input kind `labelings` planned as one labeling input a key keeps every reader of a labeling (the fill, the price, the data guard, the recipe) unchanged; one `label-vote` step a labeling keeps each bit for bit its run alone | One labeling a run, a second labeling a second run; a vote program over several codes arrays at once |
| 2026-12-10 | The summary's label numbers renamed to lists (`voted`, `votes_tied`) | A summary key has one type across methods, and `labelled` and `tied` are integers of other methods | A summary per labeling under its own key |

#### The transform

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | A mode of `umap-layout` (`{mode: 'transform', fixed}`) | One home for UMAP's forces and schedule; every layout and `umap` kernel example kept its digests | A second program copying the epoch loop |
| 2026-12-07 | No stretch, one pull, pushes from the reference, α / 4 | umap-learn's transform on all three; the layout kernel used unchanged placed worse than its own start (Suo labels 0.708 at the start, 0.668 after 100 epochs), each of the three a cause | The layout kernel as it is |
| 2026-12-07 | `start` holds the fixed rows only, `fixed` a parameter checked against it | A start of the wrong length is refused by name rather than read as another split | `fixed` read off the start's length (a full-length start would fix every row) |
| 2026-12-07 | 100 epochs at every size | 100 placed as well as 30 or better at both sizes (Pancreas +0.003 labels, Suo +0.0007), and at Suo better than scanpy's own 30; one count is one less rule | umap-learn's 30 above 10,000 query cells |

#### The method

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-08 | scanpy's keys: the label under the reference's key, `X_pca`, the placement under the reference embedding's key; `<labels>_confidence` beside | scanpy and its readers find a mapped result where they expect it; one set of keys, numbered together on a dataset holding any | Keys of Cellucid's own |
| 2026-12-08 | The confidence's key follows its label's key | `cell_type_2_confidence` beside `cell_type_2` reads as the label's; the second label's number had landed after `_confidence` | Numbering each key alone |
| 2026-12-07 | The density grids in `uns['ingest']` | The placement's diagnostic reads them from the result alone, and a saved copy keeps them | Computing them when the plot is drawn |
| 2026-12-08 | The label bar on Pancreas is scanpy's vote over the exact neighbours of its own projection, scanpy's five seeds beside; the placement keeps scanpy's lowest of five seeds | scanpy's five seeds agree here, and its approximate lists (recall 0.991) differ from the exact ones on one cell, which they label right by chance; ours equals the exact-list vote to the cell | scanpy's lowest seed as the label bar (missed by that one cell) |
| 2026-12-07 | The exact small case reworded | A query equal to the reference gets the reference's own neighbour vote (itself among its neighbours) and lands within the transform's tolerance of its own place; "every label kept" is not what scanpy does either | Every label kept |

### Measurements that justify it

Every number is from this machine (10 cores, 16 GB, shared with other work); loads are the one-minute average.

**scanpy's ingest, the bar** (scanpy 1.11.5, Suo split by donor into 281,099 reference and 280,848 query cells,
Pancreas by a hash of the position into 1,848 and 1,848). Suo, one run (load 3.8–10.3, peak 4.89 GiB): accuracy
0.7109; ingest 82.5 s (projection 3.9 s, neighbours 11.5 s, labels 15.3 s, UMAP transform 47.8 s) after the
reference's neighbours (35.2 s) and UMAP (171.8 s). Five seeds: Suo 0.7107–0.7110 (spread 0.0003), Pancreas
0.9096–0.9102 (0.0006). The prototype's chain: Suo 0.7089 centred by the reference's means and 0.7123 by the query's;
Pancreas 0.9085 and 0.9113.

On the store of 560,646 cells and 1,800 genes (2026-12-22, an EPYC 9745 node, 8 threads; 280,160 reference and 280,486
query cells, the genes in at least 20 reference cells, all 1,800) five seeds give 0.7642–0.7650: the spec's bar.

**The projection** (Node, the matrix in memory, 8 members, median of 3, load 6.5–9.2). The Suo query over the
reference's 4,000 genes and 50 components: shared 345 ms (given centre, by cells), 482 ms (given, by genes), 585 ms
(own, by cells: two traversals), 620 ms (own, by genes: one); handed 581, 570, 1,074 and 790 ms. One member: 2.2 to
4.3 s. Reference PCA 13.0 s shared, 16.7 s handed. The reference's own cells projected are its PCA scores bit for bit
on both transports; the shift between the query's own means and the reference's has norm 1.967. Pancreas: 25 to 50 ms.

**The search of the query's cells** (2026-12-22, Node, 4 workers on shared memory, a Xeon Gold 6248R others used too;
the walk and the partitions ran one after the other). Real atlases, 50 components of the reference, the query projected
on them, no donor on both sides; k 15 unless said. Recall is against every pair compared, on 20,000 queries; *none*: the
queries none of whose nearest cells were found; *other label*: those whose vote came out otherwise than by the true
nearest cells.

| Query on reference | Every pair, s | Walk: s, MiB | mean / 1st percentile | none, other label, % | Partitions: s, MiB | mean / 1st percentile | none, other label, % |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Lung: 35,492 on 36,158 | 5.7 | 2.1, 46 | 0.989 / 0.87 | 0.18, 0.64 | 1.7, 33 | 0.993 / 0.87 | 0.00, 0.33 |
| Lung, the other way: 36,158 on 35,492 | 4.3 | 1.7, 46 | 0.991 / 0.87 | 0.03, 0.53 | 1.2, 33 | 0.992 / 0.87 | 0.00, 0.43 |
| Heart: 66,758 on 64,878 | 14.6 | 5.7, 83 | 0.957 / 0.47 | 0.40, 2.51 | 7.2, 61 | 0.994 / 0.87 | 0.00, 0.34 |
| Heart, the other way: 64,878 on 66,758 | 19.1 | 31.2, 84 | 0.780 / 0.00 | 6.55, 12.07 | 6.6, 60 | 0.991 / 0.87 | 0.00, 0.92 |
| Suo: 280,486 on 280,160 | 119.2 | 14.1, 356 | 0.941 / 0.00 | 2.39, 1.68 | 11.6, 257 | 0.992 / 0.80 | 0.00, 0.35 |
| Suo, the other way: 280,160 on 280,486 | 135.8 | 16.1, 356 | 0.961 / 0.00 | 1.49, 1.00 | 14.8, 257 | 0.993 / 0.87 | 0.00, 0.26 |
| Pancreas: 471,040 on 471,281 | 449.6 | 36.5, 598 | 0.942 / 0.00 | 1.21, 0.22 | 40.7, 428 | 0.991 / 0.80 | 0.00, 0.01 |
| Pancreas, the other way: 471,281 on 471,040 | 409.2 | 39.8, 598 | 0.954 / 0.00 | 1.31, 0.19 | 41.4, 428 | 0.992 / 0.80 | 0.00, 0.03 |
| Pancreas, islet cells of one study on whole-pancreas nuclei of another: 49,849 on 381,657 | 53.8 | 29.4, 378 | 0.824 / 0.47 | 0.03, 0.03 | 25.6, 176 | 0.991 / 0.87 | 0.00, 0.00 |
| Pancreas, the same two studies, the other way: 381,657 on 49,849 | 93.3 | 483.7, 214 | 0.877 / 0.00 | 1.90, 3.08 | 38.8, 218 | 0.991 / 0.87 | 0.00, 0.08 |
| Heart, k 5 | 15.9 | 7.3, 78 | 0.959 / 0.20 | 0.80, 2.58 | 8.8, 55 | 0.994 / 0.80 | 0.01, 0.45 |
| Heart, k 30 | 15.6 | 12.6, 128 | 0.984 / 0.87 | 0.08, 1.41 | 7.9, 70 | 0.993 / 0.87 | 0.00, 0.37 |
| Heart, k 50 | 18.8 | 19.0, 188 | 0.993 / 0.94 | 0.01, 1.19 | 8.4, 82 | 0.993 / 0.88 | 0.00, 0.40 |
| Suo, k 5 | 96.4 | 12.5, 334 | 0.940 / 0.00 | 3.52, 1.92 | 10.3, 233 | 0.992 / 0.80 | 0.00, 0.34 |
| Suo, k 50 | 115.0 | 35.7, 802 | 0.974 / 0.04 | 0.78, 0.82 | 13.9, 342 | 0.990 / 0.86 | 0.00, 0.43 |
| Lung, handed over | 5.6 | 2.3, 175 | 0.989 / 0.87 | 0.18, 0.64 | 2.2, 132 | 0.993 / 0.87 | 0.00, 0.33 |
| Heart, handed over | 17.0 | 8.3, 317 | 0.957 / 0.47 | 0.40, 2.51 | 11.7, 241 | 0.994 / 0.87 | 0.00, 0.34 |
| Suo, handed over | 135.4 | 14.7, 1358 | 0.941 / 0.00 | 2.39, 1.68 | 14.2, 1014 | 0.992 / 0.80 | 0.00, 0.35 |

The walk's memory holds the reference's own graph as well. In the page (Chromium, an EPYC 9745 node, 14 workers) the
search takes 2.8 s of a first mapping of Suo's 77 s on shared memory and 2.6 s of 78 handed over, at a recall of 0.993 /
0.867; the labels agree with the cells' own at 0.7845 centred by the query's means and 0.7800 by the
reference's (scanpy's lowest of five seeds: 0.7642).

**The centring** (2026-12-22; the page's arithmetic redone in Python: log1p at 10,000, the reference's 2,000 most
variable genes and 50 components, the exact 15 nearest, one vote each; 2,000 query cells evenly spaced). *Own*: the
query centred by its own means; *reference's*: by the reference's. Right: the share given the label they carry
themselves; confidence: the mean confidence the run says.

48 mappings, 39 of them of one study of the pancreas atlas on another (8 labels), right by own → by the reference's
means, and in brackets the confidence by the reference's:

| Mapped | Cells | On Espace, whole-pancreas nuclei (381,657) | On Jimenez, whole-pancreas nuclei (90,622) | On HPAP, islet cells (164,820) |
| --- | --- | --- | --- | --- |
| Espace, whole pancreas, nuclei | 381,657 |  | 0.99 → 0.99 (0.99) | 0.17 → 0.92 (0.98) |
| HPAP, islets | 164,820 | 0.39 → 0.34 (0.74) | 0.39 → 0.34 (0.799) |  |
| Jimenez, nuclei | 90,622 | 1.00 → 0.99 (0.98) |  | 0.18 → 0.92 (0.91) |
| Charité, nuclei | 84,833 | 0.99 → 0.51 (0.88) | 0.99 → 0.82 (0.89) | 0.32 → 0.61 (0.76) |
| GSE183568 | 49,849 | 0.06 → 0.08 (0.64) | 0.07 → 0.24 (0.71) | 0.99 → 0.99 (0.96) |
| Espace, cultured islets, cells | 36,943 | 0.65 → 0.83 (0.91) | 0.46 → 0.91 (0.95) | 0.94 → 0.95 (0.97) |
| Karakose | 30,014 | 0.08 → 0.23 (0.70) | 0.09 → 0.32 (0.65) | 0.94 → 0.95 (0.97) |
| GSE198623 | 23,871 | 0.00 → 0.00 (0.59) | 0.00 → 0.17 (0.70) | 0.98 → 1.00 (0.99) |
| GSE114297 | 20,351 | 0.13 → 0.09 (0.68) | 0.14 → 0.65 (0.73) | 0.98 → 0.97 (0.99) |
| GSE101207 | 17,825 | 0.08 → 0.14 (0.77) | 0.05 → 0.61 (0.78) | 0.91 → 0.96 (0.97) |
| Espace, frozen islets, nuclei | 15,137 | 0.33 → 0.94 (0.96) | 0.23 → 0.96 (0.97) | 0.98 → 0.93 (0.94) |
| GSE150724 | 12,327 | 0.07 → 0.04 (0.66) | 0.07 → 0.05 (0.79) | 1.00 → 0.99 (0.99) |
| Tabula Sapiens | 7,345 | 0.98 → 0.98 (0.98) | 0.69 → 0.98 (0.96) | 0.80 → 0.94 (0.96) |
| GSE84133 | 6,727 | 0.27 → 0.41 (0.73) | 0.27 → 0.86 (0.82) | 0.98 → 0.97 (0.94) |

| Mapping | Right, own → reference's | Confidence |
| --- | --- | --- |
| Lung, donors in two halves, 114 labels | 0.53 → 0.54 | 0.79 |
| Lung, the other way | 0.60 → 0.63 | 0.76 |
| Heart, donors in two halves, 46 labels | 0.52 → 0.53 | 0.64 |
| Heart, the other way | 0.62 → 0.70 | 0.69 |
| Pancreas, donors in two halves, 8 labels | 1.00 → 1.00 | 0.99 |
| Pancreas, the other way | 0.99 → 0.99 | 0.99 |
| Suo, donors in two halves, 91 labels | 0.77 → 0.77 | 0.81 |
| Suo, the other way | 0.83 → 0.83 | 0.85 |
| Espace, whole pancreas, on GSE183568 | 0.30 → 0.90 | 0.90 |

Differences of 0.006 and less counted as none, 28 are better by the reference's means, 9 alike and 11 worse; the
median goes from 0.522 to 0.833, and the mappings under half right from 23 to 13. Two are clearly worse: Charité on
Espace (0.99 to 0.51) and on Jimenez (0.99 to 0.82).

15 mappings outside the pancreas atlas, listed before the first ran (labels at the atlases' second level); eight of
them share one reference, Suo's liver:

| Mapping | Cells of a type the reference lacks | Right among the others, own → reference's | Confidence, own → reference's |
| --- | --- | --- | --- |
| Heart, cells on nuclei | 0 % | 0.815 → 0.830 | 0.81 → 0.85 |
| Heart, nuclei on cells | 0 % | 0.791 → 0.864 | 0.82 → 0.87 |
| Suo, 5′ on 3′ | 0 % | 0.967 → 0.964 | 0.97 → 0.97 |
| Suo, 3′ on 5′ | 0 % | 0.951 → 0.950 | 0.96 → 0.96 |
| Suo, bone marrow on its liver | 3 % | 0.905 → 0.920 | 0.90 → 0.91 |
| Suo, gut on its liver | 6 % | 0.219 → 0.706 | 0.63 → 0.73 |
| Suo, kidney on its liver | 0 % | 0.448 → 0.464 | 0.67 → 0.76 |
| Suo, mesenteric lymph node on its liver | 2 % | 0.563 → 0.946 | 0.74 → 0.94 |
| Suo, skin on its liver | 2 % | 0.560 → 0.918 | 0.58 → 0.81 |
| Suo, spleen on its liver | 0 % | 0.902 → 0.949 | 0.81 → 0.92 |
| Suo, thymus on its liver | 0 % | 0.272 → 0.808 | 0.67 → 0.84 |
| Suo, yolk sac on its liver | 1 % | 0.952 → 0.953 | 0.94 → 0.96 |
| Lung on Suo, 1,353 of its 2,000 genes | 29 % | 0.652 → 0.854 | 0.73 → 0.78 |
| Heart on Suo, 980 of its 2,000 genes | 67 % | 0.566 → 0.882 | 0.67 → 0.65 |
| Garcia on Suo, 1,359 of its 2,000 genes | 83 % | 0.399 → 0.402 | 0.59 → 0.56 |

Better 13, worse 2 (by 0.003 and 0.001); the median goes from 0.652 to 0.882. With the rule of the 48, 11 are better, 4
alike and none worse.

**Genes missing** (2026-12-22, the same arithmetic). 60 of the 63 mappings hold every gene of the reference's
components; the last three of the table above lack some. The missing genes left out of the cells' side alone, and out
of both sides, right by own / by the reference's means:

| Mapping | Component genes held | Out of the cells' side alone | Out of both |
| --- | --- | --- | --- |
| Lung on Suo | 1,353 | 0.456 / 0.630 | 0.652 / 0.854 |
| Heart on Suo | 980 | 0.345 / 0.484 | 0.566 / 0.882 |
| Garcia on Suo | 1,359 | 0.417 / 0.399 | 0.399 / 0.402 |

29 mappings of one study of the pancreas atlas on another, the query holding nothing but its own 2,000 most variable
genes, as a file cut to its gene selection does (its totals those of the genes it holds). Right by the reference's means,
in brackets the confidence; *made again*: the reference's components computed on the genes both hold.

| Mapping | Held of 2,000 | Every gene | Its own, out of the cells' side alone | Its own, out of both | Made again |
| --- | --- | --- | --- | --- | --- |
| GSE198623, on Jimenez | 305 | 0.174 (0.70) | 0.000 (1.00) | 0.347 (0.84) | 0.447 (0.69) |
| GSE114297, on Jimenez | 409 | 0.666 (0.72) | 0.138 (0.96) | 0.543 (0.68) | 0.467 (0.68) |
| GSE183568, on Jimenez | 447 | 0.224 (0.71) | 0.062 (0.98) | 0.674 (0.73) | 0.707 (0.72) |
| Karakose, on Jimenez | 447 | 0.320 (0.65) | 0.080 (0.99) | 0.440 (0.77) | 0.566 (0.74) |
| GSE150724, on Jimenez | 472 | 0.049 (0.79) | 0.075 (0.99) | 0.260 (0.64) | 0.350 (0.64) |
| HPAP, islets, on Jimenez | 475 | 0.348 (0.79) | 0.390 (0.95) | 0.760 (0.78) | 0.761 (0.77) |
| Jimenez, nuclei, on HPAP | 475 | 0.929 (0.92) | 0.403 (0.89) | 0.398 (0.77) | 0.444 (0.83) |
| GSE114297, on Espace | 488 | 0.086 (0.67) | 0.166 (0.70) | 0.135 (0.56) | 0.189 (0.58) |
| Espace, whole pancreas, nuclei, on HPAP | 519 | 0.917 (0.98) | 0.920 (0.97) | 0.904 (0.85) | 0.935 (0.93) |
| Charité, nuclei, on HPAP | 536 | 0.631 (0.77) | 0.315 (0.96) | 0.396 (0.88) | 0.443 (0.88) |
| GSE84133, on Jimenez | 623 | 0.865 (0.82) | 0.790 (0.81) | 0.907 (0.84) | 0.896 (0.84) |
| GSE101207, on Jimenez | 649 | 0.606 (0.78) | 0.095 (0.98) | 0.227 (0.85) | 0.273 (0.77) |
| Espace, frozen islets, nuclei, on HPAP | 683 | 0.928 (0.94) | 0.852 (0.88) | 0.939 (0.93) | 0.942 (0.93) |
| GSE101207, on Espace | 715 | 0.135 (0.76) | 0.128 (0.92) | 0.171 (0.82) | 0.193 (0.81) |
| GSE84133, on Espace | 724 | 0.415 (0.73) | 0.679 (0.80) | 0.770 (0.80) | 0.810 (0.83) |
| Espace, cultured islets, cells, on Jimenez | 901 | 0.908 (0.95) | 0.908 (0.95) | 0.934 (0.98) | 0.935 (0.98) |
| Tabula Sapiens, on HPAP | 926 | 0.940 (0.96) | 0.871 (0.92) | 0.869 (0.93) | 0.868 (0.93) |
| Tabula Sapiens, on Jimenez | 1,008 | 0.980 (0.96) | 0.961 (0.94) | 0.971 (0.96) | 0.970 (0.95) |
| GSE84133, on HPAP | 1,027 | 0.966 (0.93) | 0.980 (0.94) | 0.984 (0.97) | 0.987 (0.97) |
| Espace, cultured islets, cells, on HPAP | 1,045 | 0.954 (0.97) | 0.942 (0.96) | 0.939 (0.97) | 0.933 (0.97) |
| Espace, frozen islets, nuclei, on Jimenez | 1,212 | 0.961 (0.97) | 0.952 (0.97) | 0.964 (0.97) | 0.966 (0.97) |
| GSE101207, on HPAP | 1,306 | 0.963 (0.97) | 0.955 (0.96) | 0.957 (0.96) | 0.963 (0.97) |
| GSE114297, on HPAP | 1,348 | 0.981 (0.99) | 0.980 (0.98) | 0.984 (0.99) | 0.983 (0.99) |
| GSE198623, on HPAP | 1,425 | 0.997 (0.98) | 0.999 (1.00) | 0.998 (0.99) | 0.999 (0.99) |
| GSE183568, on HPAP | 1,504 | 0.976 (0.96) | 0.986 (0.97) | 0.988 (0.98) | 0.987 (0.98) |
| Karakose, on HPAP | 1,565 | 0.952 (0.97) | 0.945 (0.97) | 0.939 (0.97) | 0.943 (0.97) |
| Charité, nuclei, on Jimenez | 1,582 | 0.826 (0.89) | 0.944 (0.94) | 0.925 (0.93) | 0.929 (0.93) |
| GSE150724, on HPAP | 1,633 | 0.994 (0.99) | 0.983 (0.98) | 0.957 (0.98) | 0.966 (0.98) |
| Espace, whole pancreas, nuclei, on Jimenez | 1,702 | 0.988 (0.99) | 0.985 (0.99) | 0.986 (0.99) | 0.986 (0.99) |

Out of both sides against out of one: 15 better, 9 alike, 5 worse (the most by 0.031); the median goes from 0.871 to
0.907 (0.917 with every gene), and by the query's own means from 0.390 to 0.541. The gene left in the reference's cells
alone is what made a wrong label sure of itself: the query's cells lie by the reference's cells that hold least of it,
whatever they are, and six mappings with under 14 % right said a confidence of 0.96 to 1.00, where no mapping under half
right says more than 0.88 with the genes out of both. The confidence goes with the share right at a correlation of 0.78,
0.07 before (0.89 with every gene); four of the eight under half right still say 0.82 to 0.88. With 901 genes or more
held every mapping is at least 0.869 right; with 724 and fewer 0.135 to 0.939, some of which fail with every gene too.
Components made again are better in 13, alike in 14, worse in 2.

**Why Charité loses.** The shift between two studies' means is split into what other shares of the types make of it,
and what is left, each type measured otherwise, in units of the reference's spread within a type. Charité on Espace:
0.07 of the first and 1.71 of the second; on Jimenez 0.04 and 1.26: the same types in the same shares, every cell
moved. The query's own means take exactly that out; by the reference's, 49 % of Charité's exocrine cells land on
Espace's stromal cells and 17 % on Jimenez's lymphoid ones. The studies that the query's own means fail hold 0.6 to
1.7 of the first part. All three are nuclei by 10x 3′; Charité alone is aligned to GRCh37, by Cell Ranger 3, and holds
v2 chemistry beside v3. Which of these moves it was not tested.

**What tells a failed mapping.** By the reference's means, the mean confidence: over the 63 mappings (a cell of a type
the reference lacks counted wrong) it goes with the share right at a correlation of 0.88. Under 0.8 lie 25 mappings, 0
to 70 % right; from 0.8 on 38, 77 to 100 % right but for one, Charité on Espace (50 % at 0.88). By the query's own
means the correlation is 0.13, and the ten pancreas mappings with under a tenth of the labels right say 0.97 and more.
The bar of 0.8 was read off these same mappings, 60 of which hold every gene of the components; a query that lacks many
of them weakens the sign ("Genes missing"). Nothing else tells: the distance to the reference (a failed mapping
ranks past a good one 67 % of the time, a coin's being 50), and the share given the same label under both centrings
(under 0.5 on all 13 that failed among the 39 pancreas studies and on 8 of the 26 that did not).

The confidence of a cell is the share of its nearest labeled reference cells that carry the label it was given; a
labeling's mean is over the cells given one. It measures whether the neighbors agree, not whether they are the right
ones. What the two signs say of the 39 pancreas mappings by the reference's means (the first table of "The centring",
whose brackets are the mean confidence; `warn.py` in the project's measurement records counts both signs):

| Mean confidence | Half of the cells outside | Mappings | Labels right |
| --- | --- | --- | --- |
| under 0.8 | yes | 8 | 0 to 42 % |
| under 0.8 | no | 8 | 5 to 34 % in five, 61 to 65 % in three |
| 0.8 and over | yes | 5 | 50 % in one (Charité on Espace), 85 to 98 % in four |
| 0.8 and over | no | 18 | 82 to 100 % |

The distance is needed beside the confidence: blood cells (10k PBMC) mapped onto the Pancreas sample, which holds none
of their types, have a mean confidence of 0.83, with 97 % of them outside.

**A reference with many close subtypes** (2026-12-23; the same arithmetic by the reference's means, `close-subtypes.py`
in the same records). The donor halves of the lung, heart, gonad and Suo atlases at their finest labels, mapped both
ways, whole and one lineage alone on both sides: 30 mappings, listed before the first ran. At the finest labels 18 lie
under 0.8, 0.56 to 0.79:

| Mapped, one way / the other | Labels | Mean confidence | Its own label | Right one level up | Mean confidence there |
| --- | --- | --- | --- | --- | --- |
| Lung | 114 / 127 | 0.79 / 0.77 | 0.54 / 0.70 | 0.92 / 0.93 | 0.95 / 0.95 |
| Lung, fibroblasts | 7 / 7 | 0.77 / 0.73 | 0.49 / 0.69 | 1 / 1 | one label |
| Lung, lymphoid | 26 / 26 | 0.75 / 0.76 | 0.77 / 0.75 | 0.98 / 0.98 | 0.98 / 0.97 |
| Lung, epithelium | 22 / 23 | 0.78 / 0.72 | 0.55 / 0.60 | 0.75 / 0.76 | 0.84 / 0.83 |
| Heart | 46 / 46 | 0.64 / 0.76 | 0.53 / 0.75 | 0.68 / 0.96 | 0.81 / 0.97 |
| Heart, cardiomyocytes | 8 / 8 | 0.56 / 0.69 | 0.57 / 0.72 | 1 / 1 | one label |
| Heart, fibroblasts, one way | 3 | 0.77 | 0.87 | 1 | one label |
| Suo, lymphoid, one way | 28 | 0.76 | 0.79 | 0.97 | 0.97 |
| Suo, myeloid | 24 / 24 | 0.76 / 0.78 | 0.73 / 0.78 | 0.95 / 0.94 | 0.95 / 0.95 |
| Suo, progenitors | 9 / 9 | 0.69 / 0.72 | 0.68 / 0.74 | 1 / 1 | one label |

The other 12 (0.80 to 0.96) gave 77 to 96 % their own label. So under 0.8 a fine labeling has 49 to 87 % of its labels
right and is worth checking, but what is unsure is the subtype: in 15 of the 18 the label lies under the right type of
the level above for 92 % of the cells and more. The three others miss at that level as well, and there the confidence
one level up is the lowest of the table. That is why the page advises the coarser labeling beside the fine one.

Labels that fine are not sure of themselves: 2,000 of the reference's own cells, voted on by their nearest others, agree
on them at 0.69 to 0.88 only, so the mapping's confidence lies at most 0.16 under theirs. The three pancreas references
agree on their eight labels at 0.996 to 0.999, and there the 16 mappings under 0.8 lie 0.20 to 0.41 under
their reference's own cells and the 23 others at most 0.17 (`own-confidence.py`).

**A type the reference lacks** (13 mappings of the lung, heart and Suo donor halves, each type of at least 4 % of the
query left out of the reference in turn): its cells are given a neighbouring type (B cells dendritic cells, NK cells
NKT cells, erythroid cells myelocytes) and lie hardly farther from the reference than others; their mean confidence is
0.41 to 0.74, where the whole mapping's is 0.70 to 0.95. The other types are labelled about as well as with it.

**The weights and the vote**. The split of `umap-strength.js` moved no byte: 41 of 41 example digests the same,
and the `umap` kernel's time the same (medians 2,068 and 2,065 ms on Suo-sized lists). Against umap-learn's own
transform graph (scanpy 1.11.5, umap-learn 0.5.12): Pancreas 24,003 of 27,720 weights the same bits, every one within
4 float32 steps; Suo 3,367,091 of 4,212,720 the same bits, 96.4 % within one step, the farthest 1.5e-6 absolute: the
bisection's own tolerance, met a step apart where the distances differ in their last bits. The vote on the same
neighbours is scanpy's for every cell: Pancreas 1,848 of 1,848 (9 ties), Suo 280,848 of 280,848 (7,147 ties); accuracy
Pancreas 0.9102, Suo 0.7117 (scanpy's lowest of five seeds 0.7107); membership-weighted 0.9107 and 0.7128. Confidence
(uniform share): Suo median 0.80, tenth percentile 0.467; Pancreas 0.933 and 0.600. Time at Suo on 8 workers (load
7.4–7.6): `QUERY_WEIGHTS` 350–411 ms shared, 337–434 ms handed; the uniform vote 11–20 ms and 13–25 ms; arenas 69.7 MB
and 20.3 MB shared (693 MB and 162 MB handed: each member a copy).

**The transform** (Node, load 22–34, so the times are upper bounds). Quality by the prototype's two measures: the label of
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
threads: 100 epochs 6.2–6.9 s shared (8.7–9.2 s handed; the prototype alone: 3.1–3.3 s shared, 7.8–8.5 s handed), 214.9 million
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
1.12). That is the transform's tolerance the exact case is held to. At Suo, the parts this chain runs: the prototype's whole
chain about 28 s shared and 39 s handed in Node (gene selection, PCA, projection, the reference's graph, the search,
labels, 100 epochs); the browser's whole run at Suo is the scale row's. The agents' tool `compute_ingest` was 2,635
characters at wave 4's end (the Compute tools 58,351 with it, the ceiling; {ref}`compute-record-pictures-cards`); the
neighbours left to Automatic and the list of labelings have added 183 to the Compute tools since. Earlier
({doc}`ledger`): 2,629 and 58,315 when the method was built, before wave 4's last tools and fixes.

**A sample as the reference** (the Pancreas pair, end to end): a reference storing scanpy's `X_pca` with
`varm['PCs']` beside an `X_scVI` reads scanpy's components (the kernel's numbers to the byte); one storing an `X_pca`
with no loadings and an `X_scVI` has PCA made first (accuracy 0.9167, the kernel's labels on the loadings made).

### Tried and reverted

- **The layout kernel as the transform** (the prototype's stand-in): it stretched the start, pulled both ends and pushed from
  every vertex at the full rate, and placed worse than its own start on both datasets. The transform mode takes
  umap-learn's three rules.
- **The walk over the reference's neighbour graph** (its leaves entered by the query, κ 24 nearest followed): the table
  above. It misses whole neighbourhoods, which no width of it reaches, and where donors lie apart it walks far (31 s
  where the partitions take 7).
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

- **The reference's colours are not carried** (`carried-colors.js` reads the page's views).
- **The query's projection streams every gene of its matrix**: the basis's genes are a gather's rows, not a gene
  selection of the plan. A stream of the shared genes alone is a follow-up, to be measured at Suo.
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
- **Cells far from the whole reference are mapped all the same.** Islet cells of one study (GSE183568) on
  whole-pancreas nuclei of another (Espace), not integrated: the search finds 99 % of the true nearest cells, nearly
  every cell is labelled exocrine, and 6 to 8 % of the labels are right by either centring. The recall says how well
  the search went, not whether the datasets are comparable. The mean confidence says it in part, by the reference's
  means only ("What tells a failed mapping"). The run says when it is low and when the cells lie outside the reference;
  by the query's own means a failed mapping can be sure of its labels, and then only the distance can speak.
- **The bar of 0.8 was read off mappings of 8 and more labels.** A labeling of two or three labels is sure sooner by
  chance: two labels never lie under a half.
- **Such a query also costs more**: it looks in 134 partitions of 1,235 where a cell of Suo looks in 12 of 1,059. No
  price can know it beforehand, so a mapping's search is priced at the most it does, every reference cell compared,
  with what most mappings do said beside it ({doc}`04_neighbor_search`, {ref}`compute-record-run`).
- **A served reference is read while its server runs**: a stopped server fails the opening with the server's own
  wording.
- **The transform's epoch rate** is the layout's own (120 shared, 200 handed) until the page has run one; at load
  22–34 the transform's epoch measured 126–130 and 166–173.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The reference and its leases | `app/compute/reference.js`; each kind of name: `app/ui/modules/dataset-open-action.js` (`datasetNaming`), `data/sources/anndata-catalog.js` (`readerSourceOf`), `data/link-source.js` (`readerSourceOfLink`), `data/served-anndata.js` (`servedReaderSource`), `data/remote-source.js` (`readerSourceOfServer`), `data/whole-download.js` (`transferKey`); the reader: `data/anndata-reader-client.js` (`open(…, {reference})`, `referenceTransferKey`), `data/memory-budget.js` (`connectMemoryWorker(…, {label})`) | `compute-reference-contract` |
| Sources | `app/compute/methods/define-method.js` (`REFERENCE_OPTIONS`, `INPUT_SOURCES`, `readsAnotherDataset`), `app/compute/resolve.js` (`referenceOf`, `decompositionOf`, `inner`), `app/compute/reference-source.js`, `app/compute/run.js` (`leaseFor`, `sourceOf`, `askReferenceDownload`), `app/compute/price.js` (`matrixFactsOf`, `withInner`), `app/actions/definitions/compute.js` (`methodAction`), `app/analysis/options/option-schema.js` (kind `dataset`, `source`) | `compute-resolve-contract`, `compute-run-contract`, `compute-methods-contract`, `analysis-options-schema-contract` |
| PCA's means and the projection | `numerics/programs/pca-krylov.js` (`mode: 'project'`), `app/compute/kernels/pca.js` (the record's `mean`, `std`) | `compute-validation-pca`, `numerics-pca-groups` |
| The search of the query's cells in the reference | `numerics/programs/set-search.js` (`queries`, `searchesWhole`), `scripts/wasm-numerics/neighbors.c` (`exact_rows`, `row_distances`; its twin `tests/helpers/neighbors-twin.mjs`) | `numerics-neighbors` (queries apart from the reference among them), `numerics-programs` |
| The weights and the vote | `numerics/umap-strength.js`, `numerics/programs/neighbor-weights.js`, `query-weights.js`, `label-vote.js` | `numerics-graph`, `numerics-labels` |
| The transform | `numerics/programs/umap-layout.js` (`mode: 'transform'`, `TRANSFORM_ALPHA`, `TRANSFORM_EPOCHS`) | `numerics-umap` |
| Made again, first-class, golden | `app/compute/run.js` (`openReference`, `make`), `app/compute/resolve.js` (`referenceSide`), `app/compute/computed-data.js` (`make`); `scripts/generate-reference-fixtures.py` | `compute-first-class-reference.spec`, `history-golden-fixture`; Python `test_session_computed.py`, R `test-session-computed.R` |
| The method | `app/compute/methods/ingest.js`, `app/compute/kernels/ingest.js` (`sharedGenes`, `genesOf`), `numerics/programs/latent-columns.js` (`latent-stack`, `rows-gather`), `app/compute/diagnostics.js` (`confidence`, `placement`), `app/compute/ui/reference-field.js`, `app/compute/ui/family-row.js` (`holdReference`), `app/analysis/ui/components/render-options-form.js` (the `dataset` control); its references against scanpy `scripts/generate-ingest-reference.py` → `tests/fixtures/compute/ingest-reference/` | `compute-validation-ingest`, `compute-diagnostics-contract`, the kernel examples in the determinism spec |
