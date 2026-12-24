# Read path architecture

This page answers: **"Which module owns each step between a dataset's bytes
and its pixels, and what must stay true there?"** It is a map, short on
purpose: each step names its module and entry points (all under
`cellucid/assets/js/`) and the invariants that module's header and tests
hold. The long-form description of sources, caches and failures is
{doc}`09_data_loading_pipeline_and_caching`; which cells a subsample keeps is
{doc}`19_subsampling_specification`; drawing is
{doc}`07_rendering_pipeline_webgl_and_performance_notes`. In the code tree,
`assets/js/ARCHITECTURE.md` has the layers, the glossary and a "where to
change X" index, and each folder has a short `README.md`.

## At a glance

**Audience**
- Developers and coding agents changing how data is read, priced, kept or
  drawn.

**Time**
- 15 minutes.

**Prerequisites**
- {doc}`01_codebase_map_and_entry_points`.

---

## The path

```
 page thread                                   reader worker (one per open dataset)
 ───────────                                   ─────────────────────────────────────
 1 source        data/*-source.js,             
                 data/sources/ (provider,      
                 identity, remote-file)        
        │  open(source, {cellSubset})           
        ▼                                      
 6 client        data/anndata-reader-client.js ──postMessage──▶ data/anndata-reader-worker.js
                                                                 │
                                               2 bytes           formats/io/: byte-source → byte-reader
                                                                 │  (+ kept-parts, range-cache, link, hosts)
                                               3 containers      formats/{hdf5,zarr,zip,rds,text}
                                                                 │  → store model (formats/store.js)
                                               4 AnnData         data/anndata/open.js → views/ | transcode/
                                                                 │  → AnnDataReader (reader.js, reader/)
                                               5 share planner   subsample-plan.js → views/cell-subset.js
                                                                 │  gene sample, column indexes, graphs
        ◀──── payloads (typed arrays, transferred) ──────────────┘
 7 page state    app/state/ (DataState, field managers, gene-sample.js),
                 app/open-cells-resize.js
 8 renderer      rendering/ (alpha layers, read-cell layer, HighPerfRenderer, LOD)
```

Cross-cutting, on both threads: memory (`data/memory-budget.js`),
cancellation (`utils/abort.js`), progress and logs (`formats/io/activity.js`,
`data/read-activity-log.js`, `data/transfer-log.js`,
`data/opening-progress.js`).

---

## 1. Sources: what is opened, and which version

| Owns | Module | Entry points |
| --- | --- | --- |
| What a file or folder is | `data/input-formats.js` | the format registry (mirrored byte for byte as `input_formats.json` in Python and R; each suite compares its copy with the web repository's `tests/fixtures/input-formats.json`, {ref}`shared-files`) |
| One class per way a dataset arrives | `data/local-user-source.js`, `link-source.js`, `local-demo-source.js`, `remote-source.js`, `viewer-host-source.js`; all read through `anndata-file-source.js` | `DataSourceManager` (`data/data-source-manager.js`) |
| Link providers | `data/sources/providers/<host>.js`, `data/sources/registry.js` | `getProviderRegistry`, `formatLocator` |
| A remote file described without downloading it | `data/sources/remote-file.js` | `describeRemoteFile`, `downloadRemoteFile` (hosts that serve no ranges) |
| The identity and version of a file | `formats/io/identity.js` | `fileIdentityOf`, `persistsAcrossVisits` |
| A link's public form | `formats/io/link-credentials.js` | `publicLink`, `linkIdentity` |

Invariants: only a file whose identity names a version is kept across visits;
credentials never enter an identity, a log, a session or a URL the page
shows; feature state never goes into URL parameters.

## 2. Bytes: requests, the link, kept bytes

| Owns | Module | Entry points |
| --- | --- | --- |
| Where bytes come from | `formats/io/byte-source.js` | `blobByteSource`, `httpByteSource`, `bytesByteSource`; `fetchOnce` (the one place a request to a web host is sent); priors `REMOTE_POLICY`, `LOCAL_POLICY` |
| Turning reads into requests | `formats/io/byte-reader.js` | `createByteReader`; `planMergeGap`, `requestPieceBytes` |
| The measured link | `formats/io/link.js` | `LinkMeter`: `latencyMs` (shortest round trip), `loadedLatencyMs` and `loadedRoundTripMs` (round trip under load), `loadedRequestMs`, `bytesPerMs`, concurrency |
| When a request is silent, not held by a busy page | `formats/io/silence.js` | `createSilenceWatch`, `requestEcho` |
| Each web host | `formats/io/hosts.js` | `createHostBook`, `realmHosts`: answer times, deliveries, rate-limit budgets |
| What a host delivered on earlier visits | `data/host-link-memory.js` | seeds a link before it is measured |
| Bytes kept across visits | `data/kept/kept-parts.js` | `withKeptParts`, journals checked by `page-checks.js` |
| Bytes other readers of the page fetched | `formats/io/range-cache.js` (a reader's side), `data/byte-range-cache.js` (the cache, in `data/byte-range-cache-worker.js`) | `withRangeCache` |

Order of a read: the byte reader's own memory, then kept parts (this
machine's disk), then the page's range cache, then the host.

Invariants:

- A gap between two ranges is fetched only when it saves time on the link as
  measured now; plans never merge across bytes already kept or held, and a read
  joins a request in flight that carries its bytes.
- Request **shaping** uses the shortest round trip; **prices** of reads use
  the round trip under load (`loadedRoundTripMs`) and no less than the host's
  measured cost per request.
- Until the link is measured, the source's prior stands (a local file is a
  disk; a web host is read ahead only once measured).

## 3. Containers: the store model

| Owns | Module | Entry points |
| --- | --- | --- |
| The model every format is opened as | `formats/store.js` | `Group.load`, `get`; `ArrayNode.read`, `storedBytes`, `readRows`, `chunkIndexReads` |
| HDF5 (lazy tree, chunk indexes, read plans) | `formats/hdf5/` | `openHdf5` |
| Zarr v2/v3 (folders, zip, web hosts) | `formats/zarr/` | `openZarr`, `httpStore`, `directoryStore`, `zipStore` |
| ZIP, R serialization, MatrixMarket | `formats/zip/`, `formats/rds/`, `formats/text/` | `openZipArchive`, `readRFile`, `readMatrixMarket` |
| Decoding off the reader thread | `formats/io/decode-pool.js`, `decoder-choice.js`, `wasm-codecs.js`, `inflate.js` | `decodeChunkBytes`, `warmDecodePool` |

Invariants: a value returned by `read()` belongs to the caller; an unloaded
group throws `StoreNotLoadedError` rather than answering empty;
`storedBytes(selection, {toFetch: true})` counts only bytes a read would
fetch now, and every time estimate prices that (`{estimate: true}`: a
store that knows no size asks for one chunk's); every read made through an
open Zarr store or HDF5 file runs within its lifetime
(`utils/abort.js` `withinLifetime`), so `close(reason)` stops each one
still under way -- its fetch, its wait to retry, its place in the queue --
whoever asked for it, background reads with no signal of their own
included, each rejecting with `reason` (the reader passes why it moved on,
`AnnDataReader._superseded`; by default a `closed` cancellation). A Zarr
store with consolidated metadata is the tree that metadata describes, as
anndata and zarr-python read it (a folder's or a ZIP's listing only says
which of its nodes exist; a format 2 node is declared by its `.zgroup` or
`.zarray`): a save into a Zarr folder commits by that metadata
({doc}`40_decisions_compute/14_writing_in_place`, writing in place).

## 4. AnnData: one reader for every format

| Owns | Module | Entry points |
| --- | --- | --- |
| From a source to a store root | `data/anndata/open.js` | `openDatasetStore` |
| Formats presented as AnnData in place | `data/anndata/views/` (`loom`, `tenx-h5`, `tenx-outs` with `space-ranger`, `xenium`, `mudata`, `modalities`), and an AnnData whose proteins or hashtags are a table in `obsm` or `uns`, presented as modalities (`feature-tables`, by the one rule of what a name measures, `data/modality-roles.js`, which both packages hold) | `views/index.js` by input-format id; `withFeatureTables` |
| Streams converted once into a kept Zarr store | `data/anndata/transcode/` (`r-object`, `matrix-market`, `tables`; `joined-samples`, `samples-values`, `samples-look` and `store-samples`: several samples as one dataset, and what differs between them, said before the choice; `sample-sheet`: the table of what each of them is; `later-matrix`: a matrix read when it is first asked for; `large-chunks`: an HDF5 file's arrays of one large chunk; storage in `space.js`, what a kept directory holds in `kept-format.js` and `kept-journal.js`) | `transcode/index.js`, `session.js` |
| The reader | `data/anndata/reader.js` (state and lifecycle: constructor, `open`, the carry, clearing, trimming, closing) and `data/anndata/reader/` (16 method groups mixed onto its prototype, and the functions a computation reads through, `compute-reads.js`: names, `obsm`, obs fields, the columns of `obsm` offered as obs fields (`obsm-fields.js`: listed from metadata, `X_pca[3]`, `table[Name]`, each read through the obs calls in a frame of one column, `fields.js` `_obsFrame`), graphs, the mapping probe, matrix rows, gene columns, cell-subset reads, the gene sample, kept indexes, row pointers, matrices, gene segments, stored outliers, mounted elements; `reader/README.md`) | `AnnDataReader` (open, fields, genes, embeddings, graphs, category codings) |
| What a computation made, presented as part of the dataset | `data/anndata/reader/mounted.js`, `data/anndata/views/mounted.js`, `views/placed-graph.js`; the results themselves in `data/kept/computed-store.js` | `AnnDataReader.mount` (the whole set to present), `mounted`; a result's nodes placed on the rows of the open cells and of the file (`placementOf`); `ComputedNotMade` (`data/kept/not-made.js`) from a result whose values are not in this browser; a scope's cells and its placements are held only while a mounted element is of the scope, and found in the computed store otherwise. Every slot of `data/anndata/element-slots.js` is mountable at its path (`raw/var`, `raw/varm`, below `mod/<m>/` for a modality's); a modality's per-cell element is presented on the cells as `<m>:<key>` by the MuData view's own placing functions, its rows' originals read with the mount (`_modalityRows`, counted under `computed maps`) and made from the stored ones for the open cells of a subsample |
| What a computation reads of the open dataset | `data/anndata/reader/compute-reads.js`, `data/connectivity-edges.js` (the one check of a graph) | `defineScope`, `scopeCells`, `fillObsmRows`, `fillVarmRows` (a dense `varm` array, a row a gene: a reference's loadings), `graphShape`, `fillGraph` (the pattern alone, or a directed graph as stored), `readUns`, `fillObsValues`, `fillVarFlags`, `varFlagCount`, `fillGeneFamilies`, `modalityCells`, `storedKeys`, and what the file stores of a trajectory (`listAbstractions`: the graphs of groups `uns` holds, from metadata and the one text naming their groups, kept per presented root; `readPaga`: one record as edges through `paga-record.js`; `storedRoot`: scanpy's `uns['iroot']` as a cell; `storedElementFits`: whether a stored element is a structure's shape, of the store as stored): functions of the reader, each array sent over a port in pieces to the gang's first member (neither the page nor the reader ever holds a computation's arena), read from the store as stored at the file rows of the scope's cells; a computed column, latent space or graph whose result holds every cell of the read's scope is read on its result's own rows (`compute-reads.js` `elementRows`, the mount's `_ownRows`), anything else as the dataset presents it. A run reads each input from its source: the open dataset's reader, or a reference's, a second reader opened beside it and never shown (`MethodPlan.sources`; {doc}`40_decisions_compute/22_reference_mapping`, reference mapping) |
| The matrix pass: a computation's read of the expression matrix | `data/anndata/reader/matrix-pass.js`; `data/anndata/matrix-access.js` (`rows.passBlock`, `passGenes`, `retainPassRows`), `data/anndata/subsample-plan.js` (`matrixPassCost`, `passReadMs`), `transcode/matrix-market.js` (`hold`); the block form and the canonical entry in `numerics/pass/` | `matrixPassFacts`, `matrixPassMajors`, `fillPassOrder`, `streamMatrix`, `streamFree`. A matrix read start to end in blocks, from the full root (never the gene sample) at the run's scope in stored row order: by cells for a CSR or dense matrix, by genes for a CSC one (the pass rows retained on the decode workers as their lookup: none for every cell or the first rows, where a pass row is its stored row; a rank bitmap for any other scope), a MatrixMarket folder through a store the pass holds for the call without swapping the page's reader. Every cell of a modality's matrix is every cell it measured. Invariants: every entry canonical (`canonicalInto`, the rule a gene column and a cell row are read by too); a share never costs more than every cell; work several calls share (a CSC matrix's column access, whether a matrix holds counts: `mapping-probe.js` `matrixValueFacts`, the data-mapping catalog's own answer) runs on its own signal and answers each caller on its own, so a price stopped never fails a run, and a read that fails is read again on the next ask; nothing held after the call (its part `compute read matrix <n>`, two blocks read at once (`READ_AHEAD`) and the slabs each keeps, the retained lookup counted here and on each decode worker, and any hold let go in one `finally`); the pass's chunks (Zarr's and HDF5's alike) are `background` tasks on every decode worker, behind the page's own reads; a block reaches the gang's first member in pieces through the page, and on handed-over buffers each member is delivered only its share of it, the entries its units read (`numerics/engine/share.js`); PCA's sums over its working block fold through the row units that own it, and the block is gathered to the first member once, for the scores. A run cuts the pass from `matrixPassMajors` when its chain opens (`app/compute/run.js`), a price from `matrixPassFacts` (`app/compute/price.js` `passesOf`); {doc}`40_decisions_compute/07_matrix_pass`, "The matrix pass" |
| What the reader's groups share | `data/anndata/{uns,probe,cell-maps,positions,cell-subset-blocks,present-categories,prefix-reads}.js` | functions of their arguments: `uns`, element probes, cell maps, checked positions, cell-subset blocks, category codings, opening prefixes; `utils/apply-mixin.js` mixes a group on |
| Gene columns and cell rows by layout, and their prices | `data/anndata/matrix-access.js` | `geneLayoutOf`, `requestPriceOf`, each layout's `readCost`, `columnIndexResidentBytes` |

Invariants: a format-specific path is a view or a transcoder, never a branch
in the reader (`reader.js` or `reader/`). A file whose `obsm` holds nothing to
draw opens like any other, through its own view or transcoder: no step of
the path refuses it. The identity's embeddings record is then exactly
`{items: {}, defaults: {}, default_dimension: null}`, no position is staged
(`stageDatasetPositionPayload` reads nothing when no opening layout is named),
the cell axis comes from the identity, and the reader worker answers with the
opening a hint of where an embedding of that input is kept
(`views/refusal.js` `embeddingHintOf`, read through
`adapter.noEmbeddingNotes()` with the file's `obsm` detail), shown by the
empty view; a session on such a dataset binds its cells by their obs names,
digested by the reader worker (`reader/names.js`, route `obs_names`). A computed element is a node of the
reader's roots (the file's own keys first, the mounted ones after them), so
every method group reads it as it reads a stored one and none asks whether an
element was computed ({doc}`40_decisions_compute/09_mounted_view_and_reads`). A file the readers cannot read is said to the person once, in
`open.js` (`explainFormatError`): each container's damage and unsupported
features, an R stream's, a web page in place of data, and an element that
breaks the AnnData layout (`AnnDataFormatError`, `elements.js`: every check of
what a file holds throws it; a check of Cellucid's own work never does). An
index is a `string-array` or a `nullable-string-array` (pandas' own strings,
as anndata 0.13 writes every index with pandas 3): `elements.js` `textArrayOf`,
`frameIndexNode` and `frameRows`, and `dataframe.js` `readText` with its missing
values, are the one way to the text of any element.

## 5. The share planner: which cells, which genes, at what cost

| Owns | Module | Entry points |
| --- | --- | --- |
| The request an opening sends | `data/cell-subset-policy.js` | `requireCellSubsetRequest`, `setTabCellSubsetRequest`, `takeCellSubsetRequest` (modes `auto`, `all`, `subsample`, `kept`, `prefix`, `chunks`; listed in the `subsample-plan.js` header) |
| Which cells a subsample keeps | `data/subsample.js` | the specification ({doc}`19_subsampling_specification`), `priorityOrder`, `createSubsampleCache` |
| Resolving the request against the store, before reading | `data/anndata/subsample-plan.js` | `resolveCellSubset`, `autoFitCount` (fits the device's memory; an auto-fit opens `blocks`, or `uniform` under the file's seed for a priority-ordered file), `defaultBlockSize` and `blockRung` (the `blocks` size: the storage's block doubled up to what the link reads in a round trip, or the rung of a kept gene index) |
| The gene sample (open cells a cell-major gene is read for) | `data/anndata/subsample-plan.js` | `geneSampleOf`, `geneTimeFit` (the first gene's time over the measured link, `GENE_READ_TARGET_MS`), `geneIndexFit` (its index's memory) |
| The subsample as a smaller AnnData | `data/anndata/views/cell-subset.js` | `cellSubsetView`, `gatheredArray` (kept rows as boxes in source order, in waves), `KeptPositions`, `CellRows` |
| Rows read in store order | `data/anndata/values.js` | `readRowsInStoreOrder`, `readInSourceOrder` |
| Gene indexes of cell-major matrices | `data/sparse-column-index.js`; `data/anndata/prefix-column-index.js` (segments over priority-ordered rows, doubling, carried to the next opening of nested cells); `data/anndata/kept-column-index.js` (kept across visits) | `AnnDataReader` `_segmentedColumns` (rows spread through the store form one segment in store order, or every stored row's index restricted to them: `_restrictsWhole`, `restrictedAccess`, `PassRates`) |
| Neighbor graphs at a share | `data/anndata/graph-lines.js` | `inducedGraphLines`, `readInducedDenseGraph` (a dense graph's, held) |
| Progressive first view and growth | `data/anndata/progressive-open.js`, `data/opening-cost.js` | grown in place by `app/open-cells-resize.js` |
| Every rate measured of the machine or the link that these plans weigh | `utils/machine.js` | `measureOf` (the link the reader plans on, `formats/io/link.js` `plannedLink`; the decoding rate; the order time; the kept-read rate; the index pass rates; the opening cost; the cores), `holdMachine` (tests and benchmarks: held on the page and handed to every worker, `workers/worker-script.js` `handToWorkers`) |

Invariants:

- **The share-cost rule.** A share never costs more than a larger share or
  than every cell in what a person meets: time, download, memory, rendering
  and analysis work (the request count is a means, not a cost: decision
  2026-10-30, {doc}`23_decisions_partial_reading`); the ideal is about s/n
  of every cell's cost. A read is priced before it is made, over the link as
  measured, and the cheaper of equivalent routes is taken (a cell subset by
  rows or by genes, an induced graph by rows or streamed whole). A
  computation's plan of a share takes the choices of the same computation on
  every cell (its workers, the data it holds), so the memory it holds follows
  the rule too, except on a dataset that fits the browser's memory on no
  number of workers, where each share is planned alone
  ({doc}`40_decisions_compute/05_engine_and_worker_gang`, the engine). In code the
  "never more than every cell" half is the `wholeSampleCost` ceiling of
  `subsample-plan.js`; both halves are asserted by
  `tests/subsample-share-cost-contract.test.mjs` (stored chunks and requests)
  and `tests/obs-strings-share-contract.test.mjs`.
- **Exact cells.** A subsample is exactly the cells its request names, never
  raised; values read through the view are bit-identical to the same rows of
  a whole read; no chunk holding no kept row is fetched.
- **Counted memory.** What grows with cells or values is counted in
  `data/memory-budget.js` (auto-fit, `columnIndex` share, decoded chunks, held
  bytes); a read holds at most two slabs of decoded boxes, never a
  full-length array.
- What a gene costs never sizes the map: a cell-major gene is read for the
  gene sample, and the sample grows on the page (step 7).

## 6. Worker and client

| Owns | Module | Entry points |
| --- | --- | --- |
| The worker's API over one reader | `data/anndata-reader-worker.js` | one handler per client call |
| The page's end | `data/anndata-reader-client.js` | `AnnDataReaderClient`: `open`, `reopenCells`, `getObsField`, `getMatrixColumn`, `getMatrixColumns`, `getMatrixCellSubset`, `readEmbedding`, `geneSampleOf`, `growGeneSample`, `readMatrixRows`, `linkMeasurement`, `embeddingHint`, `readCellOrderDigest` (an embedding's columns, or with a null key the obs names), `mount`, `setNotMadeHandler` (a call refused because a computed result is not in this browser awaits the handler, which has it made, and is sent once more); what a computation reads, filled where it holds it (`anndata/reader/compute-reads.js`, `reader/matrix-pass.js`): `defineScope`, `fillObsmRows`, `fillVarmRows`, `graphShape`, `fillGraph`, `readUns`, `fillObsValues`, `fillVarFlags`, `varFlagCount`, `fillGeneFamilies`, `modalityCells`, `storedKeys`, and the pass's calls; `open(…, {reference})` opens a reader that is the page's in nothing (its own worker, request limiter and Transfers key) |
| What is read first, and never twice at once | `data/fetch-scheduler.js` | |
| Genes straight to an analysis worker | `data/gene-delivery.js` | `deliverMatrixColumnsSparse`, `deliverMatrixCellSubset` (client) |
| Payloads made in the worker | `data/embedding-payload.js`, `data/connectivity-edges.js`, `data/discovered-categories.js` | coordinates, forward adjacency, codes ready to draw |
| The adapter the app talks to | `data/base-anndata-adapter.js`, `data/data-loaders.js` | `applyMount` (the catalog, the fields and the caches after a mount) |

Invariants: the page never blocks on a file; typed arrays cross by transfer;
failures cross in one wire format (`utils/error-wire.js`), with the worker's
stack, the request and the read they failed in; a file read through the
snapshot the browser gave (a picked file or folder) that the browser refuses
(deleted, moved or changed since) fails naming the file by its path, with
what to do next (`formats/io/byte-source.js` `readFileRange`,
`unreadableFile`), one it had no memory for says the memory
(`refusedAllocation`; Chromium refuses both by one name), and a copy
this browser keeps that it refuses is damage: forgotten and made again
(`formats/io/page-checks.js` `checkedRead`); cancellation is
`utils/abort.js` on both sides; a reader that leaves (`{leave: true}`, a
source disconnected or cleared) closes its store at once, so no read it
started outlives it, and a link, remote or viewer-host opening that fails
cancels the requests it asked for beside the one that failed.

## 7. Page state

| Owns | Module | Entry points |
| --- | --- | --- |
| The state coordinator | `app/state/core/data-state.js` | `DataState` (mixins from `app/state/managers/`) |
| Field loading and residency | `app/state/managers/field/loading.js`, `residency.js` | |
| The gene sample on the page | `app/state/managers/field/gene-sample.js` | `getGeneSample`, `readGenesForMoreCells` (Genes read for, Session › Subsampling: `app/ui/modules/gene-read-control.js`), `topUpGeneSample` (what is left of the gene time after the first gene reads more cells) |
| Which cells are open, across boundaries | `data/cell-identity.js` | `createCellIdentity` (`toOriginal`, `fromOriginal`, `openValues`) |
| Changing the open cells in place | `app/open-cells-resize.js`, `data/open-cells-work.js` | |
| A dataset change: what the Dataset box says, which cancellation ends it in silence, one starting-view restore at a time | `app/dataset/publication.js`, `app/dataset-reload-outcome.js`, `app/dataset/published-state.js`, `app/ui/modules/dataset-controls.js` | `datasetChoiceOpening`, `isChangeStop`, `unaskedStopFailure`, `settlePublishedDatasetUi` (with `isCurrent`) |

Invariants: inside the app per-cell arrays are in open-cell positions;
everything that leaves (sessions, exports, viewer protocol, Python and R)
names cells by original position, converted only through the cell identity.
A cell not read for a gene holds NaN (no value), never a zero. While a choice
of the controls is the newest change and its dataset is not published, nothing
writes the dataset shown over the box's "Opening …"; a cancellation ends a
change in silence only when the change was stopped or the person's own, and any
other is the change's failure, said like any failure
({doc}`35_decisions_interface`, the dataset choices).

## 8. Renderer

| Owns | Module | Entry points |
| --- | --- | --- |
| What a color's alpha byte means | `rendering/alpha-visibility.js` | `BENEATH_ALPHA_BYTE` (254, no-value gray beneath), `UNREAD_ALPHA_BYTE` (253, not read), 255 colored, `RAISED_ALPHA_BYTE` (252) and below a smaller group on top |
| How unread, zero and read cells look | `rendering/read-cell-layer.js` | `zeroCellColor`, `unreadCellColor`, `readCellSizeMultiplier` |
| Points, LOD, culling | `rendering/high-perf-renderer.js`, `rendering/high-perf/` | `HighPerfRenderer`; LOD levels are the first cells of the priority order (`data/cell-priority.js`) |

Invariants: every surface that draws cells (viewer, figure export, smoke)
takes its layer colors and alpha meanings from these two modules; unread
cells are drawn first, so every read cell shows above them. The live view
may show no layout (`rendering/viewer.js` `liveShowsLayout`): the renderer
then holds no point, and the colors, transparency, priority and highlight are
kept by the viewer and given to the renderer with the first layout
(`updatePositions`).

---

## Why it is this way: decision records

Each step's dated decisions, the measurements per engine that justify them,
what was tried and reverted, and the open items:
{doc}`21_decisions_decoders_and_codecs` (step 3 decoding),
{doc}`22_decisions_link_model_and_request_planning` (step 2),
{doc}`23_decisions_partial_reading` (step 5),
{doc}`24_decisions_graph_edges_at_scale` (graphs in steps 5 and 8),
{doc}`25_decisions_exports`,
{doc}`26_decisions_served_store_and_widgets` (served sources in steps 1 and 2),
{doc}`27_decisions_memory_model` (counted memory, every step),
{doc}`28_decisions_rendering_layers` (step 8). The records of the subsystems
beside the read path (actions and the history, agents, the interface, figure
export, analysis, testing) are listed on {doc}`index`.

---

## Where the read path is tested

| Step | Tests (in `cellucid/tests/`) |
| --- | --- |
| Bytes | `formats-io-contract`, `host-*`, `http-request-resilience-contract`, `kept-parts-*`, `formats-decode-pool`, `codec-layer-contract`, `wasm-codecs-contract`, `close-stops-reads-contract` (a close, a disconnect or a failed opening leaves no request in flight) |
| Containers | `hdf5-*`, `zarr-*`, `rds-*`, `text-matrix-*`, the corpus conformance tests, `reader-resilience-contract` (damaged, mistaken and malformed input, web pages in place of data) |
| AnnData and share planner | `anndata-*`, `subsample-*`, `gene-sample-contract`, `compute-reads-contract` (every read of a computation, the matrix pass in every layout and orientation), `kept-column-index-contract`, `graph-lines-contract`, `edges-at-a-share-contract`, `obs-strings-share-contract`, `subsample-share-cost-contract`, `mounted-elements-contract` (every answer about a computed element held to a stored twin's), `computed-store-contract` |
| Page and renderer | `high-perf-*`, `alpha-*`, browser specs `gene-sample`, `renderer-smoke`, the `*-parity` specs |

`cellucid/scripts/efficiency-floor/` measures every source × format × share
against the floor the link allows.

---

Next: {doc}`01_codebase_map_and_entry_points` for the rest of the tree.
