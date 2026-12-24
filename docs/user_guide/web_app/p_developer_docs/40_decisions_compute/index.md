# Decision record: Compute

This page answers: **"Why is Compute (calculating new data in the browser:
quality control, gene selection, principal components, neighbors,
embeddings, clusters, and what follows them: the trajectory) built the way it is:
where the numbers are computed, where a result is kept, how it becomes data
every other part of the app reads, and how a computation is an action in the
history?"** It records the decisions with their dates, what was measured in
each engine, what was tried and dropped, and what is still open. Update this
page in the same change as the code it describes.

## At a glance

**Audience**
- Developers adding a method or a kernel program, or changing the worker
  pool, the matrix pass, the computed store, the reader's mounted view,
  opening a file with no embedding, how a long
  computation is dispatched, queued, priced and recorded, the Compute rows of
  the Analysis panel, or how a computed result travels in a session file, a
  saved AnnData and the Python and R packages; or the trajectory's graph
  programs, element forms, columns of `obsm` as fields, the root's pick and
  the PAGA overlay; or the trigonometry, the FFT and the convolution on a
  grid, the space tree, the embeddings' references, and t-SNE, ForceAtlas2
  and the embedding density; or sub-clustering, the ladder of resolutions,
  drawing on the plot, gene and cell-cycle scores, the dendrogram, doublets,
  the linear models, the label programs, or saving into a Zarr folder in
  place; or a plot's picture and the figure cards of the chat (kept, exported
  and shared), the connector's card and the tool list's measurement; or
  reference mapping (a second dataset read beside the shown one, the query
  search, the transform); or a correction for batches, what follows it and
  what it carries over; or ligand and receptor inference between cell types; or
  cell type prediction by a trained model; or gene programs; or the methods of a perturbation screen.

**Time**
- Not read whole: about 300,000 words, some twenty hours at 250 words a
  minute. Each page can be read alone; start at its At a glance. Most parts
  have the same six sections (what it does now, the decisions, the
  measurements, what was tried and reverted, the limits, where the code and
  tests live); the budgets part is tables of budgets and the runs they were
  set from.

**Prerequisites**
- {doc}`../20_read_path_architecture` (the reader), {doc}`../29_action_layer_domains_and_history`
  (actions and the history), {doc}`../27_decisions_memory_model` (what is
  counted), {doc}`../23_decisions_partial_reading` (kept data and its catalog),
  {doc}`../39_decisions_cross_origin_isolation` (when memory is shared with
  workers).

:::{note}
Paths are under `cellucid/assets/js/` (the web repository) unless they name
another repository or `scripts/`. Tests are files of `cellucid/tests/`
(`<name>.test.mjs`) and `cellucid/tests/browser/` (`<name>.spec.mjs`).
:::

### The idea

A computation makes **AnnData elements** (an `obs` column, an `obsm` array,
an `obsp` graph, an `uns` record) under scanpy's own keys. They are written
into a store this browser keeps (the computed store), and the reader presents
them as part of the open dataset, so coloring, filters, the data mapping, the
views, the edges, the analyses, figure export, the agents' reads and the
saved AnnData meet a computed array through the call that reads a stored one.
What the history holds of a computation is its **recipe** (every value its
numbers depend on) and the digests of what it made, never its bytes: the
bytes are a cache of the recipe, kept in storage, removed when room is
needed and made again when they are read.

Its **methods** come in families ({doc}`every method, with its options and what
it writes <../../h_analysis/15_compute_method_reference>`, generated from the
registry, `app/compute/methods/index.js`). *Prepare* takes a count matrix to a
latent space and *integration* corrects it for batches; *neighbors* makes the
graph, the embeddings and the diffusion components; *clustering* groups the
cells, carries a labeling over the graph and compares two; *scores* gives each
cell a value of a gene set, or of a pathway or factor of a network; *quality*
finds doublets and ambient RNA and measures the mixing of batches, the purity of labels and
what a layout keeps; *trajectory* orders the cells along the graph; *conditions*
finds where on it the cells of one condition gather; *reference* maps the cells
onto another dataset's; *ligand-receptor* scores the ligands and receptors by
which cell types may speak to each other. Those that read the expression matrix
read it as a **pass**, in blocks while their programs run. A file with no
embedding opens to an empty view, from which the first embedding is computed.
The rest of the page is what they stand on.

### The parts

| Part | What it covers |
| --- | --- |
| {ref}`compute-record-methods` | a method declared once, and what is derived from it; recipes, names and keys |
| {ref}`compute-record-numerics` | the elementary functions, the graph's weights, the UMAP layout, Leiden |
| {ref}`compute-record-neighbors` | the approximate and the exact search, their parameters' rule, recall |
| {ref}`compute-record-engine` | kernel programs, the worker gang, shared memory and handed-over buffers, the worker count |
| {ref}`compute-record-store` | where a result's bytes are kept and how they are checked |
| {ref}`compute-record-mounted` | computed elements as elements of the open dataset; the reads a computation makes |
| {ref}`compute-record-actions` | an action that requires others first and prepares its result by long work |
| {ref}`compute-record-domain` | the `computed` state domain and the page's side of a mount |
| {ref}`compute-record-run` | the run, the queue, the price and the landing |
| {ref}`compute-record-rows` | the Compute rows of the Analysis panel and the Computed list |
| {ref}`compute-record-pool` | the history's arrays in storage; an embedding or a graph pushed from a notebook |
| {ref}`compute-record-travel` | the session file, Save AnnData, Python and R |
| {ref}`compute-record-frames` | the page's frames while a computation runs |
| {ref}`compute-record-pass` | the matrix pass: reading the expression matrix for a computation, its block form, its sums, its price |
| {ref}`compute-record-prepare` | QC metrics, QC flags, gene selection and PCA: what each computes, its references and its validation |
| {ref}`compute-record-defaults` | the defaults of the first analysis (genes, components, neighbors), what was tried against them on twelve datasets, and how to try another |
| {ref}`compute-record-no-embedding` | opening a file with no embedding: the empty view, the scene with no positions, sessions on the cells' names |
| {ref}`compute-record-prepare-ui` | the median target, the Prepare row and its form, diagnostics, and the agents' tools and data guard |
| {ref}`compute-record-trajectory-numerics` | the trajectory's numerics: the shared block pieces, the graph's weights, locality order and eigenpairs, the diffusion map, DPT and its root, PAGA, UMAP's starts, the shortest paths, an output stream held or spilled, Palantir's diffusion maps and programs, gene trends, their references and validation |
| {ref}`compute-record-trajectory-structures` | the new element forms (a data frame, one cell, cells) and structures, the registry's vocabulary, what a file stores of a trajectory, the apply's `follows` rule, columns of `obsm` as fields |
| {ref}`compute-record-trajectory-page` | the `cell` and `categories` option kinds and `x-cell`, the pick and the root marker, the root's controls, the Trajectory row's diagnostics, the PAGA overlay on screen and in figures |
| {ref}`compute-record-after-trajectory` | the fixes after the trajectory: Palantir on few cells and at copies and its waypoints' calls; its other topics stand on the pages of what they changed (parts and feeds, the price, the overlays' settings, one home for each shared rule, the tests and the type check, a modality with no matrix), in the table below |
| {ref}`compute-record-embeddings-groundwork` | what the embeddings' prototypes measured, `sin` and `cos`, the FFT and the convolution on a grid, the space tree and its Barnes-Hut sums, the embedding references |
| {ref}`compute-record-embeddings` | t-SNE (its own neighbors, the perplexity kernel, the search at many neighbours, the FIt-SNE layout, the grid's room, the kept share), ForceAtlas2 (the layout from the paper, the exact-run bar and θ, the shared start, PAGA's float32 layout), the embedding density (the binned estimate, its blocks, sized by what it reads) |
| {ref}`compute-record-clustering-scores` | sub-clustering (`leiden_R`, `app/compute/methods/leiden.js`), the ladder of resolutions (a sweep, one step, one result a rung), the cut's search, the armed stroke and the drawing mode's four tools, gene scores in `numerics/scores/` and the program `gene-score`, the score methods and UCell in parts, the Gene signature analysis on the method, computed columns on the viewer channel, the dendrogram and the one hierarchy module, the dot plot and the Marker genes heatmap ordered by a field's dendrogram, the agents' side, the first-class rows, the acceptance on Suo and Pancreas |
| {ref}`compute-record-quality-graph-tools` | a labeling's explicit none, the families and the reference rows, where the references run, limma-trend, TMM and log-CPM in `numerics/linear-models/`, the perplexity search and LISI, a layout's exact nearest cells with the kept share, torn and crushed, the label programs and the assignment, the correctly rounded logarithm, doublets (each sample's selection and the grouped PCA, the scores and the threshold, the method), condition enrichment's programs and edgeR's quasi-likelihood test, the methods of layout quality (one layout or two), label purity, label propagation, labeling agreement, batch mixing and condition enrichment, where the methods' lines run, and what holds them first class (the golden history, the first-class rows, the agents, the tool list), and the acceptance on He, PBMC and Pancreas |
| {ref}`compute-record-in-place` | saving into the Zarr folder a dataset was opened from: Zarr v3 and the folder writer, the save's marks, order, commit and recovery, the plan's in-place mode, the dialog and the permission, the reader adopting the folder, the columns Cellucid wrote listed beside a launch's |
| {ref}`compute-record-workflow-refine` | workflow 3 on Suo at full size in three engines (the cut, doublets by sample, the save into the folder, scanpy and both packages reading it), wave 3's scale rows, the frame bar on main-thread frames, the GPU in the scale spec, one Suo opener, CI's viewer job in two parts |
| {ref}`compute-record-pictures-cards` | a plot's picture (one engine off the page, `imageOf`, each analysis's `figureOf`, marks), every plot type within a frame at Suo's size, `analysis.picture` and the data guard by marks, `compute.make` and the export's formats, figures in the chat (ids, recipes, equality per domain, the card, transcript schema 2), kept, exported and shared pictures (one encoder, the ZIP, the session's `figure` chunk in three repositories), the connector's card, the tool list measured before and after |
| {ref}`compute-record-reference-mapping` | the reference and its reader (a second dataset never shown, its leases), a method that reads a reference (sources), PCA's means and the projection, the query search, the transform's weights and the vote, the transform mode of the UMAP layout, the method `ingest`, a mapping made again from its recipe, its first-class rows and the golden |
| {ref}`compute-record-integration` | corrections for batches: Harmony's clusters and corrections of a latent space, BBKNN's graph over the search in every batch, ComBat as two tables of the genes in PCA's program, how the next steps take a correction (`mapped: 'replace'`), batch mixing's space before (`compare_to`), Carry over, the note where another field splits the cells as the batches do, their references and what the page took |
| {ref}`compute-record-workflow-agent-atlas` | workflow 4: the chat's agent clusters He on its own and shows it as figure cards, kept, reloaded, exported, shared, applied in Python and R and replayed on Garcia, in three engines; the live runs on Haiku, Sonnet and Opus 5.5 |
| {ref}`compute-record-round-trip` | the round-trip matrix: one case table of every AnnData round trip, run by the three repositories' drivers; an R object read whole by the web app |
| {ref}`compute-record-done-means` | what was asked of Compute, item by item, with what holds it and what still waits |

### What the measurements were taken on

Unless a table says otherwise: an Apple M1 Pro laptop (8 performance and 2
efficiency cores, 16 GB), macOS, on 2026-11-15 (the methods of the first
wave), 2026-11-16 to 20 (Prepare, the matrix pass, no embedding, and the
price, memory and frames of a Prepare run), 2026-11-24 to 25 and 2026-12-01 (the
trajectory), 2026-12-02 to 03 (the fixes after it and the embeddings'
groundwork), 2026-12-07 to 08 (pictures, figure cards and reference
mapping) and 2026-12-09 to 10 (what a handed gang holds, the prices, size factors, the
round-trip matrix); the
browsers are Playwright's
builds (Chromium 158.0.8127.18, Firefox 159.0, WebKit 27.2), "three engines"
means those three, and Node is 26.11.1. The machine was shared with other
work throughout, so **each time is given with the machine's load average
beside it** (a load of 10 is every core busy); byte counts, digests, recall
and counts carry no such noise. A heavy run ran alone among heavy jobs, and
any run whose memory was not known beforehand ran under a guard that would
have ended it at 15% free memory (it never fired).

"The 561,947-cell dataset" is the sample dataset Suo (the developing human
immune system) as the datasets repository publishes it: a priority-ordered
AnnData Zarr with a stored 24-column latent space (`scanvi`, 54 MB) and a
stored neighbor graph of 12,558,296 entries. `n_neighbors` 15 is 14 other
cells a cell (k = 14).

"The PBMC" is 10x Genomics' "10k PBMCs from a Healthy Donor (v3 chemistry)"
filtered matrix (11,769 cells × 33,538 genes, 24,825,783 entries, a 10x `.h5`
stored by cells with every row's genes unsorted), the sample `pbmc10k`.
"Pancreas" is the sample of 3,696 cells × 3,753 genes. "Suo's matrix" is the
561,947-cell dataset's 5,103 genes, stored by genes (43,691,461 entries).

## The pages

Each page is one subsystem, and each opens with an At a glance: what the subsystem is, where its
code and tests live, the dated decisions that bind it, its numbers now, and the pages beside it. A topic stands on
one page, the page of what it changes, whichever wave wrote it; where a page holds parts of several waves, they share
one set of sections (what it does now, the decisions, the measurements, what was tried, the limits, where the code
lives), a later part under a sub-heading of its own in each. A page's numbers are the latest measured; where a later
measurement replaced one, the page says the earlier ones in a line, and {doc}`ledger` keeps the text as it stood.
Pages 02 and 03 hold what several subsystems share: the budgets, the acceptance walks and the tests' tooling (02),
and the numeric library every kernel calls (03). The parts listed under At a glance are the record as each wave wrote
it; the table's last column names the topics a page took in from another part, and the part they came from.

| Page | Its parts | Also holds, from other parts |
| --- | --- | --- |
| {doc}`Methods and the registry <01_methods_and_registry>` | {ref}`the methods and the registry <compute-record-methods>` | a result's words and a push's answer, one home for each shared rule, drift (after the trajectory) |
| {doc}`Budgets and acceptance <02_budgets_and_acceptance>` | {ref}`the budgets <compute-record-budgets>`, {ref}`workflow 3 at full size <compute-record-workflow-refine>`, {ref}`workflow 4 <compute-record-workflow-agent-atlas>`, {ref}`done means <compute-record-done-means>` | workflow 1 (Prepare), workflow 2 (the trajectory on the page), the embeddings' walk; the tests and their tooling (after the trajectory) |
| {doc}`Numeric library <03_numeric_library>` | {ref}`the numeric library <compute-record-numerics>`, {ref}`the embeddings' groundwork <compute-record-embeddings-groundwork>` | limma, TMM and log-CPM, the correctly rounded logarithm, the perplexity search and LISI (quality and the graph tools) |
| {doc}`Neighbor search <04_neighbor_search>` | {ref}`the neighbor search <compute-record-neighbors>` | the search at many neighbours (the embeddings) |
| {doc}`Engine and worker gang <05_engine_and_worker_gang>` | {ref}`the engine and the worker gang <compute-record-engine>` | |
| {doc}`Frames <06_frames>` | {ref}`the page's frames <compute-record-frames>` | frames, the GPU and one Suo opener (workflow 3) |
| {doc}`Matrix pass <07_matrix_pass>` | {ref}`the matrix pass <compute-record-pass>` | |
| {doc}`Computed store <08_computed_store>` | {ref}`the computed store <compute-record-store>`, {ref}`the history's arrays in storage <compute-record-pool>` | kept data made again once (after the trajectory) |
| {doc}`Mounted view and reads <09_mounted_view_and_reads>` | {ref}`the mounted view <compute-record-mounted>` | an element read as parts and a feed read stored, a stored set that cannot be read, a MuData modality with no matrix (after the trajectory) |
| {doc}`Actions and the computed domain <10_actions_and_computed_domain>` | {ref}`the action layer's parts <compute-record-actions>`, {ref}`the computed domain <compute-record-domain>` | |
| {doc}`Run, queue and price <11_run_queue_and_price>` | {ref}`the run, the queue, the price <compute-record-run>` | the price of a method in two parts, a run's own parts (after the trajectory) |
| {doc}`Rows, forms and diagnostics <12_rows_forms_and_diagnostics>` | {ref}`the Compute rows <compute-record-rows>`, {ref}`the Prepare row <compute-record-prepare-ui>` | |
| {doc}`Results travel <13_results_travel>` | {ref}`how results travel <compute-record-travel>`, {ref}`the trajectory's elements <compute-record-trajectory-structures>`, {ref}`the round-trip matrix <compute-record-round-trip>` | |
| {doc}`Writing in place <14_writing_in_place>` | {ref}`writing in place <compute-record-in-place>` | |
| {doc}`Prepare methods <15_prepare_methods>` | {ref}`the Prepare methods <compute-record-prepare>`, {ref}`a file with no embedding <compute-record-no-embedding>` | the median target of the expression values (the Prepare row) |
| {doc}`Trajectory methods <16_trajectory_methods>` | {ref}`the trajectory's numerics <compute-record-trajectory-numerics>`, {ref}`after the trajectory <compute-record-after-trajectory>` | |
| {doc}`Trajectory on the page <17_trajectory_on_the_page>` | {ref}`the trajectory on the page <compute-record-trajectory-page>` | the overlays' settings (after the trajectory) |
| {doc}`Embeddings <18_embeddings>` | {ref}`the embeddings <compute-record-embeddings>` | the embedding references (the embeddings' groundwork) |
| {doc}`Clustering and scores <19_clustering_and_scores>` | {ref}`clustering and scores <compute-record-clustering-scores>` | |
| {doc}`Quality and graph tools <20_quality_and_graph_tools>` | {ref}`quality and the graph tools <compute-record-quality-graph-tools>` | |
| {doc}`Pictures and figure cards <21_pictures_and_figure_cards>` | {ref}`pictures and figure cards <compute-record-pictures-cards>` | |
| {doc}`Reference mapping <22_reference_mapping>` | {ref}`reference mapping <compute-record-reference-mapping>` | |
| {doc}`Communication <24_communication>` | {ref}`ligand and receptor inference <compute-record-communication>` | |
| {doc}`Cell type prediction <25_cell_type_prediction>` | {ref}`cell type prediction <compute-record-prediction>` | |
| {doc}`Tissue <26_tissue>` | {ref}`statistics over a tissue <compute-record-tissue>` | |
| {doc}`Ambient RNA <27_ambient_rna>` | {ref}`ambient RNA <compute-record-ambient>` | |
| {doc}`Copy number <29_copy_number>` | {ref}`the windows, the band, what is kept, the components <compute-record-copy-number>` | |
| {doc}`Surface proteins <30_surface_proteins>` | {ref}`surface proteins <compute-record-proteins>` | |
| {doc}`Perturbation screens <31_perturbation_screens>` | {ref}`perturbation strength <compute-record-perturbation>`, {ref}`perturbed cells <compute-record-mixscape>` | |
| {doc}`RNA velocity <33_rna_velocity>` | {ref}`RNA velocity <compute-record-velocity>` | |
| {doc}`The first analysis's defaults <34_first_analysis_defaults>` | {ref}`the first analysis's defaults <compute-record-defaults>` | |
| {doc}`Ledger <ledger>` | every superseded measurement, as it stood, with what replaced it | |

## Where to change X

The code a change starts in, the page that records why it is built so, and
what else to read or run. Paths are under `cellucid/assets/js/` and tests
are files of `cellucid/tests/`, as in the note above.

| To change | Code | Record page | Also |
| --- | --- | --- | --- |
| Add a method | `app/compute/methods/<id>.js` (`defineMethod`), `app/compute/kernels/<id>.js`, one line in `METHODS` (`app/compute/methods/index.js`) | {doc}`Methods and the registry <01_methods_and_registry>` | {doc}`../17_extension_point_add_analysis_mode` ("Add a Compute method"); `compute-methods-contract.test.mjs` names what is missing |
| A parameter, an option kind, a form control | `app/compute/methods/define-method.js` (`SHARED_OPTIONS`, `INPUT_KINDS`), `app/analysis/options/option-schema.js`, `app/compute/ui/family-row.js` | {doc}`Methods and the registry <01_methods_and_registry>`, {doc}`Rows, forms and diagnostics <12_rows_forms_and_diagnostics>` | `compute-option-kinds.spec.mjs` |
| A default of the first analysis (the genes, their number, the components, the neighbors, by sample or not) | `numerics/programs/hvg-flavors.js` (`USUAL_GENES`, `flavorOf`), `app/compute/methods/highly-variable-genes.js`, `components.js` (`USUAL_COMPONENTS`), `pca.js`, `neighbors.js` | {doc}`The first analysis's defaults <34_first_analysis_defaults>` | the tutorial `h_analysis/16_tutorial_counts_to_clusters`, whose numbers they make |
| An output kind or an element structure | `app/compute/structures.js`, `data/kept/computed-format.js`; its home in an R object, the scanpy and Seurat calls that read it and what follows a renamed column, `data/anndata/structure-homes.js` | {doc}`Results travel <13_results_travel>` | the history golden (`scripts/generate-history-golden.mjs`), both packages' apply |
| A kernel program, the numeric library | `numerics/programs/`, `numerics/` (`det-math.js`, `linalg/`, `linear-models/`, `fft.js`, `space-tree.js`) | {doc}`Numeric library <03_numeric_library>` | the determinism specs (`compute-determinism-*.spec.mjs`), `compute-kernel-examples.mjs` |
| The neighbor search | `numerics/programs/neighbor-search.js`, `neighbor-exact.js`, `neighbor-weights.js`; the WebAssembly build `scripts/build-wasm-numerics.mjs` | {doc}`Neighbor search <04_neighbor_search>` | `compute-validation-neighbors.test.mjs` |
| Workers, transports, the worker count | `numerics/engine/` (`gang.js`, `handoff.js`, `chain.js`, `held.js`), `app/worker-pool/` (`kernel-run.js`, `worker-pool.js`) | {doc}`Engine and worker gang <05_engine_and_worker_gang>` | {doc}`../39_decisions_cross_origin_isolation` |
| The price, the queue, cancel, landing | `app/compute/run.js`, `price.js`, `queue.js`, `landing.js` | {doc}`Run, queue and price <11_run_queue_and_price>` | `compute-run-contract.test.mjs` |
| What a computation reads; the matrix pass | `data/anndata/reader/compute-reads.js`, `data/anndata/reader/matrix-pass.js`, `numerics/pass/` | {doc}`Mounted view and reads <09_mounted_view_and_reads>`, {doc}`Matrix pass <07_matrix_pass>` | {doc}`../20_read_path_architecture` |
| Where values are kept, eviction | `data/kept/computed-store.js`, `computed-results.js`, `room.js`, `catalog.js` | {doc}`Computed store <08_computed_store>` | {doc}`../23_decisions_partial_reading` (kept data) |
| A computed element shown as data | `data/anndata/views/mounted.js`, `app/compute/computed-data.js` | {doc}`Mounted view and reads <09_mounted_view_and_reads>` | {doc}`../20_read_path_architecture` |
| History, undo, replay, out of date | `app/compute/actions.js`, `app/compute/recipe.js`, the `computed` domain (`app/state/domains/computed.js`) | {doc}`Actions and the computed domain <10_actions_and_computed_domain>` | {doc}`../29_action_layer_domains_and_history`, {doc}`../33_decisions_actions_domains_and_history` |
| The rows, the Computed list, the status line | `app/compute/ui/` (`family-row.js`, `computed-list.js`), `app/compute/describe.js`, `diagnostics.js` | {doc}`Rows, forms and diagnostics <12_rows_forms_and_diagnostics>` | `compute-rows.spec.mjs`, `compute-status-line.spec.mjs` |
| Gestures on the plot | `app/compute/ui/gestures/` | {doc}`Clustering and scores <19_clustering_and_scores>` ({doc}`Trajectory on the page <17_trajectory_on_the_page>` for the root's pick) | `compute-gestures.spec.mjs`, `compute-cell-pick.spec.mjs` |
| The PAGA overlay | `rendering/overlays/paga/`, `app/ui/modules/paga-overlay-controls.js` | {doc}`Trajectory on the page <17_trajectory_on_the_page>` | {doc}`../28_decisions_rendering_layers`, {doc}`../36_decisions_figure_export` |
| The session file, the copy, Python and R | `app/history/exports/anndata-copy.js`, `data/anndata/write/`, cellucid-python `anndata_session/_apply.py`, cellucid-r `R/session-apply.R` | {doc}`Results travel <13_results_travel>` | {doc}`../25_decisions_exports`, {doc}`../33_decisions_actions_domains_and_history`; the round-trip cases |
| A round-trip case, its inputs or a mark | `cellucid/scripts/generate-round-trip-cases.mjs`, then `node scripts/sync-shared-files.mjs` | {doc}`Results travel <13_results_travel>` | `anndata-round-trip*.test.mjs`, cellucid-python `tests/test_anndata_round_trip.py`, cellucid-r `test-anndata-round-trip.R` |
| What the web app reads of an R object | `data/anndata/transcode/` (`r-homes.js`, `r-uns.js`, `seurat.js`, `sce.js`) | {doc}`Results travel <13_results_travel>` | {doc}`../09_data_loading_pipeline_and_caching` |
| Saving into the opened folder | `data/anndata/write/in-place.js` | {doc}`Writing in place <14_writing_in_place>` | `anndata-in-place.spec.mjs` |
| Frames during a run | `app/worker-pool/frame-watch.js`, the engine's handoff (`numerics/engine/handoff.js`) | {doc}`Frames <06_frames>` | `compute-never-blocking.spec.mjs` |
| Agents' tools and pictures | `app/compute/actions.js` (tools from the registry), `app/agent/`, `app/analysis/plots/plot-picture.js` | {doc}`Pictures and figure cards <21_pictures_and_figure_cards>` | {doc}`../32_agents_in_the_tab`, {doc}`../34_decisions_agents`; `compute-tools-budget.test.mjs` |
| Ligands and receptors between cell types | `app/compute/methods/liana.js`, `kernels/liana.js`, `numerics/interaction-scores.js` | {doc}`Communication <24_communication>` | `compute-validation-liana.test.mjs`, `compute-communication.spec.mjs` |
| Cell types by a trained model | `app/compute/methods/celltypist.js`, `kernels/celltypist.js`, `numerics/programs/linear-model.js` | {doc}`Cell type prediction <25_cell_type_prediction>` | `compute-validation-celltypist.test.mjs`, `compute-prediction.spec.mjs` |
| What is counted over a tissue | `app/compute/methods/tissue.js`, `kernels/tissue.js`, `numerics/section-tree.js` | {doc}`Tissue <26_tissue>` | `compute-validation-tissue-neighbors.test.mjs`, `compute-validation-neighborhood-enrichment.test.mjs`, `compute-validation-co-occurrence.test.mjs`, `compute-validation-neighborhood-change.test.mjs`, `compute-validation-spatial-genes.test.mjs`, `compute-validation-niches.test.mjs`, `compute-first-class-tissue.spec.mjs` |
| Ambient RNA | `app/compute/methods/decontx.js`, `kernels/decontx.js`, `numerics/programs/decontx.js` | {doc}`Ambient RNA <27_ambient_rna>` | `compute-validation-decontx.test.mjs`, `compute-quality.spec.mjs` |
| Gene programs | `app/compute/methods/gene-programs.js`, `kernels/gene-programs.js`, `numerics/programs/nmf.js` | {doc}`Gene programs <28_gene_programs>` | `compute-validation-gene-programs.test.mjs`, `numerics-nmf.test.mjs`, `numerics-gene-programs.test.mjs` |
| Copy number from expression | `app/compute/methods/copy-number.js`, `kernels/copy-number.js`, `numerics/programs/genome-windows.js` | {doc}`Copy number <29_copy_number>` | `compute-validation-copy-number.test.mjs` |
| Surface proteins | `numerics/expression-values.js`, `app/compute/kernels/cell-totals.js`, `app/compute/methods/value-axes.js`, `weighted-neighbors.js`, `dsb.js`, `numerics/dsb-values.js` | {doc}`Surface proteins <30_surface_proteins>` | `expression-transform.test.mjs`, `compute-validation-value-axes.test.mjs`, `compute-validation-weighted-neighbors.test.mjs`, `compute-validation-dsb.test.mjs`, `proteins.spec.mjs` |
| The methods of a perturbation screen | `app/compute/methods/edistance.js`, `mixscape.js`, their kernels, `kernels/screen.js`, `numerics/programs/pair-distances.js`, `changed-genes.js`, `mixture-classes.js` | {doc}`Perturbation screens <31_perturbation_screens>` | `compute-validation-edistance.test.mjs`, `compute-validation-mixscape.test.mjs`, `compute-perturbation.spec.mjs` |
| RNA velocity; a matrix read beside another; arrows as a result | `app/compute/methods/velocity.js`, `kernels/velocity.js`, `numerics/programs/velocity-ratios.js`, `velocity-arrows.js` | {doc}`RNA velocity <33_rna_velocity>` | `compute-validation-velocity.test.mjs`; {doc}`../28_decisions_rendering_layers` |
| Where velocities lead: the fates of terminal states a person names | `app/compute/methods/velocity-fates.js`, `kernels/velocity-fates.js`, `numerics/programs/velocity-walk.js`, `absorption.js` | {doc}`RNA velocity <33_rna_velocity>` | `compute-validation-velocity-fates.test.mjs` |
| A reference dataset | `app/compute/reference.js`, `reference-source.js` | {doc}`Reference mapping <22_reference_mapping>` | `compute-ingest.spec.mjs` |
| A price held | `tests/browser/helpers/compute-run-measure.mjs` (`timeHeldToPrice`), `tests/browser/compute-scale.spec.mjs` | {doc}`Budgets and acceptance <02_budgets_and_acceptance>` | {doc}`../38_decisions_testing_and_hosted_runners/03_hosted_runners_and_engines` (the tests run alone) |

## Related pages

- {doc}`../17_extension_point_add_analysis_mode` ("Add a Compute method")
- {doc}`../20_read_path_architecture` (the reader, the mounted view)
- {doc}`../23_decisions_partial_reading` (the catalog of kept data)
- {doc}`../24_decisions_graph_edges_at_scale` (the one check of a graph)
- {doc}`../27_decisions_memory_model` (what is counted; the history's share)
- {doc}`../29_action_layer_domains_and_history` and
  {doc}`../33_decisions_actions_domains_and_history` (actions, domains, the
  history)
- {doc}`../37_decisions_analysis` (the analyses' results)
- {doc}`../39_decisions_cross_origin_isolation` (when memory is shared)
- {doc}`../../h_analysis/14_compute_methods` and
  {doc}`../../h_analysis/15_compute_method_reference` (the user guide)

```{toctree}
:maxdepth: 1
:hidden:

01_methods_and_registry
02_budgets_and_acceptance
03_numeric_library
04_neighbor_search
05_engine_and_worker_gang
06_frames
07_matrix_pass
08_computed_store
09_mounted_view_and_reads
10_actions_and_computed_domain
11_run_queue_and_price
12_rows_forms_and_diagnostics
13_results_travel
14_writing_in_place
15_prepare_methods
16_trajectory_methods
17_trajectory_on_the_page
18_embeddings
19_clustering_and_scores
20_quality_and_graph_tools
21_pictures_and_figure_cards
22_reference_mapping
23_integration
24_communication
25_cell_type_prediction
26_tissue
27_ambient_rna
28_gene_programs
29_copy_number
30_surface_proteins
31_perturbation_screens
33_rna_velocity
34_first_analysis_defaults
ledger
```
