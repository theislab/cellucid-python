# Decision record: Compute, sub-clustering, the ladder, drawing on the plot, gene and cell-cycle scores, the dendrogram

## At a glance

- **What it is.** Leiden's sub-clustering (scanpy's `restrict_to`, written as `leiden_R`) and its ladder of
  resolutions in one step; the search the plot's Cut and Separate ask for; the armed stroke and the drawing mode's four
  tools (Cut, Join, Separate, Scrub); gene scores and the cell cycle on one program, with the Gene signature analysis
  on that method; computed columns on the viewer channel; the dendrogram over one hierarchy module and the plots
  ordered by it; the agents' side; the walk of all of it on Suo.
- **Where it lives.** `app/compute/methods/leiden.js`, `app/compute/kernels/leiden.js`, `app/compute/search.js`,
  `numerics/programs/leiden-search.js`; `rendering/stroke-gesture.js`, `app/compute/ui/gestures/`; `numerics/scores/`,
  `numerics/programs/gene-score.js`, `app/compute/methods/score-genes.js`, `score-genes-cell-cycle.js`;
  `numerics/hierarchy.js`, `app/compute/methods/dendrogram.js`, `app/analysis/shared/dendrogram-order.js`. Tests:
  `compute-validation-leiden`, `compute-gestures-contract`; browser `compute-gestures.spec`,
  `compute-clustering-suo.spec`.
- **What binds it.** The decisions are bullets by topic, not dated rows: a refinement is one resolution; a ladder is
  planned once, one recipe a rung; a category a cluster would be named is refused before anything is read
  (`label-taken`); a budget that the program cannot meet with the same bytes is set from the product's median.
- **Numbers now.** At Suo (Chromium, shared) the ladder of 8 resolutions takes 36.9 s (median of three seeds) on 2
  workers; a gene score of 100 genes has a budget of 4 s.
- **Related.** Leiden's program: {doc}`03_numeric_library`. The gestures' rows and the status line:
  {doc}`12_rows_forms_and_diagnostics`. The cut at Suo's full size in workflow 3: {doc}`02_budgets_and_acceptance`.

(compute-record-clustering-scores)=
## Clustering and scores: sub-clustering, the ladder, the cut's search, drawing on the plot, gene and cell-cycle scores, the dendrogram

Wave 3's first lane: Leiden's sub-clustering (scanpy's `restrict_to`, written as `leiden_R`) and its ladder of
resolutions (one step, one result a resolution), the search the plot's Cut and Separate ask for the lowest resolution
that splits two sides cleanly, the armed stroke and the drawing mode's four tools, gene scores (scanpy's module score
and the Gene signature analysis's flavours) and the cell cycle on one program, the activity of a network's pathways and factors, the Gene signature analysis moved onto
that method, computed columns on the viewer channel, the dendrogram over one hierarchy module, the dot plot and the Marker genes
heatmap ordered by a field's dendrogram, the agents' side, the first-class rows that hold every one of them, and the
walk of all of it on Suo at full size. It stands on {ref}`compute-record-methods` (a method declared once),
{ref}`compute-record-numerics` (Leiden) and {ref}`compute-record-pass` (a pass over the matrix).

### What it does now

#### Sub-clustering: Leiden's `restrict_to`

Leiden can cluster only the cells of some categories of a labeling, among themselves, and keep every other
cell's category: scanpy's `tl.leiden(restrict_to=(field, categories))`. The option `restrict_to` is of the
option kind `categories` (`{field, categories}`, null for every cell); its input `restrict` says what null
reads in its own words ("every cell"), where the kind's are Palantir's ("found by the method").

The chain is two steps for every Leiden run:

1. `codes-subset` (new program, `numerics/programs/codes-subset.js`): the scope rows whose code in the
   labeling is one of the chosen ones, ascending, and the codes as read (`parent`), in one unit. With no
   category chosen it reads nothing (the labeling is handed over empty) and runs no phase.
2. `leiden`, with `subset: true` on those rows (the subgraph they induce) when refining, else on the whole
   graph as before. Its subset is linked from step 1.

The result's column is written in the page (`kernels/leiden.js` `refinedColumn`), O(n) over int32 codes:

- a cell of a category not refined keeps it;
- a refined cell in a cluster is `<categories refined joined by "-">,<k>` (scanpy's `rename_groups`);
- a refined cell with no edge to another refined cell keeps its category, which stays in the list only where
  such a cell does;
- the categories are the labeling's in its order, the clusters by falling size in the place of the first
  category refined (in the labeling's order).

The key is scanpy's `leiden_R`, whatever the labeling and the resolution (the owner's word: scanpy's own keys). Refining `leiden_R` writes
`leiden_R` (Replace by default): the run reads the result it replaces; the replaced one leaves the mounted set
and stays in the value's `inputs`, so Undo brings it back and the refining step is not out of date. Keep both
gives `leiden_R_2`; a file's own `leiden_R` makes the usual name `leiden_R_2`. The `code` line always writes
`key_added`. The `uns['leiden_R']['params']` record is scanpy's (resolution, random_state, n_iterations).

The recipe records `restrict_to: {field, categories}` with the field's stored key and the stored category names
in the order named (a legend label resolves to its stored category); a run of every cell records nothing of it.
Its summary says `kept` (cells that kept their category) in place of `edgeless`; `cells`, `largest` and
`smallest` are of the clusters made.

**Colors.** A labeling output may declare `carries: '<input role>'`: its categories hold those of the
field that input read, by label. The landing gives each such category, in every view, the color that view
showed it in, and each new category the category sequence's color of its place where it can be told apart from
the colors kept and given before it, else the next one that can (`data/distinct-colors.js`), as a field made
from another carries its palette (`overlay-internals.js` `carriedPalette`). The colors are read before the mount
(`computed-data.js` `land`, for each obs column the result replaces) because the field read may be the very
column replaced (`leiden_R` refined again), and given after it (`landing.js` `lands`), in the `colors` domain
the computation's step touches: Undo, a session, a copy and a replay hold them as any category color
(`app/compute/carried-colors.js`). An output of numbers may declare `signed`: their sign says something and 0 is none of it (condition enrichment's
log fold change, a chromosome arm's change from the normal cells, an activity, the cell cycle's scores, a module score or mean z-score, not a mean, a median or
UCell's rank). Every column of such an output is drawn in the diverging map `coolwarm` with 0 in its middle until a
person chooses another; on Viridis more and fewer were two shades of one scale and nothing said where 0 was. It is
the column's default, read where it is drawn (`DataState.colormapOf`, told by `computed-data.js` `signedColumnsOf`
which columns they are, and of a column that compares two groups what is above 0 and below it, an output's `ends`,
which the legend says under the two ends of the scale and a figure in its note), and is written nowhere: a map given at the landing reached only a column no view had drawn,
and none of a table's columns, and had to be undone and saved with the field. The new categories are given in one batch (`distinct-colors.js`
`fillDistinctColors`): every color is converted to OKLab once, and each candidate keeps its distance to the
nearest color in use with how many it has been compared with, so a later category compares it only with the colors
given since. Converting both colors at each comparison, a cut of one of Suo's 69 types held the page's thread
about 300 ms as the result landed; the batch gives the same colors (held against the rule applied pair by pair, a
labeling of 100 categories carried from 70: 0.3 ms against 410 ms in Node on the reference machine).

#### The ladder: a sweep of Leiden's resolutions

`compute.leiden` with `resolutions` (a list of numbers, the new option kind `numbers`) is one step that lands one
result a resolution. Each result (a **rung**) is the very result a run at that resolution alone makes: the same
recipe and id, the same name (`leiden` at 1, else `leiden_r<resolution>`), the same bytes. The rungs are computed in
one run of the clustering program: the program already clusters a list of resolutions, one unit a resolution, one
resolution a worker, its draws keyed by the resolution's value (never by its place in the list), so a resolution
gives the same labels alone and in a ladder. A rung already mounted is not computed again, one kept in this browser
is found under its recipe, and only the others run. One Undo takes the ladder back whole; Redo brings it back; a
rung's row in the Computed list runs again as a run of its resolution; a rung evicted for room is made again alone
from its recipe; replayed elsewhere a ladder makes each rung under the names free there.

The mechanism is generic (`defineMethod({sweep: {list, each}})`): a method declares the option holding the list and
the number option each value sets; its kernel lays the ladder's chain out (`sweepChain`) and gives each rung its
share of what that chain made (`sweepSplit`). Leiden is the only method with one.

#### The cut's search

The plot's Cut and Separate (the gestures, below) first ask a **search**: the lowest resolution at which Leiden splits two
sides of what it clusters apart cleanly. The search is a computation on the queue (`app/compute/search.js`): its
turn, its progress and Cancel, a run of kind `search` titled "Resolution search"; it records no step, keeps and
lands nothing. The gesture then dispatches `compute.leiden` at the resolution found, which computes the clusters
again from its recipe (the step recomputes); replaying that step never searches.

The search is planned as the run of the same params would be (`resolve.js` `runPlans`): the graph, the cells, the
seed and the categories refined are those of the step it leads to. A run that would compute a step first (no neighbor
graph) is refused ("Compute neighbors first"), before the search takes a place in the queue: a gesture starts no step
nobody asked for. Its chain is the method's `searchChain` (`kernels/leiden.js`: the run's own two steps, `codes-subset`
then `leiden-search` in place of `leiden`), filled by the reader as a run's chain is (`run.js` `search`), and closed
however the search ends.

**The program `leiden-search`** clusters with Leiden's own phases (`leiden.js` `leidenPhases`: one unit a rung, its
draws keyed by the resolution's value), so each rung's labels are those of a `leiden` run at that resolution alone, and
the step at the resolution found makes the very labels the search judged.
- **The judge.** Of each side, its majority label (a cell with no edge in what is clustered counts as one label of its
  own; of two labels held as often, the smaller) and the share of the side that holds it. A rung **splits the sides
  cleanly** where the two majorities differ and each holds at least `CUT_CLEAN_SHARE` (0.6) of its side.
- **Two ladders, no halving.** First the gesture's ladder (`CUT_LADDER`, 10 rungs), every rung at once; the
  lowest clean rung is the top of a bracket whose bottom is the rung below it; then `CUT_REFINE_RUNGS` (8) rungs evenly
  inside the bracket, every one at once; the answer is the lowest clean rung of the second ladder, else the bracket's
  top. The first ladder's lowest rung, where it already splits, is the answer with no second ladder. No clean rung:
  no answer, which the gesture says plainly.
- **The second ladder's rungs** are rounded to the fewest significant digits that keep them apart and strictly inside
  the bracket (`refineRungs`: 0.11 … 0.19 in (0.1, 0.2)), so a step records a resolution a person reads; the rounding
  is exactly defined (a number's shortest form at a precision), the same in every engine.
- Separate uses the same program over every cell with `SEPARATE_LADDER` and no second ladder (`refine: 0`).

**The sides** are cells of the view (open positions, what the stroke's hit test gives); each is handed to the program
as scope rows, ascending, each once (`search.js` `scopeRowsOf`); a cell the scope does not hold is left out of its side,
and a side left with none is refused. A side cell outside the categories refined is the caller's error: the program
refuses the run.

**Leiden's per-worker memory.** A ladder's clustering worker holds about 211 MiB at Suo: the next level's entries (`netIndex`, `netWeight`, sized at
the graph's 12.6 M entries, 150.7 MB) and 26 arrays by vertex (70.8 MB). The first level above the graph holds 61% of
the graph's entries (summed from the graph), the second 30% (from the graph), every later one a few percent (beside
the one under it). The net arrays stay at the graph's entries: which level is summed from the graph and which from the
level under it is decided by whether both fit the graph's entries side by side, the two ways add the same weights in
different orders, and under that rule two consecutive levels can need every entry of the graph together. Sizing them at
a level's real need would change which levels are summed which way, so it was not done; the room did not bind (a
ladder's 8 workers hold 1.84 GiB of a room of about 7 GiB at Suo). What held a ladder to 2 workers in a measurement was
the browser specs' default device (4 cores, a pool of 2), not memory.

#### The armed stroke and its hit tests

The drawing mode's four tools (cut, join, separate, scrub) need strokes drawn on the plot and read against the cells
the pane draws. The machinery is in `rendering/`, with no tool of its own:

- **Armed strokes** (`rendering/stroke-gesture.js`, `viewer.armStrokes({mode, onStroke, onCancel, onEnd})` →
  `{disarm, setMode, keep}`). While armed, a primary press on a pane draws one stroke (an open line or a closed
  region), handed to the page at the release. A press that never leaves the click slop is no stroke; a region needs
  three vertices, a line two. The wheel, the camera keys, a secondary or middle drag and two fingers move the camera
  as always; no press starts a selection gesture, and select mode and the selection tools keep their state.
- **One plot gesture armed at a time.** Arming strokes ends an armed cell pick (`replaced`) and arming a pick ends
  armed strokes. Both end when the person switches select mode or a selection tool (`tool`), the dataset is replaced
  (`dataset`) and the viewer is disposed (`disposed`); strokes also end on Escape with no stroke under way
  (`escape`).
- **Cancelled strokes** (`onCancel`, the strokes stay armed): Escape during a stroke, a second finger, a cancelled
  pointer, the window losing focus, a mouse move with no button held (the release landed where the page cannot see
  it), the pane's cells replaced or the pane gone (checked at each move and at the release).
- **The stroke handed over** carries its pane (`viewId`, the viewport, view, model and their product, captured at the
  press), its vertices in canvas-local CSS pixels (thinned as the lasso's: a vertex at least 3 px from the last), the
  pointer type and the pane's projection (`projected`).
- **What a stroke selects** (`rendering/selection-gesture-queries.js`): `StrokeBandHitTest` (the drawn cells within a
  band of a line, each on its side), `LassoHitTest` over the same projection (a region), `nearCells` (the cells within
  a radius of a point: Join's ends). `prepareInSlices(query, {signal})` prepares any of them in slices.
- **Drawing**: `drawStroke` draws one path on the selection overlay, with one style table for the lasso and strokes
  (`live`, and `kept`: a stroke the page keeps drawn dimmed beside the next, Separate's first region). The overlay is
  a DOM canvas over the plot: no figure and no picture (`view.picture`, either source) reads it.

#### Drawing on the plot: Cut, Join, Separate, Scrub

The Clustering row offers **Draw on the plot** while its method declares gestures (`defineMethod({gestures})`; Leiden
declares all four). Pressed, the plot is armed with strokes (`viewer.armStrokes`, above) and the row shows four tools,
one status line and, for the Scrub, a slider. Each tool only fills in the options of an ordinary step and dispatches
it as Run does; the step replays with no gesture, Undo takes it back, an agent uses the actions instead (its instructions say so), and the form does the same by hand.

- **Cut.** A line across a cluster of the labeling its pane is colored by, a field of the person's own too (a column
  of an obsm table is `not-refinable`: no run groups the cells by it). The band (24 CSS px each side,
  `CUT_BAND_PX`) holds the pane's drawn cells beside the line, each on its side; the cluster is the category most of
  them hold (ties to the smaller code; a cell of no category counts for none); the sides are its band cells on each
  side. A search (the cut's search, above) clusters that category alone at `CUT_LADDER` = 0.1, 0.2, 0.3, 0.5, 0.75,
  1, 1.5, 2, 3, 5, then `CUT_REFINE_RUNGS` = 8 rungs inside the bracket below the first clean split; a clean split
  is one where the sides' majority sub-clusters differ and each holds at least `CUT_CLEAN_SHARE` = 0.6 of its side.
  The step is `compute.leiden {restrict_to: {field, categories: [cluster]}, resolution: found, resolutions: null,
  key_added: null, if_exists: 'replace', show: true}` over the form's other options (graph, iterations, seed, cells):
  scanpy's `leiden_R`; a cut on `leiden_R` refines it in place. None found: the line says so, nothing is recorded.
- **Join.** A line from one cluster into another: the categories most cells within 16 px (`JOIN_END_PX`) of its first
  and of its last point hold. The step is `category.merge {field, category: start, into: end}`, the legend's merge.
- **Separate.** Two regions, one after the other in one view (the first kept dimmed, `keep`). The cells inside each
  (`LassoHitTest`), a cell inside both counting for neither. With a ladder mounted for the view, the lowest rung that
  separates them cleanly (the search's own judge on the rung's codes, `leiden-search.js` `splitsCleanly`) is colored
  by (`color.by`); none: the line says so. Else the search over every cell at the sweep list's preset (the ladder,
  0.1 … 2), no second ladder; the step is `compute.leiden {resolution: found, …}` under its usual name, shown.
- **Scrub.** A slider over the view's ladder: the mounted rungs of one recipe (`siblingsOf`), those of the rung the
  view is colored by, else the newest mounted. No ladder: one button computes the sweep's preset in one step, priced
  on the line. Before the slider is on, every rung is read and what showing it does over every cell is done ahead, in
  slices (`prepareRung`: the state's `prepareCategoryFieldActivation`, its per-category totals and its centroids for
  the view's layout). A move recolors the view in focus by the rung through the state's coloring setter, at most once
  an animation frame, the latest move winning, nothing recorded. The slider's coalesced input runs at the top of the
  viewer's frame (`frame-phases.js`, "before"), and a rung the page holds is shown there, synchronously, so that frame
  draws its colours; a rung the page let go since (its memory wanted elsewhere) is read and prepared first, and a move
  made meanwhile is shown once that read ends. What only reflects the coloring (the page's view refresh: the legend,
  the Color by menus, the field actions) is drawn once that frame has ended, on the task after it
  (`runAfterNextFrame`, then `onNextMacrotask`), once however many rungs were shown in it (`reflect`); letting go (pointer released, the
  slider left, 120 ms after a key, a history move through the dispatcher's settler, another action on the coloring
  starting) records one `color.by` with `recordObserved`, as the camera records a drag. It is observed at the let-go,
  with the recolor of the rung let go as its `after`: recorded once the view shows that rung, nothing where it does
  not (a newer move took over, the mode closed), and from the let-go on the history's idle, a move and an action on
  the coloring wait for it. A release first runs the slider's move no frame has run yet (`flush`): the release is the
  window's `pointerup`, which comes before the slider's `change`, so a drag whose moves and release land before a
  frame is drawn ends on its last rung; only the release runs it (the decision below). A key's move is observed at
  the key, at its rung, with its let-go (120 ms after the keys rest, or any let-go above) as `after`; a newer key's
  move takes over, and the older resolves `false`. Reduced motion: the readout follows each move, the view is
  recolored once at release.
- **Ends.** The toggle, Escape with no stroke under way (the viewer's; the Scrub, which arms no stroke, has the mode's
  own capture-phase Escape by `isPageEscape`), a highlight tool or select mode, a cell pick armed by any row, another
  dataset, the method changed, the row taken down or out of sight. The mode ending stops a search under way; a step
  already dispatched runs to its end.
- **One at a time.** A stroke while another's work (hit test, search, step) runs is refused on the line ("One at a
  time: wait or Cancel"); the search's progress and Cancel are the row's queue line.
- **Which pane.** The labeling is the one the stroke's own pane is colored by (each pane of a grid its own). A cut's or
  a separation's step shows its result in the view in focus, so a stroke in another pane selects that pane first
  (`view.focus`, its own step, as a click on the pane is).
- **What a stroke came to, as a key.** Beside its words, each outcome says what it is (`words.js` `StrokeReason`):
  `no-labeling`, `not-refinable`, `no-cluster`, `one-side`, `none-found`, `off-cluster`, `same-cluster`,
  `empty-region`, `other-view`, `no-rung`, a step landed (`split`, `joined`, `colored`, `separated`), and the mode's
  own `busy`, `refused` and `cancelled`. The status line holds it as `data-reason` (empty while it says what to draw
  or what runs), which the browser walks read instead of the words.

#### Gene scores in the numeric library, and the program `gene-score`

**Gene scores have one implementation, in `numerics/scores/`.**

The arithmetic of a gene score lives in the numeric library, once (`numerics/scores/`), and Compute's program
`gene-score` computes with it; the Gene signature analysis scores through that program (below). Its modules:

- `column-moments.js`: a gene column's moments as the analyses take them: the Neumaier step `neumaierStep`, the one
  compensated sum of the analyses (`math-utils.js` `compensatedMean` and the markers' per-group sums call it),
  `describeSample`, `sampleSumOfSquares`, `columnStd`; and the same sums kept incrementally, seven numbers a gene, fed
  a gene's entries in ascending position in any pieces (`addMomentEntry`, `momentStateMean`, `addSquareEntry`,
  `momentStateSquares`).
- `controls.js`: the module score's controls: the expression bins (`expressionBinsInto`), the mulberry32 draw read
  bin after bin, `controlsInto` by var position in scratch it is handed (a program's unit makes nothing), and
  `roundHalfEven`.
- `cell-scores.js`: a cell's score one value at a time: the single-precision mean, the double-precision affine mean
  (the mean z-score, and a module score's two means), the module score.
- `ucell.js`: UCell's cell functions (sort a cell's set values, count an entry, the ranks, a set's score).

**The program `gene-score`.** Scores every cell of a scope from a matrix pass, read by cells or by genes, with the
analysis's bits: mean, median, mean_z, module, ucell. A score sums in its recipe's gene order, never a cut's:

- By cells a row is whole in its block: its set values are gathered by slot and scored at once; a module score's
  controls are added as the row's genes come (ascending: var order).
- By genes a block holds whole genes in var order: the set's entries are held, gene after gene (`collect`, one unit a
  block, at the offsets the plan has from the block's count), and each row unit then adds them to its cells in the
  set's order, a chunk of 64 cells at a time; a module score's controls are added per cell as their genes come; UCell
  holds each cell's set values, sorted, and its rank counters (its context's form).
- A module score reads every gene (its means and bins are over the stream's genes) in two traversals: the moments,
  then (the controls drawn by one unit) the scores. The mean z-score's moments are a compensated mean and a two-pass
  centred sum of squares: by cells two traversals before the scores, by genes one (a gene is whole in its block).

#### The score methods: gene scores and the cell cycle

Two methods of the Scores family. **Gene scores** (`score-genes`, scanpy's `tl.score_genes`) score each cell for one
gene list: the module score (the list's mean less the mean of control genes drawn from the same expression bins), or
the Gene signature analysis's other flavours (mean, median, mean z-score, UCell). They write `obs['<score_name>']`
(float32; the list's name made portable by default, scanpy's `score` where there is none) and `uns['<score_name>']`, a
record: `params` (flavour, values, target, control size, bins, seed, rank cutoff as the recipe has them), `gene_set`,
`genes` (scored), `control_genes`, `missing_genes`, `constant_genes`, each by name. **Cell-cycle scores**
(`score-genes-cell-cycle`, scanpy's `tl.score_genes_cell_cycle`) write `obs['S_score']`, `obs['G2M_score']`,
`obs['phase']` (categories `G1`, `G2M`, `S`), `obs['phase_agreement']` (the share of the control draws that give the
cell its phase; scanpy has no such column) and `uns['cell_cycle']` (the parameters and, of each list, the same
record); one set of keys, a suffix moving all. Both run one program, `gene-score` (above), the cell cycle twice then
`cell-phase` (new).

#### The activity of pathways and factors

**Activity** (`ulm`, decoupler's `mt.ulm`) scores each cell for every source of a network of genes: the
t statistic of the slope of a line fitted over every gene held, the gene's value in the cell against its weight for the
source (0 where it is no target). The network is a file of the library (PROGENy, CollecTRI), a person's own file, or
edges a call hands over; the input kind `library` names it, and the recipe holds the file's digest. It writes
`obsm['<network>_ulm']` (a data frame of the cells, float32, a column a source), on request
`obsm['<network>_ulm_padj']` (Benjamini-Hochberg over the sources of the cell), and `uns['<network>_ulm']` (parameters,
the file with its version and terms, the genes missing, the targets of each source).

The program (`numerics/programs/ulm.js`) needs three sums a cell and, per source, the sum of weight times value over its
targets. Only stored entries add to them, so its work is the entries that meet an edge, plus the cells times the
sources. Read by cells, a row is scored as it passes, after a traversal that finds the genes held. Read by genes, the
sums of the cells are held, **a part of the cells at a time**: as few parts as fit half of the memory left once the
tables are counted (`takesRoom`), a traversal a part. The table is written in place, permuted from the traversal's
order to the scope's within its own memory (`placeRows`).

A table of hundreds of columns is kept in blocks of 4,096 rows, column after column (`computed-format.js`
`FrameBlocks`): one column of a block is one page of the checksums, so coloring by one source reads that source alone.

#### UCell in parts of the cells, and the module score's time

`gene-score` (`numerics/programs/gene-score.js`) scores UCell from a matrix read by genes **a part of the cells at a
time**. A cell's ranking context (its set values sorted, where each set slot landed, its two rank counters over the
K + 1 gaps, its stored entries: 16 K + 12 bytes a cell) is held only for a part's cells: each row unit's rows are
taken `partRows` at a time; for each part one traversal writes the part's set values (`ucellSet`), they are sorted
(`ucellSort`), a second traversal counts every gene's entries of the part's cells against them (`ucellCount`), and
the part's cells are scored (`ucellScore`). A cell's score depends on its own entries alone, so no byte depends on the
parts; where the run holds the stream resident (as it does at Suo), the parts read the matrix once.

The parts are as few as keep a part's context within the bytes of the values the stream holds of the same cells
(4 bytes an entry): what UCell holds of its own then grows with the matrix, as the stream does, not with the cells
times the list. At Suo with 100 genes: 6 parts of 342 rows of each 2,048-row unit; the context is 152 MB where it was
906 MB.

Each phase that a flavour's run never calls now reads nothing of the stream (`reads` says so): the handed-over
shares of a stream are cut by every phase that reads it, so UCell's stream was held in three cuts on handed-over
buffers (the unused `genes` and `collect` phases split its blocks by genes and whole) where its own phases split it
once, by rows.

#### Gene signature on the score method

The Gene signature analysis no longer scores cells itself. Its Run dispatches `analysis.run`, whose implementation
requires one `compute.score-genes` step a set (`analysis-modes.js` `computes`, Gene signature's `signatureComputes`):
the set as the gene list (its genes as typed; the method matches them by the one name rule), the analysis's method and
its options under the method's names (`ctrl_size`, `n_bins`, `random_state` for the module score; `max_rank` for
UCell), `cells: 'all'`, `key_added: null` (the set's name, made portable), `if_exists: 'replace'`, `show: false`. Each
is a step of its own, grouped with the run's step under "Run an analysis"; a step whose recipe is mounted finds its
result as it is and computes nothing; one of another recipe replaces the field (Undo brings the earlier back). The
result it reads is the one that answers the step, not the one asked in the step's words (`scoreResultOf`): a set scored
in Compute with Automatic values, or with an option of another flavour changed, is the same score. The
analysis then reads each score field at its pages' or groups' cells (`MultiVariableAnalysis.signatureOfScores`: the
scores there, and the statistics `_computeBasicStats` made before) and draws them as before. A person's Run, an agent's
`analysis.run`, a session's "computed again on open" and a replay take that one path.

Its result holds, per set, the field and the result id it read, the genes scored, the controls, the constant and the
missing genes (the result's `uns` record), and each group's statistics; and the groups' cells. No score array: the
scores are the field's. Restored (a session, a history move), it reads the fields again. A field removed or holding
another result's scores since makes the shown result stale (a reason of its own beside the provenance's) and a
restored one held, unshown, with the reason on its line, until it is run again: drawn from the field now it would show
other scores than its statistics. A result whose scores are not made in this browser (a session opened elsewhere) is
held the same way: a restore computes nothing, and reading the field would; Run computes it.

#### Computed columns on the viewer channel

Every obs column a Compute method wrote and the reader presents beside the file's own (Leiden's
labels, a QC metric, a pseudotime, a score) is a result on the viewer channel: kind `categorical` or `continuous` as
the page lists the field, origin `computed`, id the key the page finds it by (`obs/<key>`, a modality's per-cell
column `obs/<modality>:<key>`), its meta's `key` the name it is shown under (a rename travels; the id does not move).
A notebook's `viewer.pull(adata)` (Python) and `cellucid_pull(object, viewer)` (R) write it under its key, a
categorical with the colours it is shown in, governed by `fields` as the person's own fields are. A column the open
file stores whole (an element an in-place save wrote) is the file's own and is not sent as computed.
(`app/viewer-host/results.js`, `data/viewer-protocol.js` `VIEWER_RESULT_ORIGINS`.)

#### The dendrogram and the one hierarchy module

The method `dendrogram` (scanpy's `tl.dendrogram`) joins the groups of a labeling into a tree by the correlation of
their mean cells in a latent space, and writes scanpy's `uns['dendrogram_<groupby>']`: the linkage matrix, `groupby`,
`use_rep`, `cor_method`, `linkage_method`, `categories_ordered`, `categories_idx_ordered`, `dendrogram_info` (scipy's
`dendrogram` record: `icoord`, `dcoord`, `ivl`, `leaves`, `color_list`, `leaves_color_list`) and
`correlation_matrix`, under the new structure `uns.hierarchy` (a dict that follows its labeling, as PAGA's
`uns.abstraction` does), so `sc.pl.dotplot(…, dendrogram=True)` reads it as its own. Options: the groups (Automatic as
PAGA's: a clustering, else the first categorical field, else Leiden made first), the latent (PCA made first where
none), the columns used (`n_pcs`), the correlation (Pearson, Spearman, Kendall) and the linkage (complete, average,
single).

It runs one program, `group-means` (units over grains of cells, then over blocks of four columns, then one unit that
links), over the one hierarchy module, `numerics/hierarchy.js`, moved from `app/analysis/operations/
hierarchical-clustering.js`; the dot plot's group order and the Genes panel's heatmap use the same module.

#### The dot plot and the heatmap ordered by the dendrogram

The dot plot (Group order: Dendrogram) and the Marker genes heatmap (Show: Clustered, its group axis) order their groups
by their field's dendrogram when it has one, as `sc.pl.dotplot(…, dendrogram=True)` does, and otherwise as before (the
groups clustered by the plotted genes' means). One record reader (`data/anndata/dendrogram-record.js`,
`readDendrogram`) and one order rule (`app/analysis/shared/dendrogram-order.js`) serve both plots. The record is read
through the reader's `readUns`, so a file's own `uns['dendrogram_<groupby>']` (scanpy's) and a computed one mounted by
the reader are read by the same path; the comparison module's computed link gains `readUns` (the shown adapter's), the
one way an analysis reads a record of `uns`, stored or computed. A contract test reads scanpy's record from the
clustering fixture and the same values computed and mounted (`dendrogram-order-contract`), and the first-class matrix's
`uns.hierarchy` row walks the dot plot ordered by it on both twins.

Where the record does not hold (below), the plot orders as without one and its line turns amber, its (i) saying why:
"Not by the dendrogram dendrogram_cell_type: Computed by the 4 groups obs['cell_type'] had; it now has 3. Compute it
again on the column as it is now. The groups are clustered by the plotted genes' means instead." The order says why
as a key too (`DendrogramOrder`'s `reason`): its record cannot be read or drawn (`unreadable`), it is of another column
(`other-column`), it was computed by other categories than the column has now (`stale`, with how many groups it
`recorded` and how many the column has `now`, equal where only their order changed), or a plot column is several
categories together (`pooled`); a restored result's order is held to the same shape (`isDendrogramOrder`). Groups
left out of a plot (a subset, a group with no cell in the plot's cells, groups not tested) keep the record's order
among those shown, and the heatmap draws the record's tree cut to them.

Without a dendrogram the dot plot's groups are clustered on the analysis workers, by the Genes panel's engine
(`genes-panel/clustering-engine.js` `clusterMatrix`: its pairwise-distance blocks and its agglomeration, each a worker's
task), over the groups' means of the plotted genes (a group none of whose cells has a value of a gene counts as 0 there),
correlation distance, average linkage. Its arithmetic is `numerics/hierarchy.js`'s, so the order is the one the page's own
clustering gave. The page hands the workers the run's gene-major sums and measured counts as they are; each worker
divides them and reads the groups by column itself (`clusteringItems`), so the page's thread makes no pass over the
groups × genes (why: the analysis decision record, the dot plot's group clustering). What it does do is copy them into
each worker, and the pool posts those copies in tasks of their own once a task has copied for its budget, timed at the
machine's rate (`app/worker-pool/worker-pool.js` `DISPATCH_CLONE_BUDGET_MS`; the analysis decision record, the
workers' copies paced by time). The means are float64: in float32
two groups' distances tie where float64 tells them apart, which changes the order.

#### The agents' side: `compute.result` by a field, refusals that name what was read, the price of required steps

**`compute.result` with `by`.**

What it does: `compute.result {result, by}` answers, beside the result's own numbers and tables, one table for each
column of the cells the result wrote (`obs.labels`, `obs.numbers`, `obs.counts`, `obs.flags`), a row for each category
of the field `by` among the result's cells, and the cells in no category last as `(no group)`:
- a column of numbers: `group, cells, mean, median, q25, q75, without_value`, the groups by falling mean. The same
  numbers and the same rules as the by-group diagnostic's table (quartiles by numpy's linear rule, each group's order
  statistics selected on an analysis worker); one implementation, `diagnostics.js` `tableBy` beside `byGroup`, the
  per-group helpers (`valuesByGroup`, `quartilesByGroup`, `groupedNumbersRow`, `groupOrder`, `groupsOfCodes`) shared.
- a labeling: `group, cells, <column>_<category> …, without_value` (a crossing, as `pd.crosstab`), the groups by
  falling cells. A category's column is prefixed by the column's key, as the fates table prefixes its lineages, so no
  category name can collide with `group` or `cells`.
- `top` cuts each table's rows; `of` says how many there are.

Both columns are read at the result's cells: a labeling and the field as the dataset presents them now (a renamed or
merged category counts under its name now, as the dendrogram's and the ladder's tables count), a column of numbers as
the result holds it (exact; `obsAtScope` would hand float32).

Why by falling mean, not by median as the by-group diagnostic draws: under "names and summaries only" the median and
the quartiles are withheld (they are one cell's own value), and an order by them would still say their ranks; the mean
is sent. The rows an agent reads first under `top` are where a score is highest.

Refused, in a sentence naming them: a `by` that is no categorical field of the cells, the dataset's, a computed one or
the person's own (those there are listed), and a result that wrote no column of the cells (the dendrogram, a PCA, a graph: their own tables answer).

The data guard: `compute.result` was already classified (its tables' columns by name, `SINGLE_CELL_COLUMN`), so the
`by` tables' `median`, `q25` and `q75` are left out under the switch and the means kept; a `by` field whose groups an
agent shaped by naming cells is refused (`SHAPED_INPUTS['compute.result']`).

Tried and dropped: answering `by` through `field.summary` (it summarizes any field by a categorical already, computed
columns included). It reads every open cell rather than the result's, gives min and max rather than quartiles, has no
crossing of two labelings, and would make `compute.result` dispatch a read; one table builder in `diagnostics.js` serves
both the diagnostic and `by`.

**A refusal of the data names what the run read.**

A program refuses with a code and facts only (`KernelRefusal`); a category is a code there. `refusalSentence(method,
refusal, read)` now hands the words what the run read of its inputs (`filled`, by role and part, as the kernel is
handed it: a labeling's `codes.categories`); the plan hands nothing. The run keeps what its fills answered beside a
program's refusal (`run.js`, a `WeakMap` by the refusal), so `ended` words it with them. The dendrogram's
`groups-without-cells` names the first category with no cell, and how many there are (the program reports the first
code and the count; naming every one would change the program's facts, and so every kept dendrogram, for a sentence).

**Defects found on the way, fixed at their cause.**

- **The dendrogram could not be stored on a page.** Its kernel's `elements` called `subarray` on outputs the page's run
  hands over as handoffs (`run.js` `madeContext`); the kernel examples passed because their harness
  (`tests/helpers/kernel-examples.mjs` `runOnChain`) read every output into an array before `elements`, which the
  product does not. Fixed twice over: the kernel declares the leaves and the colours it names categories and colours
  by among its `reads` (read into the page), and the harness hands `elements` the outputs as the engine made them and
  reads each handoff of the elements afterwards, as the store does. Every kernel example passes; the old kernel fails
  the harness in both transports.
- **`compute.result` (and the Computed details) of any gene score failed**: a gene list's recipe input names no key
  where its genes were found by the axis's index (`var_names`), and `describe.js` took a null key for "read nothing",
  which a gene list has no words for. A gene list's input now says what its genes were found by (`var_names`,
  `raw.var_names` or `var['<column>']`), in its option's row after the set.

**The strict share of the agents' tools (`agent-providers.test.mjs`).**

OpenAI's strict mode lets a call name no parameter a tool does not list. A Compute method's tool lists its main options
and takes every other option of the method by name (`compute_options` lists them), so it is never strict: one a method,
by design. The share ("most tools are strict") now counts only the tools loose for the other reason (an optional
property whose null already means something, which a schema can avoid), and the test holds that only a Compute method's
tool takes parameters it does not list.

**The price of a run's required steps.**

An action whose run requires others first (Gene signature's `analysis.run` scores each set with `compute.score-genes`,
each a step of its own under the run's go-ahead) was asked about with its own estimate only. An estimate may now name
the actions its run requires (`requires: [{type, params}]`, as the implementation's `requires` stage will name them);
the dispatcher estimates each by its own owner's estimate (Compute's price) and adds them: time and bytes summed, the
words of each after the run's own ("first Compute gene score (373 cells · about 1 s); …"). The heavy-work card shows
them, and the person's heavy-work permission judges the sum. Why the estimate names them rather than the dispatcher
calling `requires`: Compute's `requires` stage opens the run (its ticket, its timing) and is called once per dispatch.

#### First class: the golden history, the first-class rows, scanpy reads the copy

- **The shared golden history holds every clustering and score.** A branch "Clustering" from the tip of "Embeddings"
  records, each a step: Leiden restricted to two clusters of the first clustering (`leiden_R`, the T and NK cells'
  clusters "1" and "2" refined together); a ladder of three resolutions (0.25, 0.75, 1.5: one step, one result a rung,
  each rung the result of a run at its value alone); the dendrogram of `leiden_R` in the trajectory's diffusion map;
  the cell cycle of two lists of the golden's genes (one gene the matrix lacks); and Gene signature run in a window,
  the score of every cell it requires first a step of its chain (said "…, for Run an analysis"), the two grouped as
  the chain groups them. A branch "Cut" from that tip records the step the drawing mode's Cut makes: a sub-cluster of
  `leiden_R` refined again at the resolution its search found, `key_added` none, Replace, shown — so `leiden_R` is
  replaced in place and the view colored by it. Python, R and the browser's copy are held to the same rows and values.
- **Differential expression between two computed sub-clusters is a first-class walk** (`differential`) of the
  sub-clustering row (`leiden_R` against `leiden_R_2`): between the two largest sub-clusters of the refined category, each
  side its sub-cluster's cells, every gene tested and ranked, the run up to date as it lands. On the computed twin, other
  sub-clusters computed under its key put the run out of date, and Undo of that brings it up to date again. Each walk
  takes back its own steps, so the next one asks a recipe of its own.
- **Each result says its scope** (`computed.results[].scope`: the digest of its cells, or none for every cell): Gene
  signature's score is of every cell, as its run asks (`cells: 'all'`), the other results of the T and NK cells.
- **Overwrite is part of the shared sequence.** The cut's tip is applied with `overwrite` after the clusterings':
  its `leiden_R` replaces the one the sub-clustering wrote (`replace` rows, "Written by an earlier apply from another
  computation; replaced."), and `uns['cellucid']['computed']` drops the sub-clustering, which holds nothing any more.
  `computed.elements` is what every tip applied in order leaves; `computed.replaced` what the cut replaced, by the
  result that wrote it, so a writer checked after the clusterings' tip is held to the sub-clustering's own values.
- **A structure that follows its labeling is one rule, whatever made it.** The copy's and the packages' note for an
  element whose groups no longer match its column said "Compute PAGA again on it." for every such element — a
  dendrogram included. It now says "Compute it again on the column as it is now." for every one; the PAGA overlay keeps
  its own words (`pagaAligned`'s `again`). The golden pins it: the cut's tip on a fresh object leaves the dendrogram of
  `leiden_R` out ("Computed by the 11 groups obs['leiden_R'] had; it now has 13. …").
- **First-class rows.** A fixture of 400 cells of four planted types with scanpy's stored twin of each element
  (`scripts/generate-clustering-fixtures.py`, in the GPL reference environment: scanpy's Leiden needs igraph): a
  refinement (`leiden_R`), a ladder's rung (`leiden_r0.5`), a module score, the phase and the S score, and
  `dendrogram_cell_type`. The rows walk each as the file's own twin is walked; new walks: a legend merge, the Scrub's
  slider over the rung's ladder, Gene signature reading the score it scored (computing nothing), and the dot plot of
  `cell_type` ordered by the dendrogram (`dotplot`: the computed twin's and the stored twin's, each saying it is its
  own). The Marker genes walk
  takes its "another result" and "other clusters" runs from the row's own fixture.
- **scanpy reads the copy.** `scripts/check-scanpy-reads-copy.py` reads a saved copy as scanpy does:
  `sc.pl.dotplot(…, dendrogram=True)` says whether it read the dendrogram the copy holds or computed its own (scanpy
  writes the one it computes under the key, so the record held is the one read only if it is still there), each column
  drawn on the embedding, and cellucid-python's apply of the saved session compared with the copy element by element.
  The clustering spec runs it on Pancreas.

**Found while proving it (each fixed at its cause).**

- **An empty list in a record was a number in cellucid-python.** The web app's element writer writes a list of
  nothing as text (`string-array`: every item of none is text); cellucid-python kept a bare `[]`, which anndata writes
  as an empty float64 array — so a gene score's `constant_genes`, the cell cycle's, and QC flags'
  `outlier_thresholds.groups` (older: its golden values never held the type of an empty list) differed from the copy
  once written. `_record` now holds an empty list as an empty array of text; the golden test checks the type of every
  empty list (3 failed before, 201/201 after). Found by `check-scanpy-reads-copy.py` on a Pancreas copy.
- **The matrix's R objects took the fixture's column names as R names them.** The walk built its
  SingleCellExperiment and Seurat object with `DataFrame()`/`as.data.frame()` defaults, which make `T markers`
  `T.markers`, so the session's copy of the column found none. They keep the file's names now (`check.names = FALSE`,
  `optional = TRUE`).
- **The Share dialog offers Intermediates only when the session holds one**, so the Pancreas test shares through
  `history.share` with every value.

#### Accepted on real data: Suo and Pancreas

`compute-clustering-suo.spec` walks the lane as a person does on Suo (every one of its 561,947 cells, its stored 2-D
UMAP colored by `cell_type`) and on Pancreas, in Chromium, Firefox and WebKit: the cut, Undo and Redo of it, the join,
two regions separated by a search over every cell and again by the computed ladder, the ladder scrubbed by the pointer
and a key, each of those steps undone and dispatched again with no gesture and found to make the same thing; a gene
set typed and scored, the view colored by it; the cell cycle refused at Suo with Run off naming the genes its lists
find; the dendrogram of `cell_type` ordering the dot plot of all 69 types; on Pancreas the cell cycle scored
(`S_score_2`, `G2M_score_2`, `phase_2` beside the file's own scores) and colored by the phase. A refusal is read by
the names it gives, never its words. It times nothing: the scale spec times Suo.

What it found on Suo:

- Whether a line splits a cell type depends on where it falls in the view: the clean-split rule (each side's majority
  label at least 60% of its cells) decides it. On the 2-D UMAP from the sample's published view, a line across the long
  axis of each of the four types that cover most of the plot (Mid erythroid, Iron recycling macrophage, Monocytes,
  LYVE1+ macrophage) gives no clean split, and from the default camera the first of them splits. The walk cuts along a
  line computed to split ("Drawing on the plot" below).
- The refinement keeps the type's name on the cells with no edge to another cell of the type (147 of Primitive
  erythrocyte's cells; its two largest parts hold 13,742 and 6,045), as the module says; every other part is
  `<type>,<k>`, and every other cell keeps its type.
- Tirosh's lists find 0 of 43 S genes and 2 of 54 G2/M genes in Suo's 5,103: `PIMREG` (the list's `FAM64A`, renamed)
  and `GAS2L3`. The first count, 1 of 54, matched without the renamed symbols.
- A result that writes several fields is shown by its first: the cell cycle colors by `S_score_2`; the phase is chosen
  in Coloring & filtering as any field is.

### Decisions and why

#### Sub-clustering: Leiden's `restrict_to`

- **The chain is always two steps.** The methods contract holds that every input visible at the defaults is
  read by the default chain (an input left to none is handed over empty, as Palantir's terminal states are).
  A step of no category runs no phase (`plan` returns at once, `work` states no call), so a Leiden of every cell
  costs one more step of the chain's plan and nothing of the data.
- **The subset is sized at plan time.** A link takes its source's length, so `codes-subset` writes exactly the
  chosen cells. The plan already counted each named category's cells in the scope (`resolve.js`
  `placedCategories`); it now hands them over (`cells`) with every stored category of the field (`all`). A run
  whose codes hold another count is refused by the program (its codes are not the plan's).
- **The column is assembled in the page.** Its categories depend on the clusters made and on which refined
  categories kept a cell, known only after the clustering; one O(n) pass over int32 codes. The labeling's codes
  reach the page through `codes-subset`'s `parent` output (a read of an output; inputs are not read back).
- **A category a cluster would be named is refused before anything is read** (`label-taken`): a labeling that
  holds `3,0` when `3` is refined would get two categories of one name. scanpy puts the cells of both in one
  category; Cellucid refuses, naming the category. It needs the field's categories at plan time (`all`).
- **Recipe ids of every Leiden result move once**: the recipe holds the new input `restrict` (read of nothing
  for every cell), and the kernel's code fingerprint moved. Kept results are made again once; the golden history
  was regenerated.

#### The ladder: a sweep of Leiden's resolutions

- **The outcome of a ladder lists its rungs** (`rungs: [{resolution, result, name, arrays, …numbers}]`, ascending)
  beside the single shape, only where a method declares a sweep. Every reader of what a step made
  reads it through one pair of functions (`computed-value.js` `resultsMadeBy`, `arraysMadeBy`): staleness by result,
  the part of the computed value a step made or read, the Computed list, the pushes, a replay's names. The history
  keeps a ladder's rungs in a step's summarized outcome (`history.js` `summarizeOutcome`). The action's result
  schema is `oneOf` the two forms.
- **The part a step made is `{made: [ids]}` for every step**: the design note's `{results}` is the shape of the part
  a step read, which `computedPart` could not have told apart. Parts are computed from outcomes when compared, never
  stored.
- **Planned once, a rung a value.** The inputs, cells and shape of a ladder are resolved once; each rung's recipe,
  keys and id are then made by the same function a single run's are (`resolve.js` `planAt`), its keys decided after
  the lower rungs' (Keep both numbers them apart; Replace replaces a mounted result of a rung's name). The ladder is
  one method of the run (`sweepPlanOf`): its chain computes the rungs not mounted (for a price, those not kept
  either).
- **The labels are read into the page once and split by rung** (`resolutions × cells` int32, 18 MB for 8 rungs at
  Suo), since a handed-over output crosses once and a rung's column is a view of it. A single run still hands its
  labels to the store without the page holding them.
- **Refused:** `restrict_to` with `resolutions` (a refinement is one resolution; the option's own check says
  why), a name given with a list (each rung is written under its own usual name: derived from the sweep, for any
  method), a value twice, none, or one not above 0. No count limit: the price says the cost.
- **Shown:** with Show when done, the rung at the value a run takes by default (resolution 1), else the nearest, the
  lower of two as near; the others land as results not asked to be shown, all in one mount.
- **The queue and the price say one step**, "Leiden · 8 resolutions" (the values its chain computes).
- **The ladder's diagnostic**, "Clusters by resolution", reads the rungs of the ladder its result stands in (the
  mounted results of the method whose recipes differ only in the resolution and the keys: same graph, cells and
  seed), a bar a rung of the number chosen (clusters, modularity, largest, smallest), its own bar marked; its table
  each rung. A diagnostic declares this read (`reads: {siblings: 'resolution'}`).
- **A spec waits for a run asked to have landed and been recorded (2026-12-06).** `compute-rows.spec.mjs` waited for
  `queue.whenIdle()`, which resolves at once while a Run just clicked still asks its price or plans (its run joins the
  queue only when it prepares), then for the Computed header, which comes before the step is recorded; its ladder
  test then read the history one step short. Not a product gap. The helper every Compute spec shares
  (`tests/browser/helpers/compute-workflow.mjs` `idle`, which `compute-rows` had copied) waits for
  `actions.whenPrepared()` (from the dispatch to its recorded landing), then the queue (runs with no dispatch: a
  result made again, a search), then the history's idle. The ladder test's Undo now follows the landing directly:
  during the race, the Computed section opened was recorded before the ladder's step, so a later Undo reached the
  ladder; opening the section after the landing is a step of its own.

#### The cut's search

- **No halving.** Whether the sides split is not monotone in the resolution: Mid erythroid splits
  at 0.2, not at 0.3, again at 0.5; halving converges on a boundary, not the lowest. Fixed rungs in parallel cost less
  as well (measured before the build: a second ladder of 8, 1.16 s, against six halvings' 4.07 s).
- **A clean split**: at higher resolutions the sides scatter over many clusters and their majorities differ on noise
  (a homogeneous type has only such splits); requiring each majority to hold a share of its side keeps the answer
  meaningful. The share is a recorded recipe constant of the gesture (`CUT_CLEAN_SHARE`), passed to the program.
- **The step recomputes**: the search's labels are not kept; the restricted run at one resolution is about
  0.6 s on one worker at Suo's largest type, and a step made from its recipe alone replays anywhere.
- **One program for the clustering**: `leiden.js` exports its shape (`clusteringShapeOf`), buffers
  (`clusteringBuffers`) and phases (`leidenPhases`, each unit at the resolution the program using them gives it); no
  byte of `leiden` moved (every example's labels and summary compared before and after).
- **A search is a run of the queue**, not an action: it answers numbers, and an agent uses the actions instead
  (`compute.leiden` with `restrict_to` at resolutions of its choosing, or `resolutions`).
- **Arrays a kernel hands its chain from the page** (`chain.js` `MethodSteps.given`: the sides) are filled as they
  are, at their own length; nothing else in the run's machinery knows a search.

#### The armed stroke and its hit tests

- **One projection for every gesture (`ProjectedCells`).** The lasso projected a pane's drawn cells under the camera
  captured at its press and bucketed them in 4 px screen tiles; that pass is now its own class, and the lasso, the
  stroke's band and the cells near a point are its users. A cell's tile position is computed once per gesture, in
  float64, by the same arithmetic as before, and kept beside the tile order (`xs`, `ys`): the lasso reads the very
  numbers it used to compute again for every triangle it was near, so its answers are the same bit for bit (the
  existing lasso contract, unchanged, and a new case comparing a lasso over its own projection with one over a shared
  projection, vertex by vertex), and its moves are about three times cheaper. The positions are computed again in
  the placing pass rather than kept per cell between the passes, so no cell-sized array of positions is held.
- **The pane capture is one method** (`HighlightTools.capturePaneAt`), used by the lasso, proximity and strokes. It
  was written out twice (lasso, proximity); the stroke would have been the third copy. Its status
  (`paneCaptureStatus`: current, refiltered, stale) is read by the stroke at each move and at the release.
- **A filter changed under a stroke** is read at the release: the stroke's cells are projected again, under the
  press's camera, as filtered then. The lasso retires its gesture on a filter change (its preview would be stale
  mid-drag); a stroke has no preview, so nothing needs retiring and the person's stroke is kept.
- **The side of a cell** is that of its nearest point on the stroke, walking it from its first vertex, y down the
  screen: on a segment, the sign of the cross product (positive the right hand); at a vertex where the stroke
  turns, the outer side of the turn (the cells whose nearest point is a vertex lie in the wedge outside the turn: for
  a hairpin, ahead of its tip); at a straight or reversing vertex, the incoming segment's sign. A cell on the line,
  or nearest one of the two end caps, has no side. Distance ties go to the earlier segment; every answer is in
  ascending cell order. A cut's sides are therefore the two halves of the band either side of the person's line, and
  the band's cells past the ends are not taken as either.
- **Escape** is the viewer's (a capture-phase listener on the window, so it runs before select mode's own and is
  stopped there): with a stroke under way it cancels it; else it ends the strokes, and select mode stays on. A dialog
  or a field keeps its own Escape. The page-wide rule is one predicate, `utils/key-ownership.js` `isPageEscape`,
  which the selection tools' and the pick's Escape now read too (each held a copy).
- **Under a pointer lock** a press stays the camera's: the pointer does not move on the screen, so no stroke can be
  drawn.
- **The click slop** is the pick's (`pressSlopPx`: 4 CSS px a mouse, 8 a finger or a pen, the farthest the press
  went): a press that is a click for the pick is no stroke.

#### Drawing on the plot: Cut, Join, Separate, Scrub

- **What a gesture fills is declared, never named** (`GESTURE_NEEDS`, `gestureOptions`): a gesture is refused at
  declaration where the method lacks what it fills (a labeling it writes; for Cut and Separate the kernel's search and a
  sweep; for Cut one `categories` option an input reads; for Scrub a sweep list with a preset). So the UI names no
  method or option: the resolution is the sweep's `each`, the ladder the list's preset, the restriction the one
  categories option. The scrub's ladder is the preset (`LADDER_RESOLUTIONS` stays private to `methods/leiden.js`).
- **The separation's judge is the search's.** Over a mounted ladder the page judges each rung's codes by
  `splitsCleanly`, the rule the program's `report` applies: a ladder computed and a search give the same answer for the
  same regions (the spec draws the same regions both ways and reads the same rung).
- **The scrub's preview is the state's setter, not `color.by` dispatched per move**: a dispatched move would be a step
  each; the preview follows the camera's pattern (owner changes first, one observed step at the settle).
- **A tool's step goes through the dispatcher** with the person as origin, so it is a person's step like Run's.
- **Status line words are of a known length**; category and field names, the rungs tested and the sentence of a
  refusal are behind the toggle's (i) (the one interface rule: one short line, detail behind (i)).
- **The let-go is observed at its event, its recolor as `after` (2026-12-06).** A change whose step is known only once
  some work ends is observed at its event with that work as `recordObserved`'s `after`, never recorded after awaiting
  the work. The history counts it from the event on (`pendingObserved`): `history.idle`, a move (`exclusive` awaits
  `observedRecorded`) and an action on its domains (`before` awaits `observedRecorded(taken)`) wait for it; work that
  resolves `false` says the change never came to be, and nothing is recorded. Before, `letGo` awaited the recolor and
  only then called `recordObserved`: between the release and that call nothing counted toward any idle, so
  `whenRecorded` (the dispatcher's idle, then the history's) resolved and the gestures spec read the history one step
  short in WebKit; an action on the coloring started during a let-go could also apply before its step. Every other
  caller of `recordObserved` (`camera-controls.js`, `settings-actions.js`, `layout-actions.js`,
  `sidebar-controls.js`, `view-controls.js`, `dockable-accordions.js`, `figure-export-ui.js`,
  `cinematic-camera/index.js`) calls it synchronously from the event, and `analysis/actions.js` passes its work as
  `after`. The drawing mode's strokes dispatch after awaits (a search, then a dispatch), but the search is the queue's
  long work, which an idle passes by design; the specs wait for the stroke's status line, said once the dispatch has
  recorded.
- **The release sees the pending move; a key is observed at the key (2026-12-06).** The Scrub learns of the slider's
  moves through its frame-coalesced `onInput` and lets a drag go on the window's `pointerup`. When the drag's input
  events and the release all landed before a frame ran (WebKit under load, once in the wave's gate's 12 runs;
  reproduced 2 of 2 with frames 250 ms apart), the release found no scrub under way (`scrubbing` still false) and
  cleared `dragging`; the slider's `change` then ran the pending move, which the Scrub took for a key's and let go
  120 ms later, outside the idle. The slider field exposes its batching's `flush` (`createSliderField`), and the
  release calls it before `letGo`, while `dragging` still says the move is the drag's. Tried and dropped: the flush
  inside `letGo` for every let-go. WebKit blurs a focused range input at the press, after the press's own `input` (a
  probe of the event order in the three engines: pointerdown, mousedown, input, then blur, in WebKit only); the
  blur's let-go then ran the press's move, recolored to it and recorded a step mid-drag (the reduced-motion step of
  the gestures spec failed in WebKit). The key path had the same gap by construction: a key's step was observed only
  when the settle fired, so `history.idle` asked after a key resolved with no step; a key's move is observed at the
  key with its let-go as `after`. Every other control that batches its input to a frame was checked: each acts on
  its own `change` with the latest value, flushed or read there (the slider field of `controls.js`, the outlier
  filter, whose `pointerup` only redraws and leaves a thumb holding an uncommitted value alone, velocity, PAGA, the
  legend's range, the highlight page and category colors), or flushes at its own `pointerup` (the camera path's
  transport bar, the analysis window's resizers, the floating panels' drag); the strokes take each vertex at its
  event. None but the Scrub ended on an event before the batched move ran.
- **An outcome carries what it is as data (2026-12-06).** What a stroke came to (`StrokeReason`, `data-reason`) and
  why a dendrogram orders no group (`reason`) are keys beside the words, so a test, and any caller, tells one outcome
  from another by the key, never by the sentence: before, a cut whose band held no cluster and one whose cluster lay
  on one side were both "Draw across the cluster", which no test could tell apart, and the walks' helper
  decided between a split and a miss by matching the line's words. The words a person sees are unchanged; no key
  revealed a wrong one.
- **A Scrub move shows its rung in the frame it runs in (2026-12-12)**, its rung prepared when the slider turns on;
  the view's refresh is drawn after that frame. One rung's recolor ran as the microtasks after the viewer's frame
  callback: the rung's preparation (totals, centroids: 8–10 ms on a rung's first visit at Suo), the colour write, the
  view refresh (1.4–4.9 ms, every move) in one burst of 21–36 ms of script, the colours drawn a frame later. Chromium
  at Suo, shared: frames of 50–55 ms in about 1 run of 10. Not chosen: accepting the frame as measured (a frame of the
  page's own about 5 ms over the bar, 1 run in 10).
- **The walks start a join's line and draw a region where the gesture reads the category, found from the cells
  (2026-12-20).** A join's end and a region read every drawn cell near the point, in front and behind (`nearCells`,
  `LassoHitTest`); the pick shows only the front one. The specs' helper (`drawing-gestures.mjs` `heartOf`) places
  the drawn cells by the pane's own projection (`getViewRenderState` at the pane's size, its principal point at
  `projectionCenterNdcX`) and takes the place where the category is most of the cells within the gesture's reach
  (`JOIN_END_PX`, `REGION_HALF`), among those the pick shows it at: where a person sees the category and the gesture
  reads it. The middle of the category's picked places held only while a layout put no other cluster behind it: on
  Pancreas rebuilt on the server, its starting view in 3-D, the line from Pre-endocrine's middle read Ductal.
- **The walks cut along a line computed between two parts of a cluster (2026-12-22).** A line across a cluster's middle
  splits it only where the view puts a boundary between two of Leiden's parts under it. The walks drew that line on the
  largest clusters in turn, as a person tries the next, and so held by the camera: with Pancreas on the default view
  every one of the four ran inside one part (Pre-endocrine's two sides 100% and 98% the same one), where "no clean
  split" is the right answer; on its published view three of the four did. The specs' helper (`drawing-gestures.mjs`
  `cutCluster`) dispatches the cut's own step at a resolution of the cut's ladder and undoes it, places the drawn cells
  as `heartOf` does, and draws the line whose two sides two of those parts hold with the most cells to spare, a cell
  the pointer's rounding could move counted against its side. The cut's search tests that resolution, so it must
  answer it or a lower one, which the walk holds too. Where no line would split any cluster, the walk fails with each
  cluster's cells and parts and its best line's two sides. Not chosen: more clusters tried (each miss is a search of
  ten clusterings and proves nothing), or a camera set by the spec, which would hold only until the data changes.

#### Gene scores in the numeric library, and the program `gene-score`

- **Every flavour that reads its stream more than once has an example on no cell (2026-12-12)**: the module score,
  the mean z-score and UCell each read an empty stream on two or three traversals, run by every check that runs the
  program's examples (the planner's `kernel-run-contract`, the program comparisons, the determinism record).
- **The controls are streamed, not held.** The design held the set's and the controls' entries; a module score's
  controls are summed in var order, which is the order a pass meets them by cells (a row's genes ascend) and by genes
  (blocks ascend), so each cell's control sum is made as the genes come. Only the set's entries are held, and only by
  genes.
- **The hold is bounded before the run.** A program's buffers are sized from its shape, so the set's entries need a
  bound: the stream's own `entries` when the stream holds the set's genes alone, else the caller's `heldEntries` (a
  module score streams every gene; its kernel passes the set's entries as the reader counts the set as a selection).
  A run that meets more refuses, naming `heldEntries`. By cells nothing is held.
- **Collect is one unit a block.** Its writes are declared from the plan alone (the engine's contract), and the held
  offsets of a block's genes are known only from the block's own count (the `genes` call's partial). One unit writes
  the block's held range; on handed-over buffers its member is delivered the whole block (one share more of each
  block read by genes, nothing on shared memory).
- **UCell reads the values the recipe names.** The analysis ranks the stored values (normalising and log1p change no
  rank, but log1p's float32 rounding can make ties); its byte comparison runs the program on stored values.
- **A module score with no control** is the set's mean, as the analysis gives it (13 of the 54 module sets of the
  byte harness's fixtures find none); the summary says `controls: 0`; scanpy refuses there, which the method's differences say.
- **First rates.** No method runs the program in the page yet, so its rates were measured in one thread in Node on
  Pancreas beside `matrix-totals`' phases on the same stream and stated at matrix-totals' Chromium rates of the same
  kind (a grain's rows, a row unit's, one unit) times the measured ratio. Its work is counted in entries read as
  stored: an entry made in the transform counts four (det-math's log1p), a UCell entry or set value one a step of
  its rank search (⌈log2(K + 1)⌉), a median's set value three. The first page run's own rates replace them.

#### The score methods: gene scores and the cell cycle

- **The gene list is an input kind of its own (`geneList`)**, named by a `gene-sets` option of one set (`single`). Its
  genes are matched to the gene names of the axis of the matrix read (`adapter.geneNamesOf`: the data mapping's gene
  names column where the axis has it, else the index; unique, as the app lists them) by the one name rule of the
  analyses (`resolveGenes`: exact, by case when exactly one name folds to it, an Ensembl accession of another version),
  so a score and a Gene signature of one list read the same genes. A gene asked twice is scored once (the analysis's rule; the design
  said "refused", the code never refused it). The plan places the list (`shape.geneLists[role]`: found genes in the
  list's order, the missing ones, their entries over the scope); the run hands it over as `listed` (var positions in
  the list's order: a stream of every gene) or `order` (each gene's place among its ascending positions: a stream of
  the list alone), with the axis's names as the fill's answer (they name a module score's controls in its record).
- **The recipe holds the list under its option** as `{name, genes}` with the found genes, and the missing ones under
  `<option>_missing`, not in the recipe's input (`recipe.js` needed no change): a result made again from its recipe
  finds the same names again, refused where one is gone; the record, an output, is a function of the recipe.
- **Renamed symbols.** The three symbols of Tirosh's lists HGNC renamed (MLF1IP→CENPU, FAM64A→PIMREG, HN1→JPT1) are
  matched under the current name when the old one finds nothing; part of the one rule, so Gene signature matches them
  too. Pancreas finds `Cenpu` this way (21 of 43 S genes, 33 of 54 G2/M).
- **The cell-cycle lists ship as data** (`data/gene-sets/cell-cycle.js`, from scvelo 0.3.4's BSD-3 copy, human
  symbols). The two list options are left to Automatic (null), which reads them: an option of one gene set may say the
  set its null reads (`automatic`, as a labeling or a matrix says what its Automatic reads); the form draws that set,
  and an edit makes a set of its own. The gene-set editor offers them as built-in sets.
- **scanpy's control rule for the cell cycle** (scanpy's own rule): two module scores, each its own draw from every gene with the
  same seed, `ctrl_size = min(len(s_genes), len(g2m_genes))` of the lists **as given** (found and missing). Its lines
  hand scanpy the lists as given (found names, then the missing), so scanpy's control size is the same.
- **A phase says how sure it is.** The draw of the controls moves every cell's score together, and decides the phase of
  a cell near a border. The cell cycle draws its controls `PHASE_DRAWS` times, by the seed and those after it, in the one
  read of the matrix (`gene-score` `draws`: the scores of each draw are, bit for bit, those of a run of that seed).
  Scores and phase stay the seed's, so they are what one draw gives; averaging the draws would be another method than
  scanpy's. `phase_agreement` is the share of the draws that agree with the phase, and the summary has the fewest and the
  most cells of S and of G2M over them.
- **A cell-cycle run where either list has no gene in the matrix is refused**, the refusal naming the genes
  found of each; scanpy fails on an empty list. On Suo: "of the 43 S phase genes it holds none, of the 54 G2/M phase genes 2 (PIMREG,
  GAS2L3)", PIMREG found through the rename.
- **A module score with no control** keeps the list's mean, with a note.
- **The values** are an option of every method that scores (`SCORE_VALUES_OPTION`, `kernels/scores.js` `scoreValues`):
  Automatic, or named (stored, normalized, log1p, normalized · log1p; normalizing needs counts and is refused on a
  matrix of none). **Automatic is counts log-normalized whatever is shown** (the owner's rule for every computation on
  counts), and any other matrix as stored: of raw counts a mean follows the cell's depth and the list's few
  highest genes, and a cell's phase the noise of a few counts. The analyses that show
  a gene's values (coloring, filters, Detailed, Correlation) follow Expression values; nothing that computes a result
  from many genes does. A result is out of date when the target it was normalized to changes, not when the display
  does. UCell reads the values as stored (a rank is moved by neither transform).
- **The matrix** left to Automatic is the mapped one (`MAPPED_MATRIX_OPTION`, `automatic: 'mapped'`), not the counts
  first as `MATRIX_OPTION`: a score is of the matrix a person looks at. `candidates.js` `matrixRead`, the form and the
  plan read the option's `automatic`.
- **A UCell rank cutoff that leaves the list no room** (`maxRank ≤ (K+1)/2`) is refused before the run, in the
  method's words, as the program refuses it.
- **The held entries** of a module score read by genes (the list's entries over the scope) are counted by the plan
  from the reader's facts of a pass over the list's genes; a price of another share scales them by the matrix's
  entries (`of`).
- **Diagnostics**: the distribution of each score (the existing `distributions` builder); the cells of each phase are
  the cell cycle's summary.
- **Phase of a cell with no score**: none (scanpy calls it S). Phases compare float32 scores (scanpy float64).

#### The activity of pathways and factors

- **Automatic values are the scores'** (above): a line's t statistic of raw counts follows the depth of the cell.
- **A gene counts when a scoped cell has a value of it.** decoupler counts a gene with any stored entry, a stored zero
  too; a matrix with none stored gives the same numbers in both.
- **The adjusted p-values are off by default** (the owner's word): they double the table, and activities are compared
  between cells by their scores.
- **The first `top` genes a pathway are offered for the networks listed in the order of their evidence**, PROGENy alone
  today (`kernels/ulm.js` `RANKED`): those whose file gives each pair's adjusted p-value, to which `library-contract`
  holds the list, since the form offers the option before the file is read.
- **Two genes of a network that are one gene of the data count once, with the weight of the one named as the data names
  it**, else of the first listed: one function for this method and Enrichment (`data/library/network-genes.js`), by one rule
  with a cell type model's genes (`same-gene.js`).
  decoupler matches exact names, so a network of an earlier name before the one in use gives that weight there too (1.44
  for both networks in decoupler 2.3.1), and it refuses a pair listed twice; fgsea counts a gene once a set. In PROGENy
  and CollecTRI at most five pairs meet so in human or mouse, none with two weights. *Weighed against:* the first listed
  whatever its name (another weight than decoupler's); the mean of the two (a weight no file holds).
- **The whole table is held in memory** and the price says so before the run, in place of spilling parts to disk:
  its rows are put in the scope's order in place, which needs all of them.
- **On handed-over buffers each worker holds the table**, so a large one runs on fewer workers there.
- **A table colors the view by its first source** when it is shown; one looked at stays through a run again. All of
  its sources are in one searchable list in the result's row, one list a table.

#### UCell in parts of the cells, and the module score's time

- **Parts, not a smaller context alone.** The context of a cell is K floats sorted, K slots and 2 (K + 1) counters;
  narrowing its types would save at most a quarter, and on handed-over buffers every member's arena then held the whole
  arena, its context included (known regressions, "on handed-over buffers every worker holds the whole arena"), so the
  count grew with the members: 6.40 GiB at Suo on 7 workers. Taking the cells in parts bounds it on both transports.
- **The part's rule follows the stream, not the room.** The planner (`kernel-run.js` `planFor`) chooses workers by
  the room and does not know a program's parts, and a program's shape does not know its transport or members. A rule
  of the program's own shape keeps the share rule (`whole`): for a share of the cells the cells and the entries scale
  together, so the parts and each part's context do too. Against the stream's **values** (4 bytes an entry), not its
  entries (8): at 8 bytes Suo took 3 parts and the model counted 3.34 GiB on eight handed-over workers, over the bar.
- **Two traversals a part, not one more for all.** Collecting the list's entries once (as the other flavours do,
  `genes` and `collect`) and making each part's values from them would take one traversal fewer a part, but `collect`
  reads whole blocks on one member, so on handed-over buffers a resident stream would be held in three cuts
  (1,053 MB at Suo) instead of one (351 MB). Each part's `ucellSet` reads by row units, as `ucellCount` does. Where
  the stream is resident (the plan holds it where the room does), the second and later traversals read nothing.
- **A unit's rows are the same in every part.** A call's reads may follow its block alone (`share.js`: what a
  member is handed of a block is cut once for every traversal), so a part is a slice of every row unit, not a run of
  row units: unit u reads its whole rows in every part and counts those of the part.
- **The module score's 2 s.** Measured in the page (below), the module score at Suo is the page's read of Suo's whole
  matrix: the program's phases take about 0.5 s and run beside the read, all but about 0.1 s of them. The 2 s budget
  cannot be met with the same bytes in the program: the budget is set from the product's median.

**Why the prototype measured before the build was faster.** It read Suo's chunk files from the disk in Node, each of 8 workers its own
contiguous share of the genes, and inflated them with Node's native zlib: a traversal took 0.40 s (warm cache), and
its 1.08 s held two traversals (the totals and the gene means) and the score (0.23 s). The page reads Suo from the
test host over loopback HTTP: 5,334 chunk requests a traversal (16,384-element zlib chunks of `X/data` and
`X/indices`) at five under way, which the host answers about one every 0.4 ms ({doc}`07_matrix_pass`, "a pass's requests
are priced at no less than what the host took"): 2.1 s or more a traversal before any decoding. The reader's own time
was 0.25 to 0.37 s of it. A file picked from this computer reads in 0.93 to 2.1 s a traversal in Chromium (the
table of full traversals).

#### Gene signature on the score method

- **One implementation** (the owner's rule): the analysis's five flavours are the method's, its numbers the
  program `gene-score`'s. The analysis's Method choices are the method's flavour option's (`SCORE_GENES.options`),
  in its order (module first); `analysis.signature.set` moved to version 3 for that order.
- **Finding a step's result.** A mounted result keeps the action as it was dispatched (`asked`); a set's score is the
  result mounted with its step's request with the action's defaults, whatever it asked of `show` and `if_exists`
  (`shared/signature-scores.js`). After the step, exactly one is: a step whose recipe was mounted made none, one of
  another recipe replaced it under the same key. Matching by the plan (the resolver's id) would need the compute
  handle in the analysis; the request is in the state already.
- **Two sets of one field name** (`CD4/CD8` and `CD4_CD8` are both `CD4_CD8` once made portable, compared folded as a
  folder is) would have the second replace the first's field: Run is refused, naming both, until one is renamed.
- **No cell sample first.** The analysis took a first pass on a sample of the open cells when that paid; its work is
  now reading fields and summarizing, the scores' work is Compute's (with its own price and progress), so it runs
  once on every open cell. Its estimate for an agent's heavy-work question is null (Compute's steps are priced and
  asked about as the run's requirements).
- **`analysis.run` reads `computed`** where the mode computes (`reading`), so a step of it is stale when a score it
  read changes; its declared `reads` gained `computed`.
- **The person's Run is a dispatch** (`ComparisonModule.requestRun`, set by `analysis/actions.js`), so its compute
  steps are recorded and grouped as an agent's are; the line at Run says the run from the click, through the scores.
- **A restore never computes.** The analyses' rule (a result is never a reason to read a column whose values are not
  here) holds: a result whose scores are not made here is held, said, and given back as it was.
- **The viewer channel's `analysis` origin removed**: its one user was the signature, whose scores reach a
  notebook as computed columns (below); the protocol's example of a continuous result is a user field now.

#### Computed columns on the viewer channel

- *Read for the channel only when its values are here.* A computed column the page has not read is read in the
  background to be sent only when its result is made in this browser (`computed-data.js` `statusOf(id).made`).
  Reading one that is not would have the reader's not-made answer make it again: a computation nobody asked for,
  started by a notebook being connected. Such a column reaches the host once the person has it made (Make on its row,
  colouring by it).
- *Sent once, kept while released.* The page releases inactive fields' arrays (`state/managers/field/residency.js`;
  every inactive field when the tab is hidden). A computed column sent and released since stays as the host holds it
  (no removal, no read, nothing sent) until its result (Replace, made again) or its meta (name, categories, colours)
  changes; then it is read and sent again. Without that, every tab switch would read and send every computed column
  again (two megabytes a column at Suo's size).
- *The result kind follows the page's field.* A boolean `obs.flags` column is listed by the page as two categories,
  so it goes as `categorical` with the colours shown; a count (`obs.counts`, a nullable integer) and a number go as
  `continuous`. The note's plan ("flags continuous") was written against the store's encoding; the host gets what
  the person sees.
- *A field whose read fails is not read again.* Any field read to be sent (a person's restored field, a computed
  column) whose read fails is reported once and not read again until the page lists it anew. Before, a user field
  whose read failed (a pushed column restored without its values) was read again every 120 ms for as long as the
  page was open: the read's end scheduled the next pass, which read it again. The contract test holds both kinds.
- *The `analysis` origin is gone.* Its one user was the Gene signature's scores and sets
  (`registries/derived-results.js` owner `signature`); once the signature scored through `score-genes` (below) its
  scores are computed columns, and the origin was removed from the protocol in the three repositories.

#### The dendrogram and the one hierarchy module

- **Bit for bit with scanpy, not to float rounding.** Every number of the record equals scanpy 1.11.5's (pandas
  2.3.3, scipy 1.16.3) on the references' platform (Linux on x86-64, the server's image on an AMD EPYC 9745 node,
  `amd_epyc_9745`: {ref}`compute-record-prepare`) on Pancreas' `clusters` (every column and the first 10 of
  `X_pca`) and Suo's 69 cell types on `scanvi`, for each of the three correlations and three linkages: 27
  configurations. That needed three things the plan did not know:
  - **The means are float32 Kahan sums.** pandas' `group_mean` of a float32 frame sums in float32 with Kahan's
    compensation, cell after cell, and divides in float32 (`_libs/groupby.pyx`). A float64 sum rounded once (the
    first reading) differs in 111 of Pancreas' 400 means. The program sums each column of each group in
    float32 (`Math.fround` on every operation), cells in order, one unit a block of columns, so the sums do not
    depend on the workers; a group's count is cast to float32 as pandas casts it.
  - **Each update is rounded as the references' platform rounds it: twice (2026-12-20).** pandas' Pearson
    (`nancorr`'s Welford loop: `meanx += 1. / nobs * dx`, `covxy += (vx - meanx) * dy`) and scipy's average update
    (`(n_x d_xi + n_y d_yi) / (n_x + n_y)`) are compiled loops. Their x86-64 wheels round each update after the
    product and again after the sum, which is what JavaScript's `a * b + c` does. Their arm64 wheels (an Apple
    silicon Mac) contract each update into a fused multiply-add, which rounds once, so scanpy there can differ in the
    last bit: on the Mac the loop rounded twice differed from pandas in 28 of 64 Pancreas entries, and only
    `fma(n_x, d_xi, n_y·d_yi)` matched all 144 of scipy's linkage cases. The references are made on x86-64 because
    that is where the project runs now: the server's image, one CPU type, the platform every reference of a
    third-party package is written and checked on (the Mac that made the first ones is gone). So the dendrogram
    rounds twice, like the plots, in plain arithmetic, and the exact fused multiply-add that emulated arm64
    (`numerics/fused-multiply-add.js`) went with it. An item's running mean, deviations and sum of squares are its
    own, so a pair costs one dot product.
  - **Ties are scipy's.** Spearman's and Kendall's correlations of 24 columns tie often (Suo: 1,352 and 2,201 equal
    distances), and the old agglomeration (the global minimum, ties to the smallest numbers) then made other merges
    than scipy. Pancreas and Suo hold such ties, so scipy's algorithms are ported statement for statement: `nn_chain` for
    complete and average, `mst_single_linkage` for single, then its stable sort by height and its `label`. They are
    the module's one linkage, for the plots too.
- **Spearman and Kendall are exact on any platform.** Spearman's ranks are half-integers centred on `(N + 1) / 2`,
  whose products and sums are exact; Kendall is scipy's tau-b (pandas calls `kendalltau`), counted in integers and
  divided by two square roots in scipy's order (the pair's smaller item first).
- **Leaf order is scipy's everywhere.** A node's smaller child is drawn first, so the dot plot's dendrogram
  order and the heatmap's leaves are scipy's. Pancreas' Pearson/complete order moves from Ductal, Ngn3 low EP,
  Ngn3 high EP, Pre-endocrine, Epsilon, Beta, Alpha, Delta to Ductal, Ngn3 low EP, Ngn3 high EP, Delta, Beta,
  Alpha, Pre-endocrine, Epsilon (scanpy's). No existing test or spec pinned an order that moves.
- **One Pearson, one rounding.** The plots' correlation distance is one minus the same pandas Pearson, by the same
  functions, and their average linkage is scipy's update, each update rounded twice as the dendrogram's: two items'
  correlation is the same double in a plot and in the dendrogram.
- **The cells' order.** The reader hands a computation the cells in their original order
  (`cellucid_original_position`), the order of the dataset a Cellucid-ready file was prepared from; the reference
  is computed in that order. scanpy reading a priority-ordered file sums its means in the stored order, which differs
  in the last bit of 42 of Pancreas' 400 means and 38 of Suo's 1,656.
- **Refusals.** A category with no counted cell among the cells of the run is refused, by its place and the
  count (`groups-without-cells`); one category is refused (`one-group`; scipy links two or more); more columns than
  the latent holds (`too-few-columns`). A cell whose latent row is not finite is left out of its group and counted
  (`non_finite`), as the app's other latent methods leave such rows; pandas skips a missing value alone and sums an
  infinite one.
- **A constant group** (its mean the same in every column) has correlation 0 with every other and distance 1, the
  module's rule; pandas answers NaN, which scipy's linkage refuses.
- **The link runs in a worker, making nothing.** The correlation, the linkage and scipy's drawing are written as
  `…Into` functions over buffers the program declares (offsets in its scratch, no view, no object), so the link unit
  obeys the engine's rule that a unit makes nothing; the plots call allocating wrappers of the same functions.

#### The dot plot and the heatmap ordered by the dendrogram

- **The dot plot's clustering of its groups runs on the analysis workers, by the Genes panel's engine** (2026-12-10). It
  ran on the page's thread as one task, and the work grows with the square of the groups. The Genes panel already clusters
  on the workers with the same arithmetic, so one engine serves both plots. Not chosen: slicing it on the page's thread
  (the agglomeration is one sequential loop over every merge), and a second worker path for the dot plot.
- **Which record.** Of the field's column: the dendrogram the person computed of it last (the newest computed result
  whose `uns.hierarchy` element is by that column, whatever its key), else scanpy's key `dendrogram_<column>`. scanpy's
  key alone would never take a dendrogram the person computes beside a file's own (`dendrogram_cell_type_2`: a file's
  own key is never replaced) or one under a name given. Where both exist the plots take the person's; scanpy reading a
  saved copy takes `dendrogram_cell_type` unless told `dendrogram='dendrogram_cell_type_2'` (the dot plot's page says
  so).
- **Which column.** The field's own column by the name the dataset gives it (a renamed field by its `_originalKey`),
  then, for a field the person derived from a column (a merge or a grouping of categories, `_sourceField`), that
  column: a merge makes a field of its own (`cell_type (merged)`), and its plot must say the dendrogram of `cell_type`
  no longer holds rather than say nothing. A modality's field (`rna:cell_type`) reads its modality's `uns` (`ownRef`),
  as scanpy run on that modality writes it.
- **When it holds.** Its leaves must be the field's categories in order, a category renamed in this browser counting as
  itself (the dataset's names, `_originalCategories`): `paga-record.js` `pagaAligned`, the one rule every element that
  follows a labeling is held to (the copy, the PAGA overlay). Merged, added, removed or reordered categories make it
  stale, said as above.
- **Groups left out** keep the record's order among those shown; the heatmap's tree is the record's cut to them, each
  merge of two shown branches at its height, a branch holding one shown group being that group. scipy's leaf order
  (each node's first child first) is kept by the cut, so the order is the record's filtered and the tree never crosses
  its leaves. A column of several categories (the Genes panel's pooled small groups) is no leaf: stale, said.
- **The record is checked** as scipy's `is_valid_linkage` checks a linkage (each child a leaf or an earlier node, each
  node joined once, finite heights ≥ 0, sizes the sum of the children's), the leaves a permutation each named once,
  and `categories_idx_ordered` equal to the linkage's own leaf order (what scanpy writes by construction; a record
  whose order is not its linkage's would draw crossing branches). `groupby` of several columns (scanpy's combined
  categories) orders no one field. A defect is said, never thrown.
- **When it is read.** Only when the order is Dendrogram (at the run, and at each redraw of the shown result), so a run
  ordered as in the field never reads it (and never makes a computed one not in this browser); read at each redraw, a
  dendrogram computed after the run is taken when the order is switched to it. The dot plot keeps the decision with
  its result (sessions restore it), and the run keeps its grouping (`summary.grouping`: the field's columns and
  categories, each group's category; `summary.groupCategories`) so a redraw matches the record to the groups the run
  made, not to the field as it is later. The golden history's marker results record the same two, so a restored
  result is matched as a fresh one is. The heatmap reads it at each clustering (a restored result is clustered
  again).

#### First class: the golden history, the first-class rows, scanpy reads the copy

- The cut is its own branch, not the last step of "Clustering": the sub-clustering's result is then at a tip, so each
  package's walk over the tips names every result the file carries, and the replace is applied (with overwrite) on an
  object an earlier apply wrote, which is the case the three writers must agree on.
- The dendrogram is computed in the diffusion map (15 columns), not the stored 2-column embedding: in two columns every
  pair of groups correlates by ±1, which makes every height 0 or 2 and the order a tie.
- The cell cycle's lists in the golden are of its own genes (it holds none of Tirosh et al.'s); the clustering
  fixture holds the first ten genes of each of the app's own lists, read from `data/gene-sets/cell-cycle.js`.
- The fixture's refinement is at resolution 0.5 (scanpy's twin and the run): at 1, a T sub-cluster of 8 cells is one
  Marker genes does not test, while scanpy's smallest has 13 — the walk compares the twins, so both are refined where
  each cluster is tested.
- The follows note names no method: Python and R would need the action catalog's titles in the apply to name one, and
  PAGA's sizes are recomputed with PAGA, not alone, so naming the element would be wrong for them.

### Measurements that justify it

#### Sub-clustering: Leiden's `restrict_to`

- Against networkx's Louvain (BSD) on the subgraph scanpy's `restrict_adjacency` cuts from scanpy's graph of the
  fixture's planted latent space, at resolution 1, for one category (`B`, 380 cells) and two named in reverse
  order (`C`, `A`: 820 cells): modularity at least Louvain's − 1e-3 (`scripts/generate-numerics-fixtures.py`,
  `layout.restricted`).
- Against scanpy's own `rename_groups` column of those communities: every cell not refined has scanpy's label
  byte for byte, every refined cell the same prefix (`C-A,` for the second).
- **The draws allow exact identity**: a refinement's clusters are, label for label and to the same quality bits,
  the program's own clusters of the induced subgraph handed over whole (asserted on both fixture refinements and
  in the program's own test).
- The adjusted Rand index of the clusters against the planted groups within 0.1 of Louvain's.
- Edge cases: a refined cell with no edge among the refined (keeps its category), no edge at all (no cluster,
  every cell keeps its category, a note), every category refined, cells of no category, two categories named
  in reverse order, the label-taken refusal and its words, a count the codes do not hold.
- On a page (`openComputePage`): `leiden_R` lands with the kept categories in the colors shown (a color the
  person set included), in the `colors` domain; refined again in place (its earlier result in `inputs`, no step
  out of date, every category not split keeping its color, which needs the colors read before the mount: the
  test fails without either half); Undo and Redo; a category no longer there refused by name; Keep both.

- `codes-subset` at Suo's 561,947 cells, one category of 8,144 cells, Node single thread, 15 runs: median
  2.30 ms (4.1 ns a cell), load average 18 to 25. Its rate is stated at 3 ns a cell; beside the clustering it is
  under a percent of the step.

#### The ladder: a sweep of Leiden's resolutions

Suo (561,947 cells, its stored graph of 12,558,296 entries), through the deployed page in Chromium, shared memory,
alone (`HEAVY_ALONE=1 HEAVY_LOAD=8`, one-minute load 5.1 to 7.6 through the run):

| Run | Time | Priced | Workers | Counted memory | Longest frame |
|---|---|---|---|---|---|
| The ladder of 8 (0.1 … 2), three seeds | 38.18, 35.86, 36.85 s (median 36.85) | 23.31 (first, stated rates), 38.10, 36.96 s | 2 | 0.777 GiB | 17 ms |
| Resolution 1 alone, two seeds | 10.69, 9.94 s | 10.31, 10.65 s | 1 (a chain step of 2) | 0.556 GiB | 17 ms |

The ladder ran on 2 workers: each worker of the clustering program holds about 0.21 GiB of its own at Suo (its level
arrays, most of it the next level's entries, `netIndex` and `netWeight`, sized at the graph's entries), and the
planner fits the run into the room the page's memory model leaves beside Suo (`kernel-run.js` `planFor`): 2 workers
hold 0.60 GiB of chain, 4 would hold 1.01 GiB, 8 1.84 GiB. The prototype measured before the build took 14.96 s: the program on 8 workers in Node with
no such room. The ladder of 8 takes 3.7 times one resolution alone (8 rungs on 2 workers), 0.46 of eight runs one
after another. The price is within a factor of two of the time once the page has measured a run (the first,
on the stated rates, 1.6). The 2 workers were the browser specs' default device (4 cores, a pool of 2), not memory: at the machine's 10 cores
the ladder of 8 takes 15.19 s (the cut's search, below).

**Leiden's rate on a ladder.** A ladder's resolutions run at once, one a worker, each walking its graph through memory
the others walk too. In one page at Suo (Chromium, the sources, load 17 to 22), one resolution alone took 345 ns a count
of `iterate` (shared) and 349 (handed); the ladder of 8, 579 and 600 ns a rung: each rung 1.68 to 1.72 times slower.
`iterate` is stated so (`numerics/program.js` `StatedRate`): a rate alone, and a part more for each other worker beside
it. With 210 ns and 21 the ladder's first price went from 7.1 s (0.48 to 0.50 of its time) to 10.8 s: 0.72 of
15.07 s shared and of 14.93 s handed, alone at loads 7 to 11; the cut's search from 0.69 to 0.74 (shared) and 0.59 to
0.61 (handed) to 0.92 and 0.78; one resolution alone is priced as before (7.1 s for 10.5 to 10.6 s in that page).
Once a ladder has run, a single resolution is priced from it at the pace alone (`kernel-run.js` `acrossWorkers`), no
longer at the ladder's pace divided among eight.

**An entry takes longer once the graph is past the processor's cache** (2026-12-22, one thread in Node). An iteration
visits the vertices in a random order and their neighbors lie anywhere. The graph of 10,000 cells of Suo copied side by side,
so that a cell's work is the same at every size, took of one count of `iterate`:

| Cells | 10,000 | 70,000 | 280,000 | 560,000 |
| --- | --- | --- | --- | --- |
| EPYC 9745 (32 MB of cache for its cores), ns | 103 | 112 | 147 | 166 |
| Xeon Gold 6248R (35.75 MB), ns | 144 | 156 | 221 | 242 |

Both follow the share of the walk that is past the cache: an entry is counted as `1 + 0.8 · max(0, 1 − 32 MiB / bytes)`,
the bytes being 8 an entry and 134 a vertex (`leiden.js` `walkedEntries`; 84 MB at the 280,000 cells, 169 at the
560,000). What is left of parts of Suo from 70,000 cells to all of them is flat, 150 to 167 ns. The rate stated for an
entry in the cache is 205 ns alone and 26 more for each other worker beside it. The neighbor search's rounds and UMAP's
epochs do not follow the cache so ({ref}`compute-record-neighbors`, {doc}`03_numeric_library`), so the rule is
Leiden's own.

#### The cut's search

Suo, Chromium, shared memory, a pool of 8 workers, runs made alone (load 7.9–16.5 through them):
- The cut's search across Mid erythroid (55,096 cells; a line through its centroid across its principal axis in the
  2D UMAP, the sides 2,856 and 3,574 cells), the ladder of 10 then 8 rungs inside (0.75, 1.5]: 3.85 s median of three
  (3.74–3.97), priced 4.1 s once this machine had measured a run, 2.0 GiB counted. Found 1.5: at 0.2 the sides'
  majorities differ but the left one holds 59% of its side, under the share. The cut's step at 1.5: 2.55 s.
- The ladder of 8: 15.19 s median (15.64 s on the tree before this work, the same arithmetic), 2.0 GiB counted.
- The search's own phases (placing the sides, setting the rungs, the judge, the report) cost little beside the
  clustering; their stated rates were measured in one thread beside Leiden's `finish` on the same cut and scaled to
  Leiden's Chromium `finish` rate.

#### The armed stroke and its hit tests

Node 26 (V8), this machine, synthetic Suo-sized panes (561,947 drawn cells: 69 Gaussian clusters of falling size, as
Suo's cell types; a 1,400 × 900 px pane with its left 300 px under the sidebar; 3D under a turned perspective
camera), medians of 7 runs. Load averages are given beside each.

| What | Before (the lasso's pass) | After |
| --- | --- | --- |
| The pane's projection, whole: 2D / 3D | 10.75 / 8.23 ms (load 26.7) | 14.55 / 12.64 ms (load 7.7–9.6): one pass counts, a second places with positions |
| In slices of 8 ms (`SELECTION_SLICE_MS`): longest slice | 8.2 ms | 8.4 ms (2–3 slices) |
| A cut's band (24 px either side of a 400 px line of 134 vertices through the largest cluster; 70,000–76,000 cells in the band), whole | — | 13.0 / 12.4 ms (a first form that projected a cell again for every segment it was near took 40–42 ms) |
| The band in slices: longest slice | — | 8.3 ms (2 slices) |
| A 120-vertex lasso over the shared projection | (re-projecting) 14.6 ms | 4.8 ms |
| The cells within 16 px of a point | — | 0.36–0.39 ms |

So a cut's stroke over every Suo cell costs the main thread about 27 ms of work after the press, in slices of at most
about 8 ms (most of it while the stroke is still drawn), well inside the 50 ms frame bar. The positions add 16 bytes
a drawn cell for the length of a gesture (9 MB at Suo), released with the gesture.

In the page at Suo (every cell open, Chromium with the GPU flags, run alone; three strokes of 500 px in 2D and three
in 3D, the Long Animation Frames API watched from the press to the band's sides known): no long animation frame began
after a press; the pane's projection was ready at every release (it is done in slices while the stroke is drawn);
the band took 10–16 ms in one or two slices, the longest 11.8 ms (the band checks its deadline per segment). The
API's entry that starts before a press spans the viewer's idle time since its last rendered frame (no blocking time,
no script), and is not the stroke's.

#### Drawing on the plot: Cut, Join, Separate, Scrub

At Suo (561,947 cells, every cell open), the machine's cores, each engine run alone (load 5.4–7.8), the ladder of 8
computed (Chromium 14.6 s, Firefox 12.6 s, WebKit 11.9 s), then the Scrub: every rung's codes read before the slider
is on in 0.84–0.90 s; three drags across the ladder and back (80 moves each) and three runs of seven arrow keys.

| Engine | Long animation frames over 50 ms from the press | Gaps between animation frames (median / p95 / max) | Steps recorded |
| --- | --- | --- | --- |
| Chromium (GPU flags) | 0 (none at all) | 17 / 17 / 33 ms | one a scrub |
| Firefox | not offered by the engine | 8 / 17 / 18 ms (keys 8 / 10 / 10) | one a scrub |
| WebKit | not offered by the engine | 17 / 26–32 / 32 ms | one a scrub |

A scrub ending on the rung it began on records nothing; seven arrow keys within the settle are one step. Cut and Join at
Suo by the drawing mode (Chromium): the cut's search on Monocytes 4.9 s from the press to the landed `leiden_R`
(found 0.1; NK and LYVE1+ macrophage, cut across their long axes, split cleanly at no rung, each said in 3.4 s); each
step undone and dispatched again with no gesture made the same labels (digest) and categories.

The let-go recorded at its event: in the gestures spec, the recolor at the let-go reads its field half a second late
under reduced motion (a timer around the field read, listed in `fixed-waits-contract.test.mjs` as a `time` wait: the
slow read is the subject). With `letGo` awaiting the recolor before `recordObserved`, the spec's `whenRecorded` right
after the release found the view still on the old rung and no step, every time; observed at the let-go, the step and
the rung after it.

The spec's wait for a run asked (the ladder): right after the click and `queue.whenIdle()`, 3 runs of 3 had no run in
the queue and `compute.leiden` still in flight, and the ladder test, reading the history after that wait, failed 3 of
3 in Chromium; waiting through `whenPrepared()`, it passed 10 of 10 in Firefox at a load of 19 to 28.

The Scrub's frame (2026-12-12, Suo, Chromium shared, alone). Traced before (11 scrubs with V8's sampling profiler):
the viewer runs the slider's coalesced input at the top of its frame, the input started the recolor, and its
continuation ran as the microtasks after the viewer's callback, so Long Animation Frames gave the whole recolor to
that callback (32–36 ms of script in a 50–55 ms frame). The first rung's burst was 21 ms: the state's
`setActiveField` 7 ms (12 ms on its first call, 1 to 2 ms after: the colour table's write over 561,947 cells while
its code is cold), the category's activation 4 ms, the UI coordinator's reactions 3 ms, the field summary 1 ms,
6.5 ms native (compilation, collection); no WebGL call of the scrub took over 4 ms. Every state call of the scrub
timed: before, the first move held the rung's preparation 8.4–9.8 ms, `setActiveField` 15.4 ms (of which the colour
write 12.7 ms) and the view refresh 3.7–4.4 ms; the next rungs' first visits 4.0–5.1 ms of preparation each, the
refresh 1.4 ms median on every move (108 refreshes for 108 moves). After: no preparation on any move, the refresh 76
times for 111 moves (coalesced), outside the frame. The clustering row alone, 10 runs (load 4.7–14.3): no frame over
50 ms, the scrub's largest gap between frames 16.7 ms (one vsync) in every run; the old code's 10 runs had gaps of
17–33 ms and one 55 ms frame.

#### Gene scores in the numeric library, and the program `gene-score`

- Byte for byte with the analysis as it was: 97 runs of the Gene signature analysis on eight fixtures (every matrix its
  tests score, and Pancreas: every flavour, the options the tests vary, dense, sparse and mixed columns, stored and
  normalised log1p values, pages, halves and Pancreas' clusters as groups, a gene sample) were kept as bytes before
  the move; after it the analysis gives the same bytes on all 97, and the program gives them on 1,077 runs of the same
  sets (by cells and by genes, the default cut and small slots and units, in one thread; Pancreas on 8 workers on
  shared memory and on handed-over buffers too). The scripts and the snapshot are kept beside the build, not in the
  repository.
- Suo (561,947 cells × 5,103 genes, 43.7 M entries, read by genes), a Node gang of 8 workers on shared memory, the
  blocks fed from memory (no read or decode), load 7.1–7.5, run alone: a module score of 100 genes (1,176 controls,
  normalised log1p) 0.51 s and 0.47 s; the mean 0.05 s, the median 0.08 s, the mean z-score 0.08 s (the stream the
  set's 835,119 entries); UCell 0.69 s. Held: the set's 835,119 entries, 6.4 MiB; the module score's state 23.9 MiB
  (every gene's moments and the per-cell control sums), the others' 12.8 MiB; UCell's per-cell context 868 MiB (as its
  worker context held then; taken in parts since, below). The analysis's page-thread scorer before the move, on Suo: 2.93 s the first
  time (every gene's mean read in the analysis workers), 0.42 s again; the prototype measured before the build, in 8 workers, 1.08 s with the
  totals and the reading.

#### The score methods: gene scores and the cell cycle

- **Validation, Pancreas** (tests, the app's reader, scanpy 1.11.5 on the values the app makes): module score with
  every gene of the list's bins a control, largest distance 3.4e-7 (bar 2^-20); at scanpy's control size 50, RMS
  0.0504 from scanpy's mean over 20 seeds (scanpy's own leave-one-out spread up to 0.0518); mean 2.0e-7, median and
  mean z-score 0 (float32 equal), UCell 0 of 3,696 cells off numpy's float32; cell cycle: phases agree with scanpy's
  20 seeds on 97.11% of cells on average (scanpy's least self-agreement 96.69%); correlation with the S_score and
  G2M_score Pancreas stores 0.9486 and 0.9718 (scanpy's least over 20 seeds 0.9479 and 0.9714).
- **Validation, PBMC 10k** (offline: the kernels in one thread on the counts, scanpy 1.11.5):
  module exact 2.7e-7 (bar 9.5e-7); at control size 50, 0.0735 from scanpy's mean (its spread up to 0.0853); phases
  86.37% agreement with scanpy's seeds (its least self-agreement 85.19%); all 97 Tirosh genes found; 15.0 s for the
  three runs in one Node thread (load 16–18).
- **What the values change** (15,528 islet cells of four donors, a matrix of counts, scanpy 1.11.5, three seeds): cells
  in G2M on raw counts 215, 336 and 515, on log-normalized values 441, 487 and 516. A phase called on raw counts is
  that called on log-normalized values in 87% of the cells; two seeds on the same values agree in 89%.
- **What the seed changes** (PBMC 10k, log-normalized values; the page over 13 seeds, scanpy 1.11.5 over 20): G2M in 469
  to 1,330 cells of 11,769 here, 472 to 1,204 in scanpy. The controls' mean moves all cells' scores together: G2M_score's
  mean over the cells goes from -0.063 to -0.036 with the seed and gives the count of G2M (correlation 0.99), and one
  seed's scores moved by that difference alone give 469 to 1,506. S_score's moves by 0.002. Two seeds agree in 86% of
  the cells; those within 0.01, 0.01 to 0.02 and 0.02 to 0.05 of a border change phase in some seed in 99, 68 and 9%.
- **What ten draws cost** (Chromium, eight CPUs, one draw against ten in turns): PBMC 10k 3.4 s against 3.9 s; Suo's 560,646
  cells, two lists of its own genes, 70 s against 88 s, near the most it can be, as most of its 1,800 genes are then controls.
  `phase_agreement` is below 1 in 4,329 of the 11,769 cells of PBMC 10k.
- **The page, Suo** (Chromium, a list of 100 of its 5,103 genes, every flavour, both transports; the machine shared, load 7 to 9,
  eight workers): a module score 2.79 s (priced 1.90 s) shared, 2.89 s (2.14 s) handed; mean 0.25 s, median 0.20 s,
  mean z-score 0.18 s; UCell 3.02 s (2.69 s) shared, 6.09 s handed; a module score of another seed 2.61 s. Longest
  frame 17 ms. UCell's handed-over memory and the module score's time are what the next subsection takes on.
- **Rates**: `gene-score`'s rates are the medians of those runs' phases, ns per count per worker (shared / handed):
  factors 75 / 150, genes 17 / 29, collect 11 / 12, controls 680 / 725, controlCells 13 / 18, ucellSet 5 / 20,
  ucellSort 3.4 / 3.6, ucellCount 11.5 / 16, cells 1.4 / 1.9, place 3.8 / 4.3. `sums` and `rows` (a matrix read by
  cells; Suo is stored by genes) and `setup` and `zscores` (too few counts to say more than a call's cost) stay as
  stated in Node.

#### The activity of pathways and factors

- **Validation**, cells of the 10k PBMCs and of Pancreas with PROGENy and CollecTRI against decoupler 2.3.1. The
  arithmetic (`numerics-activity`): a score within 1e-9 of its size (of 0.01 where it is nearer 0), its p-value within
  1e-10 of SciPy's. As written, by genes, by cells and in parts (`compute-validation-ulm`): scores and adjusted
  p-values within 1e-6; decoupler rounds both to float32, so nothing finer can be said of the adjusted ones.
- **The page** (Suo's immune cells, raw counts of 31,867 genes; Chromium, 6 workers of an AMD EPYC 9745 with 8 CPUs,
  48 GB, and 64 GB for a million cells; a matrix kept by genes; the memory is the run's own count):

  | Cells | Network (sources scored) | Shared | Handed over | Memory, shared |
  | --- | --- | --- | --- | --- |
  | 10,000 | PROGENy (14) | 3.2 s | 3.7 s | 257 MB |
  | 10,000 | CollecTRI (761) | 3.8 s | 3.9 s | 348 MB |
  | 100,000 | PROGENy (14), values as stored | 23 s | 24 s | 277 MB |
  | 100,000 | CollecTRI (835) | 27 s | 36 s | 1.3 GB |
  | 1,000,000 | PROGENy (14) | 283 s | 310 s | 518 MB |
  | 1,000,000 | CollecTRI (770) | 923 s, in 3 parts | 925 s, on 1 worker | 5.5 GB |

  Counts are log-normalized but where the row says otherwise. Of the 923 s, 171 s are the program's phases; the rest
  is reading the matrix three times. On a node whose every thread is busy, reading takes about twice as long: 100,000
  cells with CollecTRI took 43 to 54 s shared and 49 to 63 s handed over there. Of a matrix kept by cells, 10,000 cells take 1.0 to 1.2 s shared and 1.3 to 1.5 s
  handed over.
- **Coloring by one of 761 sources** takes 25 to 65 ms at 10,000 cells, 95 to 140 ms at a million.
- **Rates**: the medians of those runs' phases, ns per count per worker (`numerics/programs/ulm.js` `rates`).

#### UCell in parts of the cells, and the module score's time

The page, Suo, Chromium, a list of 100 of its 5,103 genes, the machine's 10 cores (the pool's 8 workers), each run
alone, three runs a row, medians; before at load 7.8 to 12.3, after at 6.9 to 10.1 (the step's phases, waits
and the fill's read times from a measurement-only patch of `kernel-run.js`, not kept):

| | before: time, counted | after: time, counted |
|---|---|---|
| UCell, shared | 3.03 s, 1.41 GiB | 2.89 s, 0.71 GiB |
| UCell, handed over | 8.16 s on 7 workers, 6.40 GiB (stream not resident: read twice) | 3.13 s on 8 workers, 1.75 GiB (resident: read once) |
| module, shared | 3.15 s, 0.60 GiB | 2.44 s, 0.60 GiB (same code; the load) |
| module, handed over | 2.87 s, 1.57 GiB | 2.65 s, 1.57 GiB |

Every price within 2× of its run (UCell after: 2.82 to 3.57 s priced).

**Where a module score's time goes** (after, shared, medians): the step 2.38 s of the run's 2.44 s; the stream's
read 2.26 s (one traversal, the stream resident: 5,334 chunk requests, 66 MB fetched, 350 MB decoded), of which the
reader thread's own time 0.22 s; the program's phases 0.48 s (`genes` 0.35 s: every gene's log1p and moments, beside
the read; `collect` 0.04 s; then after the read `controls` 4 ms, `controlCells` 0.07 s, `cells` 0.01 s, `place`
2 ms); the chain's opening 0.17 s on a first run, 0 after. The control step first blamed for it is 4 ms (its rate is per gene,
680 ns a gene). The budget of "a gene score of 100 genes" is therefore the product's median: ⌈1.6 × 2.44⌉ = **4 s**
shared, ⌈1.6 × 2.65⌉ = **5 s** handed over.

**The memory model at Suo's shape** (eight workers, the stream resident): UCell
counted 1.18 GiB shared and 7.78 GiB handed over before (its context 906 MB; the stream held in three cuts on
handed-over buffers, 1,053 MB), 0.47 GiB and 1.49 GiB after (152 MB; one cut, 351 MB).

**Rates** (page, ns a count a worker, shared / handed): `ucellSet` 4 / 16, `ucellSort` 3.2 / 3.8, `ucellCount`
12.9 / 16, `ucellScore` 1.1 / 1.5 (the scoring of a cell, which `cells` did before).

#### Gene signature on the score method

- **The analysis's bytes against before the scores moved into `numerics/`** (97 runs kept as bytes then): a
  harness scores every set of every run as the analysis now does (the step
  `signatureComputes` asks, the action's defaults, the method's kernel on a placed shape, its chain in this thread,
  by cells and by genes), then `signatureOfScores` at the runs' pages and groups: 194 runs, **0 differ** in scores,
  cells, statistics, genes, controls or constant genes. By design: the gene-sample fixture's mean z-score
  differs at every sampled cell (its moments are over every cell now); its module score draws no control there, so it
  is equal; mean, median and UCell equal at the sampled cells.
- **Pancreas in Chromium**, the analysis by `clusters` with two sets (10 of Pancreas's genes and a gene it lacks; 5
  genes), each flavour run three times: the drawn scores of the 16 groups byte for byte before
  and after (sha256 of the float32 values and of the cells), and the time from Run to the result — see the report.

#### Computed columns on the viewer channel

Nothing timed: the channel's pass is the one it was (one walk of the obs fields, a map lookup
per computed column), and a background read is the page's own field read.

#### The dendrogram and the one hierarchy module

- Suo, all 561,947 cells (load 22–28, one V8 thread): keep 22.9 ms (1.7 ns a value),
  census 1.0 ms, sums 67 ms (5.0 ns a value; six units of four columns), link 1.9 ms (17 ns a pair-column); the
  whole program inline 80–100 ms for each of the nine configurations, bit for bit with scanpy's record
  These are its stated rates. The prototype's float64 means took 16.5 ms; the float32 Kahan
  sums cost about four times that, in workers.
- **Rounding twice in place of the fused multiply-add** (2026-12-20; AMD EPYC 9745, Node 26.13.1, one thread; the
  module before and after in one process, interleaved, median of 31 runs, on two nodes; the new bits equal the old
  module's twice-rounded path): pandas' Pearson 15 to 31 times faster (69 groups × 24 columns 1.0–1.2 → 0.07–0.08 ms,
  1,000 × 50 433–528 → 22–26 ms, 100 × 2,000 274–327 → 8.8–10.5 ms), average linkage 1.6 to 6 times (69 items
  0.48–0.75 → 0.12–0.15 ms, 3,000 items 181–251 → 96–155 ms), and the link unit at Suo's shape 1.09–1.34 → 0.087–0.103
  ms (9.5–11.7 → 0.8–0.9 ns a pair-column). The program's stated link rate is the measured one above scaled by that
  change: 17 → 1.3 ns, so its four rates stay of one machine.
- The fused multiply-add, while the dendrogram used it: about 15 ns an update against 1 ns for `a * b + c` (load
  20–35). Fused in the plots it cost the Genes panel's correlation distances 17 → 275 ms at 690
  genes × 69 groups and 306 → 5,023 ms at 3,000 × 69, and the dot plot's order 8.6 → 218 ms at 300 × 300; rounded
  twice, with the terms laid out contiguously (four pairs a read, as before) and the chain's index arithmetic
  hoisted, the plots now take 15 ms and 8 ms (690 × 69 distances, linkage; before 17 and 6), 270 ms and 78 ms
  (3,000 × 69; before 308 and 106), and the dot plot 22.9 ms at 300 × 300 (before 8.6; scipy's chain against the old
  agglomeration) — all on one thread at load 18–30.

#### The dot plot and the heatmap ordered by the dendrogram

Ordering k groups by a record (the check, the alignment, the cut tree), Node, one thread, load 2.8–9.2, median of
21: k = 69 0.06 ms, 300 0.09 ms, 3,000 0.60 ms. The dot plot's own order when there is none (its whole plot data,
300 genes): k = 69 1.7 ms, 300 11.6 ms, 3,000 878.7 ms. On the analysis workers (2026-12-10, Chromium, load 17, 3,000
groups by 300 genes) the page's thread is held at most 12 ms; the same work on it held it 1,139 to 1,173 ms, and
`analysis-dotplot.spec` holds the two orders equal at that size.

#### The agents' side: `compute.result` by a field, refusals that name what was read, the price of required steps

The agents' tools are held within the Compute tools' ceiling (`compute-tools-budget`); the description of `by` is in `compute_result`'s.

#### First class: the golden history, the first-class rows, scanpy reads the copy

- The golden builds in about 1.2 s in Node (the new branches add about 0.1 s).

### Tried and reverted

#### The ladder: a sweep of Leiden's resolutions

- Handing every rung's labels to the store over the engine's port, one port a rung: an output crosses once, and the
  program writes the ladder as one array; splitting it in the workers would be a program change for no byte saved
  (the page holds one rung's view at a time while storing).
- A contract test that greps for `outcome.result`: the rules ask for behaviour; the readers are walked through a real
  ladder step instead (run, history and domain contracts).

#### The armed stroke and its hit tests

- The band reading each cell's position by projecting it again for each segment whose window held it: 40 ms at Suo
  (each cell met by about 17 segments of a thinned stroke). Replaced by the positions kept with the tile order.
- A per-cell array of positions filled in the counting pass: twice the memory at its peak (positions for every drawn
  cell plus the tiled copy) for the 5 ms the second projection costs.

#### Drawing on the plot: Cut, Join, Separate, Scrub

- A Scrub that dispatched `color.by` with each move: a step a rung, and a queue of colorings the history would
  replay; dropped for the observed step.
- The spec's slow recolor held on a promise the spec releases rather than a timer: the spec's own round trips to
  release it then gave the old `letGo` time to record, and it passed; the listed timer of half a second came back.
- The tip's numbers (24 px, 60%, the ladders) written in the tip's words: the constants live in the gesture modules
  (the interface layer), which the tip registry (the model layer) cannot import; the tip says what each does and the
  docs and this record give the numbers.
- The walks' join and regions placed where the pick shows the category most purely within the gesture's reach: on
  the 3-D Pancreas view the front cells there were Pre-endocrine and the cells behind them Ductal, so the join still
  read Ductal, in Chromium and WebKit; replaced by the place found from the projected cells.

#### Gene scores in the numeric library, and the program `gene-score`

- A dense per-cell hold of the set's values by genes (n × K float32): no bound needed, but 225 MB at Suo for 100
  genes against the set's 856,000 entries (7 MB) held sparse; dropped for the bounded sparse hold.
- Per-unit hold offsets (each gene unit writing at its own offset): its writes would follow the data, which the
  engine's declarations cannot say; dropped for one unit a block.
- An options record for `controlsInto`: a unit calling it would make one each call; it takes positional arguments.

#### The score methods: gene scores and the cell cycle

- The lists as the options' defaults, values rather than null: every agent tool of the method then carried the 97
  names as its defaults (840 more characters of a tool sent with every request); null with the set it reads
  (`automatic`) says the same in a line, and the form still draws and edits the genes.
- The found genes in the recipe's input (the design's first form): a `recipe.js` change for what the params already carry.
- Mean, minimum and maximum of a score in its summary (DA): the score's own range is the field's; the page would read
  every cell's score for numbers that a non-finite cell makes unanswerable.

#### UCell in parts of the cells, and the module score's time

- Collecting UCell's set entries once (`genes`, `collect`) and making each part's values from them: one traversal
  fewer a part, three cuts of a resident stream on handed-over buffers (above).
- A part's context within the stream's entries (8 bytes an entry): 3 parts at Suo, 3.34 GiB counted on eight
  handed-over workers.
- Transforming the module score's values once in place (`overwrites: ['val']`, as PCA's `values`), so the controls'
  pass makes no log1p again: about 70 ms of the 0.1 s after the read at Suo, and an extra call a block; not taken.

#### Computed columns on the viewer channel

Publishing only columns the page had read (no background read): a Leiden run landed without
Show when done would not reach a notebook's pull until the person coloured by it.

#### The dendrogram and the one hierarchy module

- Float64 sums rounded to float32 once (a first reading of pandas): 111 of 400 means differ.
- The global-minimum agglomeration kept for the plots beside `nn_chain` for the dendrogram: two linkages in one
  module, with different trees where distances tie; replaced by scipy's for both.
- A cheaper fused step (Dekker's error, TwoSum, a tie test in place of rounding to odd): exact on 3.6 million cases,
  about 20% faster under the load measured; not worth a second formulation.
- Every update fused in the plots too (one arithmetic for the dendrogram and the plots): the dot plot's order over the frame bar at
  300 × 300 and the Genes panel's correlation about sixteen times its CPU (above); the plots round twice.
- The dendrogram fused, as pandas' and scipy's arm64 wheels compute it, with an exact fused multiply-add of its own
  (`numerics/fused-multiply-add.js`): scanpy's bits on the Mac that made the first references, at about fifteen times
  the cost of an update rounded twice. The references made again on x86-64 (2026-12-20) round twice, and against
  them it missed in the last bit (`compute-validation-dendrogram` on Pancreas and Suo, `numerics-hierarchy`'s average
  linkage); it went, with the module.

#### The dot plot and the heatmap ordered by the dendrogram

- scanpy's key alone: the person's `_2` never taken, and the first-class twins could not both be walked.
- A dot plot option naming the record (scanpy's `dendrogram='<key>'`): a control whose choices must be discovered per
  field by reading `uns`; the rule above serves without it.
- Reading the record at every run whatever the order: it would make a computed dendrogram not in this browser for a
  plot that does not use it.

### Known limits and open items

#### Sub-clustering: Leiden's `restrict_to`

- The cut gesture's restricted step at Suo is timed by the wave's scale rows.

#### The ladder: a sweep of Leiden's resolutions

- A ladder's store bytes are not in its price's store time (its labels are read into the page, which the price of a
  restricted run does not count either); the landing is priced a result at a time.
- `restrict_to` with `resolutions` is refused; the cut's search runs its own ladders internally.

#### The cut's search

- A search on a subset holds the whole graph's per-worker scratch (sized at the graph's vertices and entries), since
  the subset's entries are known only once read: a cut on Suo's largest type counts 2.0 GiB on 8 workers.
- The answer depends on where the line falls and, near the share, on the order the cells are clustered in; the step
  records the resolution, so its replay is exact.
- A ladder's first price, before this machine has measured a run, is about three quarters of its time (10.8 s for
  14.9 to 15.1 s at Suo on both transports; 0.48 to 0.50 before `iterate` was stated slowed by the rungs beside each
  other): the ladder's slowing was measured in one page, and the PBMC's, whose graph is smaller, was not.

#### The armed stroke and its hit tests

- A stroke's band is judged in screen pixels, under the camera of the press: a cell behind another on the screen is
  in the band as the one in front is (the lasso's rule, and the person sees both).
- The kept stroke (Separate's first region) is drawn where it was drawn on the screen; if the person turns the view
  between the two regions, the first one's outline stays where it was while its cells moved. Each region is read in
  its own captured projection, so what it selects is still what was under it when it was drawn.

#### Drawing on the plot: Cut, Join, Separate, Scrub

- The Scrub recolors the view in focus; a ladder of another graph than the form's is still scrubbed (its keys say
  which).
- The first rung's colour write still runs cold once (V8 has not compiled the per-cell loop yet: 11 ms and 9.5 ms
  for two writes of the same field back to back, 0.5–0.7 ms half a second later). It runs alone with the draw in the
  frame, about 15 ms of script; paying it ahead would be a pass over the cells whose result is thrown away, so it is
  not done.
- Keyboard scrubbing records a step each time the keys rest 120 ms (the camera's settle after a key), so a person who
  stops on several rungs records one step each. From the first key on, the step is under way: `history.idle` waits
  for the keys to rest.
- Some older asserts still match words where the product decides: the Scrub's price line in the gestures spec
  (`/about|computed already/`), and the "Needs a …" lines of the `compute-rows`, `compute-cell-pick` and
  `compute-workflow-trajectory` specs. The fix is the rule above: a key beside the words, asserted.

#### Gene scores in the numeric library, and the program `gene-score`

- A Gene signature score on a cell-major file read through a gene sample: the program scores every cell of its scope
  and takes the module score's means and the mean z-score's moments over them, where the analysis took them
  over the gene sample (a choice of the build: the method reads every cell of its scope); `mean`, `median` and `ucell` are the same at the sample's cells. Measured: on the
  2,000-cell fixture sampled at 1,200, the mean z-score differs at every sampled cell (its first cell −0.1196 over
  every cell against −0.1229 over the sample), the per-cell flavours not at all.
- On a scope whose open order is not ascending stored row, the moments' compensated sum follows pass rows (stored
  order), where the analysis's follows open positions; the last bits of a mean can then differ.

#### The score methods: gene scores and the cell cycle

- Gene suggestions in the editor are the mapped matrix's names; a list for another matrix is matched to that matrix's
  names when the run is planned.

#### The activity of pathways and factors

- A large network over a million cells of a matrix kept by genes reads it once a part of the cells: a Zarr store kept
  by cells is scored as it is read.
- The first price in a browser is low by up to a factor of two at 10,000 cells, until a run has measured the reading.
- Before a network is downloaded a run is priced at the sources the library's list counts, of which fewer have enough
  targets in the data (1,185 of CollecTRI against 770 scored): what it holds and how often it reads the matrix are said
  as "up to", and a million cells were priced at 24 minutes for the 15 they took.

#### UCell in parts of the cells, and the module score's time

- On handed-over buffers each member holds only its own units' part of the context, which is owned state
  ({doc}`05_engine_and_worker_gang`, 2026-12-20): a gang holds it about once. The parts still bound it, by the stream's
  rule above, where a part could now be larger.
- Where the stream is not resident (a room that does not hold it), each part reads the matrix twice.
- The module score's time at Suo is the read's; it moves with the reader and the host, not with the program.

#### Gene signature on the score method

- On a cell-major file read through a gene sample, Module score and Mean z-score differ from those of the sample:
  their bins and moments are over every open cell.
- The analysis's estimate of a run (`estimateRun`) is null: the time is Compute's steps', each priced by Compute.

#### Computed columns on the viewer channel

A computed column whose result is not in this browser is not sent until it is made. A column
released and then read again by the page (coloured by) is sent again with the same values (its array is another
object); the host replaces it with the same content.

#### The dendrogram and the one hierarchy module

- Bit-equality holds with scanpy on the references' platform (x86-64). scanpy on arm64 (an Apple silicon Mac) fuses
  pandas' Pearson updates and scipy's average update, so its correlations and average linkages can differ there in
  the last bit (said in the method's differences).
- A latent stored in float64 is read as float32 (the reader's latent), so its means are a float32 latent's.

#### The dot plot and the heatmap ordered by the dendrogram

- The plots take the person's newest dendrogram of a field over the file's; scanpy reading the saved copy takes the
  one under `dendrogram_<groupby>`.
- The dot plot's own clustering of thousands of groups (no dendrogram) holds the page's thread for most of a second
  (878.7 ms at 3,000 groups × 300 genes): older, on the known-regressions list.
- A record that cannot be read or drawn is `unreadable` as a whole: which flaw it has is in the words only, and
  `dendrogram-order-contract` still matches those by fragments.

#### The agents' side: `compute.result` by a field, refusals that name what was read, the price of required steps

- `by` reads a field a computation can read (the dataset's and the computed labelings), not a person's own annotation.
- The dendrogram's refusal names the first empty category and the count, not every one.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| Sub-clustering | `app/compute/methods/leiden.js`, `kernels/leiden.js` (`refinedColumn`), `numerics/programs/codes-subset.js`, `resolve.js` (`placedCategories`), `app/compute/carried-colors.js` | `compute-validation-leiden`, `numerics-leiden` |
| The ladder | `methods/define-method.js` (`sweep`), `resolve.js` (`sweepPlanOf`, `planAt`), `run.js`, `computed-data.js` (`land({results})`), `computed-value.js` (`resultsMadeBy`, `arraysMadeBy`, `siblingsOf`), `diagnostics.js` (`ladder`), `analysis/options/option-schema.js` (`numbers`) | `compute-run-contract`, `compute-methods-contract`, `compute-diagnostics-contract` |
| The cut's search | `app/compute/search.js`, `numerics/programs/leiden-search.js`, `numerics/programs/leiden.js` (`leidenPhases`), `chain.js` (`MethodSteps.given`) | `compute-search-contract`, `numerics-leiden` |
| The armed stroke | `rendering/stroke-gesture.js`, `rendering/selection-gesture-queries.js` (`ProjectedCells`, `StrokeBandHitTest`, `nearCells`), `utils/key-ownership.js` (`isPageEscape`) | `plot-strokes-contract`; browser `plot-strokes.spec` |
| Drawing on the plot | `app/compute/ui/gestures/` (`draw-mode.js`, `cut.js`, `join.js`, `separate.js`, `scrub.js`, `words.js`), `define-method.js` (`gestures`, `GESTURE_NEEDS`) | `compute-gestures-contract`, `sidebar-control-kit-contract` (the slider field's `flush`); browser `compute-gestures.spec`, `compute-clustering-suo.spec` (Suo) |
| Gene scores in numerics | `numerics/scores/`, `numerics/programs/gene-score.js` | `numerics-gene-score`, `analysis-score-genes-parity` |
| The score methods | `app/compute/methods/score-genes.js`, `score-genes-cell-cycle.js`, `kernels/scores.js`, `numerics/programs/cell-phase.js`, `data/gene-sets/cell-cycle.js`, `resolve.js` (`placedGeneList`) | `compute-validation-score-genes`, `compute-validation-score-genes-cell-cycle`; browser `compute-clustering-suo.spec` (a set scored and colored by at Suo; the cell cycle refused at Suo naming the genes found; on Pancreas scored, `phase_2` colored) |
| The activity of pathways and factors | `app/compute/methods/ulm.js`, `kernels/ulm.js`, `app/compute/library-inputs.js`, `data/library/network-genes.js`, `numerics/programs/ulm.js`, `numerics/enrichment/ulm.js`, `data/kept/computed-format.js` (`FrameBlocks`), `landing.js` (`elementsToShow`), `ui/computed-list.js` (`colorPart`) | `compute-validation-ulm`, `compute-library-inputs-contract`, `library-contract`, `numerics-activity`, `computed-store-contract`; browser `compute-activity.spec`, `compute-first-class-clustering.spec` |
| Gene signature on the method | `app/analysis/options/signature-options.js` (`signatureComputes`), `shared/signature-scores.js`, `stats/multi-variable-analysis.js` (`signatureOfScores`) | `analysis-signature-score`; browser `analysis-signature-run.spec` |
| Computed columns on the channel | `app/viewer-host/results.js`, `data/viewer-protocol.js` (`VIEWER_RESULT_ORIGINS`) | `viewer-protocol-contract`, the packages' protocol tests |
| The dendrogram | `numerics/hierarchy.js`, `numerics/programs/group-means.js`, `app/compute/methods/dendrogram.js`, `kernels/dendrogram.js` | `numerics-hierarchy`, `compute-validation-dendrogram`; browser `compute-clustering-suo.spec` (the dot plot of Suo's 69 cell types ordered by it) |
| The plots ordered by a dendrogram | `app/analysis/shared/dendrogram-order.js`, `data/anndata/dendrogram-record.js`, `analysis/ui/analysis-types/dotplot-ui.js`, `analysis/genes-panel/genes-panel-controller.js`, `analysis/comparison-module.js` (`readUns`) | `dendrogram-order-contract`; browser `analysis-dotplot.spec`, `compute-first-class-clustering.spec` (`dotplot`) |
| The agents' side | `app/compute/diagnostics.js` (`tableBy`), `app/agent/bridge/data-guard.js`, `app/agent/instructions.js`, the dispatcher's required estimates | `compute-result-by-contract`, `agent-data-guard`, `agent-providers` |
| First class | `scripts/generate-history-golden.mjs`, `scripts/generate-clustering-fixtures.py`, `scripts/check-scanpy-reads-copy.py`, `tests/browser/helpers/compute-first-class.mjs` | the golden's tests in three repositories; browser `compute-first-class-clustering.spec` |
| Lane A on real data | `tests/browser/helpers/drawing-gestures.mjs` (strokes drawn as a person draws them, shared by both gesture specs) | browser `compute-clustering-suo.spec` (Suo and Pancreas, three engines) |
