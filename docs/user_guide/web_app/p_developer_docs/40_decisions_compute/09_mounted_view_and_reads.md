# Decision record: Compute, the reader's mounted view and what a computation reads

## At a glance

- **What it is.** What a computation made is presented as part of the open dataset: an `obs` column, an `obsm`
  array, an `obsp` graph, a `var` column, a modality's element. Every reader method reads it through the call that
  reads a stored one. `AnnDataReader.mount(requests)` names the whole set to present. The same page covers what a
  computation reads: inputs, fills, the plan's modality and scope.
- **Where it lives.** `data/anndata/reader/mounted.js`, `data/anndata/views/mounted.js` and the other views,
  `data/anndata-reader-worker.js`, `data/anndata/reader/compute-reads.js`, `data/anndata/element-slots.js`,
  `data/kept/not-made.js`; `app/compute/resolve.js` and `computed-data.js` on the page's side.
- **What binds it.** A computed element has one read path: no reader asks whether an element was computed.
  `mount` names the whole set and the reader works out what joined, left or was replaced. A mount never changes
  what the file's own readers hold. A result is the same bytes whatever cells are open. A share of the cells reads
  its rows where they lie and holds no more than every cell (2026-12-09). A result is shown in the place of an element
  Cellucid wrote, never of the file's own (2026-12-10).
- **Numbers now.** The mounted view on 2,000,000 cells: an `obsm` array through a full permutation in 0.35 to
  0.43 s; a mount of 200 results beside 10,000 catalog records in 157 ms.
- **Related.** Where the bytes are: {doc}`08_computed_store`. The page's side of a mount:
  {doc}`10_actions_and_computed_domain`.

(compute-record-mounted)=
## The reader's mounted view, and what a computation reads

### What it does now

#### Mounted elements

What a computation made is **presented as part of the open dataset**. A
computed column is an `obs` column of the reader, a computed embedding an
`obsm` array, a computed graph an `obsp` graph, a computed gene column a
`var` column (a `raw.var` one for a run on `raw.X`), a modality's computed
element a child of that modality: every reader method, the data
mapping, the field lists, a saved AnnData and the neighbor graph read it
through the call that reads a stored one. Nothing that reads asks whether an
element was computed.

`AnnDataReader.mount(requests)` (`data/anndata/reader/mounted.js`) names the
whole set to present, and the reader applies the difference:

```
requests: [{ id, scope: { digest | null, cells? }, elements: [{ slot, key, modality?, about }] }]
answer:   { generation, obsKeys, notes, probes, added, removed, replaced,
            results: [{ id, made, reason, bytes, path, elements: [{ slot, key, modality, digest }] }] }
```

The file's own keys keep their order and the mounted ones follow in the
order of the requests, so a stored element keeps its place in every list
(`obsm/{i}`, a field's index). A key the dataset already has is refused, unless
Cellucid wrote the element there (`write/in-place.js` `writtenByCellucid`: the
marks of a save into the folder, or an entry of the computed record of
`uns['cellucid']` that names its key, as a copy and a package's apply leave it):
the result is then presented in its place. A run's keys follow the same rule: a
key the file holds of a result the state names is that result's (`resolve.js`
`keysOf`), so a run made again takes the same key and is not numbered `_2`.
`storedKeys` keeps its meaning: a key a copy recorded stays a stored input that a
later run reads (a Cellucid copy's `X_pca` is a latent space).
`mount` of the set already presented does nothing and answers the same
table.

The reader keeps two **bases** (the store as stored, and the root of the open
cells) and builds its two roots from them at every mount
(`views/mounted.js` `mountedRoot`: a group with children added,
`view-nodes.js` `groupWith`). The bases are never changed, and one object
stays one object when nothing but the file is open.

A result's array holds one value per cell of its **scope** (the cells it was
computed on, ascending original positions). How a base's rows lie on a
scope's is a **placement** (`placementOf`), made when an element of the
scope is first reached on that base:

| The base's rows on the scope's | What a node is |
| --- | --- |
| the same (every cell in file order, scope every cell) | the result's own node |
| each a row of the scope | the result's rows gathered through the open cells' row lookups (`cell-subset.js` `columnRows`, `obsmEntryRows`), read by ranges of the result's local file |
| some rows outside the scope | the gathered rows with the rest missing: a categorical gains a missing code, a number is NaN, an `obsm` row is NaN, a cell outside a graph's scope has no edges |

The reader holds a scope's cells and the placements made of them only while
a mounted element is of the scope: they are counted in the working set as
`computed maps` (a placement is 4 bytes a row of the base plus the row
lookups, 16 bytes a cell of the scope) and go at the end of the mount that
leaves no element of the scope. A scope it does not hold is found in the
computed store ({ref}`compute-record-store`): a mount holds what it finds; a
computation's read and a save hold it only while they run.

A computed **graph** on other rows than its own is never built whole
(`views/placed-graph.js`). `graphPlacement` names the stored graph and the
two maps, which `graph-lines.js` reads lines, rows or an induced subgraph
through, in the stored graph's own rows (the path the edges and the k-NN
tool take). Its own arrays, for a caller that reads the matrix (a saved
AnnData), are read a range at a time: `indptr` from the stored pointers
alone, a range of `indices` or `data` by gathering the stored lines it
covers, renaming their columns and putting each line in ascending order.

A categorical column says how many categories it has before it is read
where the reader knows that without a read (`getObsFields()`'s
`categoryCount`: a computed column's result holds it, a Zarr store's
metadata holds a stored one's), the same key for a stored and a computed
column.

#### Slots, modalities and raw's gene axis

**Where an element may be is one table** (`data/anndata/element-slots.js`,
layer L2, pure and import-free): `obs`, `var`, `raw.var`, `obsm`, `varm`,
`raw.varm`, `obsp`, `layers`, `uns`, each with its path (`raw/var`), the form an element
takes there (`column`, `array`, `sparse`, `matrix`, `value`), the axis its rows are on
(`cells`, `genes`, none) and whether a modality of a dataset of several holds
its own element of it (every slot but `obsp`); beside it `slotOf`, `perCell`,
`elementGroupPath({slot, modality})` (the group an element is in: `obs`,
`raw/var`, `mod/<m>/obsm`), `elementPath` (that group and the key), whose
modality spelling `matrixPath` shares, `slotOnGeneAxis`, and the three
spellings of an expression matrix (an option's value `X`, `raw`,
`layer:<name>`; a recipe's reference `{slot, key, modality}`; its store path).
The kept layout, the reader's mount, the copy, the structures and the history
model read it; the mount table is the slot table itself. One path function
places an element for all four that place one: the computed store writes and
reads by `elementPath`, and the mount (`reader/mounted.js`), the stored keys of
a slot (`reader/compute-reads.js` `storedKeys`) and the copy's gene frame
(`write/changes.js`) call `elementGroupPath`, so the store's round trip covers
the mount's paths and one change of the layout reaches all four
(`element-slots-contract` checks group + key = path for every slot, with and
without a modality). A structure's axis is its slot's, and its form is its slot's first unless it
names another of the slot's forms (`formOf`;
{ref}`compute-record-trajectory-structures`); the document the packages read
(`computed-structures.json`, {ref}`compute-record-trajectory-structures`) writes both beside each structure, so
neither package keeps a slot list. The rules a structure keeps are checked at
import (`checkStructure`): it is named by its slot; `(axis === 'cells') ===
(outside !== null)`; `unused` (what a gene the method did not use holds: `zero`
or `nan`) only on the genes; `with` names a latent of the cells.

**A modality's per-cell element** (`obs`, `obsm`; `uns` too) is mounted below
the modality's group, on the modality's own rows (`mod/<m>/obs/<key>`), and is
presented on the cells as the MuData view presents a stored modality column or
array: `obs['<m>:<key>']`, `obsm['<m>:<key>']`, missing where the modality did
not measure a cell. The presented node is made by the MuData view's own placing
functions (`views/modalities.js` `placedObsColumn`, `placedNumbers`), so a
computed modality column has the encoding, the values and the reads a stored
one has. A placement on a modality's rows needs each row's cell's original
position (`views/mounted.js` `modalityRowsOriginals`; a row no cell reaches is
outside every scope); these are read with the mount that first needs them, kept
while a mounted element of the modality is (`computed maps`), and made from the
stored ones for the open cells of a subsample. A modality that measured every
cell in file order gives null rows, so nothing is gathered. **Raw's gene axis**:
`raw.var` and `raw.varm` elements are mounted at `raw/var/<key>` and
`raw/varm/<key>`. **Refused at the mount, before anything changes**: an element
of a slot a modality holds no own of (`obsp`), a modality the dataset lacks, a
gene-axis element without its modality in a dataset of several, a key the file
stores where the element is or where the cells are shown it, a reserved name, a
gene-axis element whose first extent is not its frame's gene count, a modality's
element computed on a cell the modality did not measure. A mount's `added`,
`removed`, `replaced` name a modality's per-cell element by its presented name,
so the adapter's field list and the page follow it with no rule of their own.

**A layer that holds no value of its own** (`layers`, form `matrix`) says the matrix it is
made of and the elements of its result it is corrected by. The reader answers a read of it as a
read of that matrix, corrected as it is read (`reader/corrected.js`;
{ref}`compute-record-ambient-corrected`).

**A var column read whole.** `AnnDataReader.readVarColumn(axis, column)`
(worker, client, and `BaseAnnDataAdapter.readVarColumn(slot, key, {modality})`,
slot `var` or `raw.var`) reads one column of numbers or true/false values whole,
one value a gene, in the form a computed column of the genes takes
(`ElementSpec`'s `column`: numbers as stored, 64-bit integers as their nearest
doubles; flags a byte a gene; anndata's nullable integers and booleans with
their mask); a column of text or categories is refused. A diagnostic builder
draws a stored gene selection from it exactly as it draws a computed one, and
the mounted view presents a computed column in the var frame, so the same read
answers a computed twin as its stored twin. It lives in `reader/names.js`, not
in `dataframe.js`: `dataframe.js` is in the gene index's kept-code fingerprint
(through `values.js`' importers), so a helper there would empty every browser's
kept gene indexes at each change of it. It is read once when a plot asks for
it; no opening reads it.

**The page follows by page keys.** Every element is named twice, once a side:
`elementKey` (where it is: `rna:obs/total_counts`) for the store, the mount
table and the copy; `pageKey` (`obs/rna:total_counts` for a modality's per-cell
element, every other element as itself, from `element-slots.js` `presentedRef`)
for the `computed` value's index and every page-side lookup. A recipe names a
per-cell input by the key the page presents, with no modality, so a stored
modality latent and a computed one give one recipe input and one id.
`computed-data.js` follows the mount by page keys; gene-axis columns leave with
their slot and modality; when no embedding is left at all the mapping returned
enables none instead of refusing ({ref}`compute-record-no-embedding`). A gene
selection lands as the mapping's highly variable genes when the mapping names
none on the gene axis it reads (or when asked to show), and the gene loader
reads the list again when another selection is put under the mapped key
(`DataState.highlyVariableGenesChanged`).

#### A result that is not here

A result named by a request and not in this browser (never made here,
removed for room, laid out by other code, found damaged) is mounted all the
same, from what the request says of each element (`about`: kind,
categories, shape, data type). It is listed, and the data mapping shows it;
a read of its values is refused with `ComputedNotMade`
(`data/kept/not-made.js`, code `COMPUTED_NOT_MADE`, `details: {id, slot,
key}`). The snapshot says which (`made: false`) and why (`reason`:
`never`, `evicted`, `other-code`, `damaged`). One that is here says the code
of the values presented (`code`), which are those of the code the request names
or, where these are not kept, others of the same result
({ref}`compute-record-result-code`).

A damaged page of a result that is mounted is the same refusal: the store
forgets the result, the reader closes its root so every later read of it is
refused the same way, and the result stands in from then on.

The page answers the refusal in one place:
`AnnDataReaderClient.setNotMadeHandler(fn)`. A call the worker refuses with
`COMPUTED_NOT_MADE` (any call but `mount`, and none that handed buffers
over) awaits `fn({id, slot, key}, {signal})`, which has the result made and
mounts again, and is then sent once more. So a result removed for room is
made again on first need, by whichever read needs it.

#### What follows the mount

- **A reopening.** The mount is carried when the cells open are read again
  (grown, cut, put in priority order, another subset): the same results are
  presented on the new rows, placements made anew, results held throughout.
- **A resumed worker.** The client keeps the requests and sends them again
  to a worker started in place of one the browser stopped.
- **A saved AnnData.** `storedRoot()` (what a copy is written from) includes
  the mounted elements on every cell of the file, and refuses with
  `ComputedNotMade` when one of them is not made; `storedRoot({without})`
  leaves named elements out.
- **The adapter** (`BaseAnnDataAdapter.applyMount(snapshot)`): the
  data-mapping catalog is assembled again from the snapshot's probes with
  the embedding slots the opening resolved; fields that joined are described
  and those that left go; what was cached of a changed element is let go. It
  answers what changed by slot (`added`, `removed`, `replaced`).
- **Layouts** (`DimensionManager.rebind({provider, pathOf, dropped,
  replaced})`): the layouts of the mapping keep their keys and origin
  (`mapping`); a layout whose array was replaced is read again; one whose
  array left is unregistered, and refused while a view shows it or it is
  the default.
- **The file's own record of computed results**
  (`uns['cellucid']['computed']`, which a saved AnnData carries) is read at
  opening as `getFileMetadata().computed`: each id with the keys written. An
  unreadable record is an empty list, never a refusal.

#### What a computation reads

A computation reads the open dataset through calls of the reader worker
(`data/anndata/reader/compute-reads.js`), each a function of the reader:

| Call | What it answers |
| --- | --- |
| `defineScope(cells)` | the digest and count of a scope (null: every cell); the reader names it and tells the computed store |
| `scopeCells(digest)` | the cells of a scope named here or on an earlier visit (what a session file carries of it) |
| `fillObsmRows(key, {scope, columns, target})` | a latent space's rows, read in the order the store reads them fastest, each put at its scope row; with the scope rows that hold a value that is not finite |
| `graphShape(key, {scope})` | a graph's size among the scope's cells before it is read: the cells, a bound on the entries, whether the bound is exact, and what the reader holds while it hands the graph over |
| `fillGraph(key, {scope, targets})` | a neighbor graph in rows (`indptr`, `indices`, `data`, and the cells' own entries apart), always through the check the drawn edges pass |
| `readUns(path, {modality})` | an `uns` record with its arrays |
| `fillObsValues(key, {scope, as, target})` | an obs column at the scope's cells: a labeling's codes (`as: 'codes'`, with its categories) or values (`f32`, `f64` with missing values NaN and counted, or `i32` for whole numbers no cell lacks; a value past int32's range refused, never wrapped); with no scope, every cell of the file |
| `fillVarFlags`, `varFlagCount` | a boolean gene column's flags, and how many it marks (a byte a gene) |
| `fillGeneFamilies` | the gene families of each gene of an axis, matched on the stored names (the axis's index, or the text column the mapping names) |
| `modalityCells`, `storedKeys` | the cells a modality measured; the keys a group stores |
| `matrixPassFacts`, `matrixPassMajors`, `fillPassOrder`, `streamMatrix`, `streamFree` | the matrix pass ({ref}`compute-record-pass`) |

Each array goes to the computation over a port it crosses in pieces, to the
gang's first member, on both transports: neither the page nor the reader ever
holds a computation's arena ({ref}`compute-record-engine`). Everything is read
from the store as stored, at the file rows of the scope's cells, so a result
does not depend on which cells are open or in what order the file holds them.
**A computed element is read on the rows its result was computed on**
(`compute-reads.js` `elementRows`, used by `fillObsValues`, `fillObsmRows` and
the graph reads): when the result's scope holds every cell of the read's scope,
the reader asks the mount for the element's own result (`reader/mounted.js`
`_ownRows`) and reads it on the result's rows (its own scope: every row in
order, nothing looked up; a scope of fewer of its cells: their rows there
ascending, `rowsAmong`, read where they lie), with the result's gather options (`views/mounted.js`
`RESULT_GATHER`: whole pages of a local file, no decoded chunk kept). Anything
else (a stored element, a scope reaching outside the result's cells) is read on
the store's rows as the dataset presents it, which fills a cell outside a
result's scope with what such a cell holds. Before, on a priority-ordered file
a computation's read of a computed column at its own scope read the file's
presentation (a gather of 561,947 single-row runs at Suo) and scattered every
row back: two permutations that compose to the identity, 500 of QC flags' 760
ms on the reader. A placement's lookups are counted when they are made
(`views/mounted.js` `placementOf` takes `onHeld`, the reader passes
`_noteMapsHeld`), so the runs and orders a placement's rows make reach
`computed maps` at once, not at the next mount. Scattered rows (a handed-over
member's input, a reader's target) are placed a value at a time at every row
width (`numerics/engine/handoff.js` `placePiece`, the one placement of a piece,
at its offset or, where its rows arrive out of order, each row at the row it
names: a run's first member places its inputs with it, and so does every thread
that reads a handoff whole, `readHandoff`): a view and a copy a row cost more
than the row of a column holds.
What reads a handoff was checked against a priority-ordered file:
`readHandoff` (the diagnostics' inputs, `actions.js` `obsAtScope`; a median
target's column over every cell, `computed-data.js` `provideFileObsValues`; a
run's outputs and kept results, `run.js`, `chain.js`, `kernel-run.js`, which
come in order; a gene column's flags, `resolve.js` `selectedGenes`, on the gene
axis, which has no priority order); a run's first member (`member.js` `place`);
the store's reader of a run's outputs (`data/kept/handoff.js` `readSource`,
which refuses a piece with rows: what a run hands back comes in order).
There is **one check of a graph with two finishers**
(`data/connectivity-edges.js`): the drawn edges' strengths and a
computation's symmetric rows are built from the same checked upper triangle
(bounds, ascending partners, no duplicate coordinate, finite non-negative
weights, exact symmetry of topology and weight; a duplicate or an asymmetry
is refused with the reason, never summed or symmetrised). While a fill runs
what it holds is counted in the working set by the one rule of what a fill
holds (`compute read <n>`, below; `compute read <n> graph`: the check's
triangle and the row merge). Every obs read goes through one pair of helpers,
`scopeRead` (an array's rows at a scope's cells, a slab at a time in the
store's order, with what reading it holds; `eachScopeRow`, `runHolding`,
`consecutiveFrom`) and `handScopeRows` (a piece at a time into the
computation's array on either transport: the scope rows of a piece are named
in an array given with the piece, and only where its rows are not in the
scope's order; a piece of consecutive scope rows carries its offset and
nothing else).

**One rule of what a fill holds** (`data/anndata/reader/fill-held.js`
`fillHeldBytes`). A computation's input fill (a latent space's rows, an obs
column's codes or values, a var column's flags, a gene axis's families, a graph
in rows, a pass's order) holds, while it runs:

- what it holds whole: the scope's rows and the lookups made of them
  (`CellRows`), a nullable column's mask (a byte a scope cell), a column read
  whole before it is handed over (a gene axis's flags, its families' bits), and
  for a graph its lines' row pointers and the entries its reads under way asked
  for, at most its lines' entries, each at its decoded size (an index as stored,
  and as the `i32` a wider one is made; a weight as it is decoded; a dense graph's
  reads keep none);
- the slabs of the element it reads in the store's order: the slab handed out
  and the next one coming, each `SLAB_BYTES` of decoded values (a row at
  least), the two never more than the element holds whole; the slab handed out
  a second time as numbers where the element stores 64-bit integers. A share of
  the cells reads only its kept rows, or the stretches that hold them, in the
  same waves (`values.js` `readKeptRows`, below): no more than every cell;
- the pieces under way to the computation: the receiver's window and the one
  being made, each whole rows of about `HANDOFF_PIECE_BYTES`, with a `u32`
  scope row for each of its rows where they are not in the scope's order, never
  more than the array whole;
- for a matrix pass, the blocks posted to the gang that have not landed in its
  slots ({ref}`compute-record-pass`).

Every fill counts its working-set part by that rule (`compute-reads.js`, and
`reader/matrix-pass.js` `fillPassOrder`), from the parts it measured: its rows
as their lookups are made (less the scope's cells the reader already holds for
a mounted element and counts there, `heldBeside`), the element's stored rows,
columns and dtype, and whether its pieces name their rows. `fillPartsMost`
gives each part at its most for a fill whose size alone is known,
`scopeRowsMostBytes` the scope's shared rows at their most, `passRowsMostBytes`
a modality's pass rows of its own, and `passHeldBytes` what a matrix pass holds
by the same parts; the price prices every fill by them
({ref}`compute-record-run`). A graph's shape (`graphShape`) says in
`checkBytes` what a fill of it holds at its peak: the fill's rows, pointers,
read-ahead and slabs, and the check. That is one pure rule, `fill-held.js`
`graphFillMostBytes` (the lines held, the rows, the relabelling, the CSR made
symmetric or directed), which the price calls too for a graph an earlier chain of
the same run makes and a later one reads stored ({ref}`compute-record-run`). A
graph handed to a computation is written in pieces no larger than its rows:
indices and weights of at most its entries, and a row pointer for each cell plus
one (`connectivity-edges.js` `piecesBytes`).

**A graph's read ahead is its plan's.** How far a graph's lines are read ahead
of the slab being built is a judgement of the link (`reader/graphs.js`
`_graphReadAhead`: none past the next slab from a disk or a link as fast, else
what fills every request the link runs at once, within the decoded chunks'
share). A run's planning asks for it once (`compute-reads.js` `graphReadAhead`,
through the reader's method table), when its first graph input is planned, and
every graph input of that planning carries it (`readAhead`): the reader sizes the
graph by it (`graphShape`), the price counts it where a graph the run makes is
read stored by a later chain (`price.js` `storedGraphReadBytes`), and the run's
fill reads by it (`fillGraph`, which is handed it and never judges the link
itself). Both reader calls refuse a read handed no judgement. A price of a share
made from every cell's size (a scope not told to the reader, `resolve.js`
`graphSize`) scales the graph's size by the share but for the read-ahead's part
(`askedBytes`, `fill-held.js` `graphAskedBytes`), kept whole: a share's reads
keep as many entries asked for as every cell's while its entries are more.

**A share of the cells reads its rows where they lie** (`values.js`
`readKeptRows`, `compute-reads.js` `scopeRead`), in the store's order, in waves
of about a slab, the next wave asked for before this one is handed out, as every
cell's read is. An array decoded a chunk at a time whose store reads rows by runs
(`formats/store.js` `readRows`: a Zarr array of numbers or booleans not read in
part, an HDF5 array of numbers in filtered chunks) is read by runs: a wave is the
kept rows of whole bands of chunks (`bandWaves`, about a slab of chunks; a band is
never split, so each chunk is fetched once), read by one `readRows`, which copies
each chunk's kept rows out as it decodes the chunk and lets the chunk go
(`readValueRows`, `DatasetReader.readRows`). So a share holds its own rows and the
chunks being decoded, never the rows between kept rows. Any other array (one read
byte by byte, or a view with no `readRows`) is read in stretches: a stretch reads
every row from its first kept row to its last; in an array decoded a chunk at a
time it is joined for what it holds (`keptRowsJoin`: no chunk wholly between two
kept rows, and beside its kept rows no more rows than it keeps or than
`KEPT_ROWS_BESIDE_BYTES`, 4 KiB); in an array read byte by byte two kept rows
share one where the gap costs less than a request. A wave's end cuts a stretch
only between two of its kept rows (`keptWaves`). The kept rows go out as
consecutive positions of the share's rows ascending, and a piece is filled from as
many reads as it takes (`handScopeRows`). The lookups are at most every cell's,
12 bytes a scope cell. A graph's fill keeps the runs its lines are read by
(`graph-lines.js` `inducedGraphLines`), priced by `graphRowsMostBytes`.

The fill rule counts the rows a share's read holds, for the reader and the price
alike (`keptRowsReadOf`): read by runs, its kept rows; read in stretches, the rows
of the stretches. A price names its share's cells to `storedReadBytes` without
telling the reader the scope, which counts them at the rows the store holds them
at (`storedRowsOf`: on a priority-ordered file the cells' original positions are
not their rows). A share of another size (the offer of fewer cells, the plan of
every cell) is any share of that many: at most `cells × span` rows, `span` the
most one kept row brings in (`keptRowSpan`: 1 read by runs; one row and the rows a
stretch may hold beside it; or the rows a gap may hold plus one), so "N cells
would fit" holds for any N cells.

**The reads of one scope under way share its rows** (`compute-reads.js`
`holdRows`, `scopeRows`, `elementRows`). A run asks for every input of a step
at once, and each fill, the step's pass and its pass order all read at the
scope's rows (`CellRows`: at most 12 bytes a cell on a file in another order). The first read makes them; the other reads of the scope under way
meanwhile hold the same, which are counted once, under a part of their own
(`compute read scope rows <n>`), and let go with the last holder. Each read
waits with its own signal, and the making stops when no read waits for it. The
key is the reader's generation and the scope (the store's rows), or the
result's own scope and the read's (rows among a computed result's cells). A
`CellRows` in another order makes its rows ascending as a `CellRows` of its
own, whose lookups (its runs, made by a gather) are told to the parent's
`onHeld` (`views/cell-subset.js`), so the count of a share's rows is what they
hold.

**Every kind of input is found by one shape** (`app/compute/resolve.js`
`madeOrStored`): found and read where it is; found, made by a computation and out
of date, so made again as it was asked; not found, so made first with the
maker's defaults and the options passed on; then read where the run makes it, or
as any stored array once kept. For a gene selection and a result, what was
computed first (the newest computed selection on the axis read; the newest
mounted result of the method holding every element read), then the mapping's or
the file's own keys, then made; for a latent space and a graph, the mapping and
the file first, then made. A result input's maker runs with the newest result's
asked params (else its defaults), the options passed on, and every value an
instance role read names added to its flags, so a person's QC is never replaced
by defaults that drop what they asked. **The modality of a plan**
(`planModality`) is decided before its scope: the mapped modality for a method
that reads the expression matrix, else the modality of the result it reads;
`scopeOf` intersects the run's cells with the cells the modality measured. The
fills are one a kind (`run.js`), and what each answers (a labeling's categories,
the cells with no value) reaches the kernel as `made.filled`. A labeling's
categories are counted before a run is sized, always. The keys rule runs over
what the file stores (`storedKeys` of every group the method can write in, asked
once an opening).

#### An element read as parts, and a feed read stored

`STRUCTURES['uns.abstraction'].parts` (`app/compute/structures.js`) names how
a step reads a graph of groups: each cell's group (`codes`, read from the
`obs` column the record follows) and its record's arrays (`edgeA`, `edgeB`,
`edgeW`, `pos`, from `uns`). `checkStructure` holds the rule: only a record of
`uns` is read as parts, and every part is read from `uns` or (each cell's
group) from the labeling it follows. The structure names the reader of its record
(`record: 'paga-record'`), which `structures.js` `partsRecordOf` answers:
`paga-record.js` `ABSTRACTION_PARTS` says the parts, reads and decodes a record,
its groups and its size, the size bound of one made in the same run (`sizeMost`),
and each part of a record (`partOf`). The plan (`resolve.js` `abstractionsRead`),
the price (`price.js` `resultPartsRecord`, `boundedPlans`) and the run (`run.js`
`fillAbstraction`, `abstractionOf`, `sizedResults`) call it, never the record's
field names or the structure's name. `checkStructure` refuses a record without
parts, parts without a known record, and parts of `uns` other than the reader's.
The document the packages read (`computed-structures.json`) does not carry
`parts`: no writer needs them. Before, the parts were a table in
`price.js` and the structure's name was tested in three modules.

The run's chain links what a plan makes to the step that reads it row for row
(`chain.js`). That holds only between plans on the same cells, and only for an
array the maker gives in the form the reader takes it. Where either fails, the
plan marks the feed `stored` (`feeds[role].stored`): the dependency stays (the
maker is made first, and kept results are not made again for it), the chain
does not link it, the chain stops before the reader (`price.js` `chainSplit`,
which the run opens its chains by), and the reader reads the maker's result as
any stored array once it has landed. When a feed is read stored is one rule
(`resolve.js` `storedFeed`), which the plan of a run and the plan of a result made
again from its recipe both read. Two cases have it:

- a graph of groups read as parts: a PAGA made in the same run, as when a
  UMAP whose PAGA start was replaced is made again. Before, a graph of groups
  was read whole when the run was planned, so one made earlier in the same run
  could not be read at all, and such a UMAP could not be made again;
- an element of the cells made on other cells than the plan it feeds: a PCA of
  a modality that measured some of the cells, read by neighbors of every cell
  (and the reverse, a plan cut to a modality fed a graph of every cell).
  Read stored, neighbors of every cell of a MuData whose mapped modality
  measured 400 of 480 cells leave the 80 cells with no latent row out and say
  so ("80 cells with a latent value that is not finite have no neighbors"),
  what the same run gives on a latent the file stores in that modality.
  Before, it failed at storing.

Its size is known once made. The plan leaves it unknown
(`shape.result.abstractions[role] = null`, no `entriesMost` for a graph). The
price bounds it by what the maker's programs declare on the chain up to it
(`price.js` `boundedPlans`, `declaredOutputs`, the engine's own `planChain`
lengths): a graph by its rows' entries; a graph of groups by its
connectivities' rows (groups), half their entries at most and no more than the
pairs of its groups (edges), and its places (dimensions). The run sizes it when
the reader's chain opens: in a run of actions the reader's own plan, made at
its turn, reads it from the store; a result made again sizes it from the
record the run stored (`run.js` `sizedResults`, `abstractionOf`).

A result made again that is mounted no more cannot be read by its key. A graph
of groups is read by its result from what the run stored (`computedRead`, then
its record's reader), and each cell's group from the labeling the PAGA was
computed by: as the page shows it, or as its result keeps it when that one is
replaced too.

(compute-record-remade-from-replaced)=
#### A result made again whose input another run replaced

A run may take the name of the very result it reads: Leiden refining `leiden_R`
writes `leiden_R`. The new result reads one that nothing shows, whose recipe the
state keeps (`inputs`), and so does everything computed from a result before
another run took its name: a label purity, a density, a UMAP started from a
PAGA, gene trends along a pseudotime. When the values of such a result are not in
this browser (a file without a version, no room, a session of recipes), it is
made again as it was:

- **What it reads of the cells is made first, in a run of its own**
  (`resolve.js` `keptFirst`, `run.js` `makeFirst`), and so on down: a labeling
  refined three times is three runs, the oldest first. A plan needs a labeling's
  categories, a pseudotime's lineages and what a kernel is sized by before
  anything runs, and those are the values of that first run.
- **The values are read from the store by the result, not by a key**
  (`kept-reads.js`, `computedRead`), and are handed to the run by the page as a
  field of the person's own is (`own`), an embedding and a pseudotime's fates by
  their rows (`rowsOwn`).
- **A latent space, a graph and a gene selection are linked in the reader's own
  run**, as in any chain. A latent space of other cells than the reader's is read
  from the store too: a chain links rows of the same cells only.
- **A run that waits for another lets it in.** What is made first is part of the
  making that asked for it, so a run that already waits for that making is not
  waited for in turn (`run.js` `waitsFor`).
- **Clusters a recipe names by number are held to the values it read.** Where
  they come out different, the result is refused (`rerun-clusters-changed`).

Reading the replaced labeling in the same run as its reader was not taken: the
plan of a refinement is sized by the categories it restricts to, which are known
only once the first run has ended. Keeping the replaced result's values with the
new one was not taken either: a store lets values go for room, and a recipe
exists to do without them.

Still refused, with why: a matrix a replaced result corrected (no step hands a
whole matrix over; `rerun-result-gone`), a graph a replaced result made on other
cells than its reader's (`rerun-result-other-cells`), an array a notebook pushed
that is no longer in the dataset (`rerun-push-gone`), and a result whose recipe
is no longer known (`rerun-input-unknown`). While the browser's storage gives no
answer, whether a replaced result is still kept is not known: that is said, and
that it can be tried again (`rerun-result-unread`).

#### A stored set that cannot be read says why

`candidates.js` `storedResultKeys` answers, besides a set it found, the first
set stored whole under the usual keys whose element is not its structure's
shape, with why (`refused`, said by `storedRefusalWords`). A method that reads
it and makes none (UMAP's PAGA start) is refused with that: "UMAP reads PAGA,
and the file's uns['paga'] cannot be read: uns['paga'] has 3 groups; …".
Before, it said "none was computed on this dataset" while the overlay drew the
file's PAGA as "Not drawn: <groups> changed". A method that makes its own goes
on making it; the form's Automatic (`fileResultKeys`) still names a set only
when there is one.

#### A MuData modality with no matrix

mudata 0.4 (anndata 0.13) writes the `X` of a modality with none as an element
of `encoding-type: null`, with no shape (a 0-d array in Zarr); mudata 0.3 and
0.2 write no `X` at all. Both mean the modality has no matrix. One rule says
so on each side: `data/anndata/elements.js` `storedElement` in the web reader
(every question whether a group holds `X` or `raw/X` is asked through it: the
structure, the probes, the matrices, the gene names, the subsample plan, the
MuData view's root) and `_source_arrays.stored_element` in cellucid-python
(the served store and the store's described contents). Such a file opens:
moving to that modality takes no expression, and a file that opens with it
has none. Before, serving it failed with a `TypeError` (`.h5mu`) or an
`IndexError` (Zarr), and the web reader took the null element for a matrix.
The format corpus writes `atac-without-matrix` and `rna-without-matrix` with
each MuData writer, and the earlier fixtures were written again byte for byte.
`prepare()` refuses a MuData modality with no matrix, saying what to do; R
reads no stored file's `X` (it serves the file's bytes, and every modality it
writes has a matrix).

### Decisions and why

All of 2026-11-15.

| Decision | Why | Weighed against |
| --- | --- | --- |
| computed elements are nodes of the reader's roots | one read path: every method group, the mapping probe, the copy and the graph readers work on a computed element with no branch; a twin test holds each answer to a stored element's | a second lookup beside the store at each call site (a branch in every reader method, and every new method a place to forget it) |
| `mount` names the whole set | the caller holds one truth (what is shown now) and cannot leave a stale element behind; the reader works out what joined, left or was replaced | `mount`/`unmount` pairs (order-dependent, and a failed half leaves the reader between two states) |
| the bases are kept and the roots rebuilt at each mount | a mount never changes what the file's own readers hold; removing a mount is building without it | editing the roots in place |
| a result's arrays are stored on scope rows and placed when read | a result is the same bytes whatever cells are open, so a reopening recomputes nothing; a placement is 4 bytes a row | storing every result on every cell (a subset's result would be mostly missing values); storing on the open cells (remade at every resize) |
| a result is read with no chunking, and ranges joined across one 16 KiB checksum page | a result is uncompressed in a local file: a read costs its bytes, and every byte read is checked against its page, so a gap shorter than a page is read anyway (Measurements: 49 ms against 1.7 to 2.1 s for the first 100,000 rows) | chunked like a remote store (a decoded-chunk cache for bytes that need no decoding); no joining |
| a placed categorical keeps the code width of the stored one | the placed column is what anndata would write for those cells; a missing code fits every signed width | widening to 32 bits (four times the bytes of a cluster column on the page) |
| a placed graph's own arrays are read a range at a time | built whole it held 8 to 16 bytes an entry for as long as the graph was presented (Measurements); the edges and the k-NN tool never read those arrays. Cellucid-ready files are priority-ordered, so the whole build would have been the common path at 10 million cells | building `indices` and `data` once (the cost of every graph, paid whether or not a copy is ever made) |
| a result that is not here is mounted from its request, and its values refuse | a saved state lists what it shows before anything is computed; the first read that needs values has them made | failing the mount (a state could not be restored until every result was made again); making every result at restore |
| one refusal, answered in the client | every read of the page goes through the client: one place has the result made and repeats the call | each caller catching the refusal (every feature a place to forget it) |
| damage found while reading is the same refusal | a damaged result and a removed one are the same to a reader: its values are not here and can be made | a separate error path to the page |
| layouts keep the origin `mapping`, and the manager gains `rebind` | a computed embedding is an `obsm` array of the mapping like any other: one origin, one provider, one way a session names it | a third layout origin (a branch in every place a layout's origin is read) |
| the reader holds a scope's cells only for its mounted elements | holding every scope it was told of kept the working set from returning to its start over a long day; the computed store keeps them anyway | a scope held while a history step names it |
| a stored categorical of an `.h5ad` or `.h5mu` says no count before it is read | saying it would load each column's group at every HDF5 opening. The count is null until known, in every format, and a reader that knows it without a read says it | reads added to every HDF5 opening so that a stored column says what a computed one does |
| one check of a graph, two finishers | a graph the page draws is the graph a computation reads, and a matrix one refuses the other refuses with the same words | a second check written for computations |
| the rows of a symmetric graph are merged from the checked triangle in ascending order | each cell with an edge still due stands in the list of the partner that edge names, so the lower entries of a row are found without the transpose. What is held beside the triangle is three cursors a cell and the pieces, on both transports: the graph is never held whole | building the transpose (the whole graph in memory, twice) |
| a matrix asked for as stored (`'rows'`) is handed over as it is, zeros and a cell's own entry included, through the same refusals of an entry (superseded on 2026-11-22: no method asked for it, so the read, `connectivity-edges.js` `rowsCsrInto` and the fixture's `distances` rows cases are gone, and a graph is always read through the one check; `obsp['distances']` stays in the fixtures, refused by it) | scanpy's `obsp['distances']` is not symmetric, and a method that reads it must read what scanpy would | symmetrising what is not symmetric |
| a latent row carries its scope row over a port where the file's order is not the scope's | the reader never holds the array | assembling the array in the reader first |
| a weight too small for a float32 stays an edge (the smallest float32 above zero); one past float32's range is refused | an edge must not vanish in a narrowing, and an infinity must not be handed to a kernel | rounding to zero; handing over an infinity |
| a call that handed a port over is not sent again by the not-made handler | the port went with the first sending; the caller has the result made and asks again with a new handoff. A fill into shared memory is sent again like any read | cloning a port |
| (2026-11-17) The slot table is a leaf in `data/anndata/`, not in `app/compute/` | The kept layout, the reader's mount and the copy (all in `data/`) need it, and `data/` cannot import `app/` | The table in `structures.js` |
| (2026-11-17) Form and axis are the slot's; the packages key their writers by `(form, axis)` | Said once in source and written beside each structure in the generated document; keyed by `(encoding, outside)` an obs float column collides with an obsm array | Writers keyed by encoding; a slot list in each package |
| (2026-11-17) A structure joins the table with the first method that writes it | The copy contract and both packages' structure tests hold that the golden history has an element of every structure, so each writer runs on real values | Structures no method writes |
| (2026-11-17) A modality's computed per-cell element is placed by the MuData view's own functions; its rows are read with the mount, the open ones derived | One implementation: a computed modality column is read, typed and copied as a stored one; nodes are made synchronously where reached | Placing a scope directly on the cells (an `<i4` column where the stored twin shows `nullable-integer`); reading rows on first access |
| (2026-11-17) A modality element's placement and a gene-axis element's extent are checked at the mount | A wrong element refuses the mount whole, before anything changes | Refusing on first read |
| (2026-11-17) Every element named twice, `elementKey` where it is and `pageKey` how the page finds it; one rule for a modality's per-cell element on the cells (`presentedRef`) | The store and the copy need the place; the page lists the presented name; four restatements of the rule had drifted | One name for both; a rule a module |
| (2026-11-17) Gene families are matched on the names as stored | scanpy matches `var_names` as stored, and a family is a pattern of the name either way; the recipe holds each pattern, so a changed pattern makes the result again | Cellucid's made-unique list |
| (2026-11-17) A totals field holds when it is a continuous obs field of the file for the mapped matrix; a stored gene selection is sized by reading it, a computed one not here by the most its recipe marks | A price never makes a result | Reading an obs column to price |
| (2026-11-17) An outcome's array omits `modality` for the dataset's own element | Every recorded outcome and reader keeps its shape | `modality: null` everywhere |
| (2026-11-17) The gene-axis route helper is a leaf of its own (`data/anndata/var-axes.js`) | `element-slots.js` is in the `store` and `computed` code closures; a helper there would empty kept stores and results at every later change | The helper in `element-slots.js` |
| (2026-11-18) A computation reads a computed element on its result's own rows wherever the result holds every cell of the read's scope | The read went the long way round: the file's presentation, then every row scattered back to the scope, two permutations that compose to the identity (500 of QC flags' 760 ms on Suo's reader) | The presentation for every read |
| (2026-11-18) A placement's lookups are counted as they are made (`onHeld`) | Rows first read through a placement reached the working set only at the next mount | Counting at the mount |
| (2026-11-18) Scattered rows are placed a value at a time at every width (`placePiece`), and a flag column is made in one loop (`anndata-value-kinds.js` `booleanFlags`) | A view and a copy a row took 22 ms a member to place the sample codes, down the gang one member after another; `Uint8Array.from` with a mapping function took 47 ms for a flag column | A row view a row; `Uint8Array.from(values, fn)` |
| (2026-11-21) A fill counts what it holds by one rule, `fill-held.js` `fillHeldBytes`, which the price reads too | Every obs and latent fill counted two whole slabs and three whole pieces (117,440,512 bytes) whatever it read, a graph's fill two whole slabs, a var flags or gene families fill a whole piece: a fill of Suo's sample field (int8 codes, 0.56 MB as stored, 2.2 MB as handed over) counted 124 MB, a bound above what it holds, which breaks "memory held is memory counted" | A count of each fill's own, beside the price's |
| (2026-11-21) A read's scope rows are named a piece at a time, in an array given with its piece, and only where the piece's rows are not in the scope's order | One `Uint32Array` a slab was four times the slab for a column of one byte a cell (a 32 MiB slab of int8 codes is 128 MiB of rows); a piece of consecutive scope rows needs none | Scope rows a slab |
| (2026-11-22) The fills of one scope under way at once share its rows, made by the first and leased, not cached: counted once in a part of their own and let go with the last holder | Each fill of a step, and its pass and pass order, made the scope's `CellRows` and their lookups, a copy a fill (12 bytes a cell on a priority-ordered file); a lookup made for a scope lives only while a read of it runs, so nothing outlives its work and a later run on the same scope makes them again | A cache of a scope's rows across runs; counting the shared rows in the first fill's part (the part would move to another fill when the first ends) |
| (2026-11-22) A graph's reads in flight are counted at their entries' decoded size | They were 8 bytes an entry whatever the dtypes, over for a narrow graph and under for a wide index made `i32` beside the stored one | A fixed size an entry |
| (2026-11-20) A slot's gene axis is said once (`element-slots.js` `geneAxisOfSlot`, `isGeneColumnSlot`, `geneSlotOfMatrix`, read from `RAW_GENE_SLOTS`), and the gene-column slot of the matrix a data mapping maps once (`param-names.js` `mappedGeneSlot`) | The inline `slot === 'raw.var' ? 'raw' : 'var'` answered `var` for any slot that was not `raw.var`, so `raw.varm` (and any gene-axis slot added later) read the wrong axis; `geneAxisSlot` and `computed-data.js` kept two copies of the mapped slot's rule | The rule inline at each site |
| (2026-12-01) Every receiver that assembles an array places a piece by one rule (`placePiece`): `readHandoff` too | `readHandoff` set each piece at its offset and dropped the `rows` a piece of a priority-ordered file carries, so the page read an obs column at a scope's cells in the file's stored order while every result is in scope rows. On Pancreas the diagnostics that read an input (Pseudotime by group, Fates by group, QC flags' Thresholds per sample) put each cell's value in another cell's group: Ductal's median pseudotime 0.610, every median between 0.59 and 0.70, and each cluster's flag count on another's cells. The member already placed rows; the test helpers had a third copy | A second placement in `readHandoff`; reading the page's inputs in stored order and reordering after |
| (2026-12-09) A computation's read of a share of the cells reads the stretches that hold its rows, in waves, its rows moved to the front in place (`readKeptRows`) | The gather it took placed the whole view where the share's runs were mostly single rows (any uniform share of about half the cells or less), and held the runs of the rows (12 bytes a run) and the pieces of its plan (28 bytes a run, uncounted): a uniform half of 10 million cells × 50 float32 columns placed about 1 GB, where every cell holds two slabs of 32 MiB | The gather (the display's reads keep it: there it saves a pass, {doc}`../23_decisions_partial_reading`) |
| (2026-12-10) A result is shown in the place of an element a copy or an apply wrote, as of one a save into the folder wrote (`writtenByCellucid`); a run's own keys look past such an element for the results the state names | A copy records what it wrote and carries no in-place marks, and the reader refused a result over any key the file holds without them: a session that makes a result again (a clustering again, a cut's result over another's) could not be shown on a copy of its own earlier state | The in-place marks written into every copy; a numbered key for the result made again |
| (2026-12-10) A graph's pieces and its reads under way are no larger than its rows (`piecesBytes`, `graphLinesHeldBytes`) | Each fill allocated a whole piece of indices, weights and pointers (2^22 elements each, 50.3 MB) for any graph, and the price said so (Measurements) | A piece of a fixed size |
| (2026-12-12) A stretch of a chunked array is joined for what it holds: two kept rows share one where no chunk lies wholly between them and the stretch holds beside its kept rows no more than its kept rows, or than 4 KiB (`keptRowsJoin`); stretches are made from the rows alone, a wave's end cutting one only between kept rows (`keptWaves`); a price counts a share at the rows the store holds its cells at (`storedRowsOf`) | Kept rows of adjacent chunks were one stretch with every row between them: 100 rows spread over Suo's `obsm/scanvi` (561,947 × 24 float32, chunks of 2,730 rows) read 79,725 to 94,918 rows. A chunk is decoded whole whatever part of it a read asks for, and reads of one chunk asked for together share its fetch and its decoding, so a read of each few kept rows fetches the same chunks and holds only them. The price counted a share of a priority-ordered file at its cells' original positions, which are not its rows: Suo's first 100 open cells are its file's rows 0 to 99, one chunk, and were priced at 94,918 rows (18.2 MB of a 36.7 MB peak); cells close by position, which lie apart in the file, were priced under what their fill holds (6,400 against 10,576 bytes in `compute-reads-contract`) | Every kept row a read of its own (5 to 12 µs of the store's work a read: a share of 18% of Suo took 270 ms against 72); rows of adjacent chunks joined (the rows between held); the allowance at 16 KiB (a share of 1% held 10.7 MB, 40 times its rows) |
| (2026-12-10) A share's read of a stored element is counted at the rows its stretches read (`keptRowsReadOf`), by the reader and the price alike; a share of another size at the most any share of that many reads (`keptRowSpan`) | Both counted it as the element whole: UMAP on 10 cells of Suo reads `obsm/scanvi` (561,947 × 24, chunks of 2,730 rows) and was priced at a peak of 100.8 MB, about 96 MB of it two read slabs and a slab as numbers, where Leiden on the same cells, which reads no latent space, was priced at 148 KB | The element whole (a share's price did not follow its cells); the span's bound for the share itself (100 cells were still the element whole at Suo); the kept rows alone (a stretch reads the rows between them) |
| (2026-12-12) The stores read rows by runs for numbers decoded a chunk at a time (`formats/store.js` `readRows`, `columns`): each chunk the runs touch fetched and decoded once, its rows copied out as it is decoded, the chunk let go and not cached; a share's read uses it where the store has it, in waves of whole chunk bands (`readKeptRowsByRuns`, `bandWaves`) | The stretch rule held most rows of a chunked array where kept rows lie a few rows apart (a uniform 5% of Suo's `obsm/scanvi`: 254,833 rows held for 24,141 kept) and cost up to +110 ms over a read of every row on HDF5 at 5–18% of the cells: a read a stretch, 9,400 of them. Read by runs the share holds its kept rows alone and decodes each chunk once, the same chunks fetched (Measurements) | A store's `readRows` that hands chunks to the caller to copy from (a second copy loop in the reader for what the store's copy does already); waves of a slab of kept rows (a band split across two waves is fetched twice); copying each piece through the general box copy (`copyIntersection`, `copyBox`: a call and its arrays a piece, about 40% of the read at 50%; one row's runs made once a chunk, `rowCopyRuns`, cut it to under 10%) |
| (2026-12-12) A graph's read-ahead is judged once, when a run's first graph input is planned, and every graph input of that planning carries it: the reader sizes the graph, the price counts it and the fill reads by it (`graphReadAhead`, `readAhead`) | The link's judgement can change while a run waits for its turn and reads its other inputs: a web host measured near the line (`READ_AHEAD_BYTES_PER_MS`, 64 kB/ms) is judged as fast as a disk in one moment and slower in the next. Firefox's handed `layoutQualityTwo` at Suo: the first layout-quality run's fill of the neighbors graph counted 67,433,648 B (no read-ahead), the second's 130,371,712 B, 62,938,064 B more: 7,867,258 entries (561,947 cells × 14 neighbours) × 8 B, the whole graph asked for ahead, after the link was judged slower than a disk between the plan and the fill. The price, made with the earlier judgement, was 42.7 MB under the count (3,154,248,444 B priced, 3,196,956,416 B counted). A fill that judged again could always hold more than its plan priced | Pricing every graph read at the most read-ahead a link could ask for (prices a disk's read by up to the decoded chunks' share it never holds); holding the link's judgement fixed for a session (every other read the reader shapes by the link would stop following it) |

#### An element read as parts, and a feed read stored

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | An element read as parts is a property of its structure (`parts`), read by price, plan and run | Three modules tested the structure's name and the price kept the parts in a table of its own; a second structure read as parts would have meant an edit in each | A table of parts in `price.js` |
| 2026-12-03 | A feed the chain cannot link row for row is read stored (`feeds[role].stored`), the chain split before its reader | A graph of groups made in the same run, and an element of the cells made on other cells, cannot be handed row for row; read whole at planning, the first could not be read at all | Reading it whole when the run is planned |
| 2026-12-03 | A maker on other cells than the plan it feeds is read stored through the reader's own scope, not planned on the intersection of both cuts | The intersection needs the maker's needs action to plan the same cut again from its params: a new value of the `cells` option (the catalog, the agents' tools, Python and R) for one edge. Read stored, it gives what the same run gives on a latent the file stores in that modality | Planning the maker on the intersection |
| 2026-12-09 | A graph of groups' parts are answered by one reader its structure names (`ABSTRACTION_PARTS`) | The plan, the price and the run each read the PAGA record's fields and the part names themselves, the price with a size bound of its own | A table of parts in `structures.js` with each caller knowing the record |

#### A stored set that cannot be read says why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | A stored set that is not its structure's shape is answered with why (`refused`), and a method that reads it and makes none says so | "None was computed on this dataset" was false while the overlay drew the file's PAGA as not drawn, with the reason | |

#### A MuData modality with no matrix

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | anndata's null element is no matrix, said once on each side (`storedElement`, `stored_element`) | Every reader that asked "is there an `X`" by the name's presence took the null element for a matrix | A check at each site |

### Measurements that justify it

**The mounted view** (2026-11-15; Node 24, macOS, a synthetic store of
2,000,000 cells and results in a local file):

| What | Measured |
| --- | --- |
| an `obsm` array (2 columns) of every cell through a full permutation | 0.35 to 0.43 s (a stored one in file order: 25 to 38 ms) |
| a categorical's codes of every cell through a full permutation | 0.34 s |
| the placement of 2,000,000 rows | 8 MB, and 32 MB of row lookups (16 bytes a cell) |
| the first 100,000 rows of a result in priority order, each run read alone | 1.7 to 2.1 s |
| the same with reads joined across a 16 KiB page | 49 ms |
| a mount of 5 results beside 10,000 records in the catalog | 11 ms |
| a mount of 200 results beside them | 157 ms |
| the same set mounted again | 1 ms |
| a column read after the mount | 3 to 4 ms |
| a placed graph of 18,000,000 entries (137 MiB) read whole, a range at a time, rows in priority order | 2.2 to 3.5 s, about 125 to 200 MiB live while reading, nothing held after |
| the same graph's arrays built whole | 5.0 to 5.5 s, 330 to 430 MiB held for as long as it is presented |
| its edges through the placement (`graph-lines.js`) | 0.2 to 0.6 s |

So: joining across a checksum page is what makes a priority-ordered read of
a result cost its rows; a mount is cheap enough to follow every change of
what is shown; a placed graph is read through its placement, and its own
arrays cost nothing until a copy asks for them.

**A computation's reads** of the 561,947-cell dataset (the priority-ordered
Zarr over loopback HTTP; three engines; load 6.5 to 11). Seconds; two
figures are a first and a second run.

| Fill | Chromium, shared | Chromium, port | Firefox, shared | Firefox, port | WebKit, shared | WebKit, port |
| --- | --- | --- | --- | --- | --- | --- |
| Latent (24 columns), every cell | 0.37, 0.23 | 0.34, 0.21 | 0.55, 0.29 | 0.59, 0.30 | 0.41, 0.27 | 0.33, 0.24 |
| Latent, columns 4 to 14 | 0.21 | 0.21 | 0.32 | 0.32 | 0.24 | 0.23 |
| Graph `'symmetric'`, every cell | 1.32, 1.48 | 1.32, 1.48 | 1.49, 1.43 | 1.80, 1.55 | 1.54, 1.49 | 1.53, 1.50 |
| Graph with the cells' own weights apart | 1.35 | 1.34 | 1.35 | 1.55 | 1.49 | 1.47 |
| Graph `'rows'`, every cell | 0.73, 0.74 | 0.72, 0.73 | 1.19, 1.20 | 1.47, 1.41 | 0.97, 0.99 | 0.98, 0.94 |
| Latent, 140,000 cells | 0.04 | 0.05 | 0.04 | 0.05 | 0.06 | 0.06 |
| Graph `'symmetric'`, 140,000 cells | 0.29 | 0.29 | 0.47 | 0.49 | 0.26 | 0.25 |
| Graph `'rows'`, 140,000 cells | 0.44 | 0.40 | 0.84 | 0.85 | 0.43 | 0.43 |

| Counted in the working set at the peak (the same in every engine) | Shared | Port |
| --- | --- | --- |
| Latent | 118 MiB | 118 MiB |
| Graph `'symmetric'` | 175 MiB | 175 MiB |
| Graph `'rows'` | 70 MiB | 168 MiB |

(The `'rows'` read is gone, Decisions; its rows are kept as measured.)
Each array's SHA-256 was taken by the receiving worker and compared with
scipy's reading of the same store: all 66 fills equal. `graphShape` took 12
to 39 ms. Merging the rows from the triangle costs about 0.5 to 0.7 s of the
1.3 to 1.5 s (Node, off any file read): most of it is the random reads a
transpose makes. The peak is the counted figure, not a measured one (the
browser processes' resident memory moved between −347 and +714 MB with
caches and collection). No constant was set from these: the piece size is
the engine's own, and the yields use the edge layer's existing step.

**A modality's per-cell element** (2026-11-17, Node, load 8.6–11.6). The
placement alone:

| Cells | Modality | Scope | Modality rows' originals | Placement | Held |
| --- | --- | --- | --- | --- | --- |
| 561,947 | every cell, file order | every cell | 0.8 ms | 0.4 ms | 0 (identity) |
| 561,947 | every cell | half | 0.8 ms | 6.5 ms (worst 9.8) | 5.6 MB |
| 561,947 | every other cell, priority order | every measured | 3.4 ms | 3.6 ms | 1.1 MB |
| 1,000,000 | every cell | half | 1.1 ms | 14.7 ms (worst 15.4) | 10 MB |
| 1,000,000 | every other cell, priority order | half | 5.4 ms | 9.7 ms | 5 MB |

The mount end to end on a MuData of two modalities (a result of two obs columns
and a 50-column obsm of the modality), through the reader worker's requests,
median of 5: 561,947 cells, a modality of every cell 12.0 ms (the first read of
the presented column and embedding 150 ms, nothing held), of every other cell
24.4 ms (171 ms, 4.5 MB held); 1,000,000 cells 14.4 ms and 35.6 ms (worst 58.5
ms; 8.0 MB held). It runs in the reader worker, so the page's frames never wait
on it.

**A computed column read on its result's rows** (2026-11-18, Chromium, alone
among heavy jobs; QC flags on Suo, from dispatch to landed; the reader worker's
sampled time from a trace):

| | Shared, first / again | Handed, first / again | Reader worker (shared, first) |
| --- | --- | --- | --- |
| Before (load 7.2) | 892 / 683 ms | 1,024 / 827 ms | 757 ms, 500 of it the gather's round trip |
| After (load 10.8 to 13.0) | 314 / 256 ms; 214 / 191 ms in a later run | 505 / 471 ms | 184 ms |

After the read, the largest reader items were the flag column's conversion (47
ms) and, handed over, each member's placement of the sample codes' scattered
rows (22 ms a member); both are fixed (Decisions).

**What a fill counts** (2026-11-21; the contract fixtures, 180 cells): own-order
`score` (float32, read as f32) 1,440 bytes, priority-ordered 4,320 (its rows
2,160, three `u32` a cell, and the pieces naming their rows 720); `cluster`
codes 900 / 3,780; `n_genes` (nullable Int64, read as f64) 4,500 / 7,380;
`X_pca[:, 1:4]` (float64, read as f32) 6,480 / 9,360. Before the rule, each of
them counted 117,440,512 bytes plus its rows. With the scope's rows shared
(2026-11-22), three fills and a pass order of one scope under way at once hold
one part of scope rows, every cell and a share alike; a share's rows count the
1,252 bytes they hold, where the ascending rows' lookups left the count at
840.

**A share reads its rows where they lie** (2026-12-09, Node): 70 of 180 cells held
2,092 bytes for `score` where every cell's fill held 1,440; now `score`, `n_genes` and
`cluster` each hold no more than every cell's. A reference's shares of 100, 200, 399 and
every one of 400 cells were priced at a peak of 90,560, 107,856, 139,848 and 135,212
bytes; now the price rises with the share.

**A graph's pieces and a share's stretches** (2026-12-10, Chromium, `compute.price`'s
peak, bytes):

| Run | Before | Pieces no larger than the rows | A share at its stretches |
| --- | --- | --- | --- |
| UMAP, a file of 300 cells (3,494 stored entries) | 50,728,412 | 425,920 | the same |
| the same, 10 cells | 1,818,784 | 187,904 | 142,034 |
| Leiden, the same file | 50,718,684 | 416,192 | the same |
| UMAP, Suo, every cell | 579,957,400 | 565,427,976 | the same |
| Leiden, Suo, every cell | 771,664,514 | 757,135,090 | the same |
| UMAP, Suo, the first 10 cells shown | — | 100,823,380 | 473,812 |
| UMAP, Suo, the first 100 cells shown | — | 100,928,088 | 36,713,304 |

**A share's read of Suo's `obsm/scanvi` by runs** (2026-12-12; 561,947 × 24
float32, chunks of 2,730 rows; Zarr as stored, zlib + shuffle; HDF5 a copy in
the same chunks, gzip + shuffle; Node 26 on an M1 Pro, alone, load 4.8–5.3,
median of 7 runs). Rows held: what the reads hand out (stretches before, kept
rows after). The values are byte-equal in every row (a digest of each).

| Share (kept rows) | Rows held, stretches → by runs | Zarr ms | HDF5 ms |
| --- | --- | --- | --- |
| 100 spread | 112 → 100 | 30.4 → 32.2 | 27.5 → 26.5 |
| 0.24% (1,331) | 1,331 → 1,331 | 77.5 → 75.0 | 67.1 → 65.9 |
| 0.48% (2,682) | 2,682 → 2,682 | 79.3 → 78.6 | 79.4 → 66.2 |
| 5% (24,141) | 254,833 → 24,141 (24.5 → 2.3 MB) | 125.5 → 86.8 | 143.4 → 71.9 |
| 18% (88,516) | 454,612 → 88,516 (43.6 → 8.5 MB) | 133.5 → 85.7 | 147.1 → 74.8 |
| 50% (269,568) | 545,854 → 269,568 | 114.2 → 95.1 | 118.6 → 87.6 |
| 90% (504,282) | 561,946 → 504,282 | 104.8 → 101.3 | 102.8 → 83.6 |

The peak of ArrayBuffer memory above the output, sampled each millisecond, is
noisy (collection); its medians fell at 5% from 62 to 27 MB (Zarr) and moved
from 21 to 39 MB (HDF5: within its run-to-run range, 14–61 MB before, 18–46
after), at 0.24–0.48% from 92–112 to 27–29 MB (Zarr) and 52–79 to 40–44 MB
(HDF5). What remains is the stored bytes of a wave's chunks in flight.

**A graph's fill against its plan's read-ahead** (2026-12-12): the reader-level
contract (`graph-csr-contract`, a fill where the link is judged slower between
the shape and the fill) held 56,832 B against a shape of 44,096 B when the fill
judged the link again, and no more than its shape once it reads by the plan's
judgement.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Reading a result's rows run by run (no gap joined) | 35 to 40 times slower for the first cells of a priority order (Measurements) |
| A placed graph's `indices` and `data` built whole at first read | 330 to 430 MiB held beside a graph of 137 MiB; replaced by ranges |
| Each placed line ordered by a general sort | a line of a neighbor graph is short: an insertion sort up to 96 entries took the whole read from 5.4 s to 3.5 s |
| The streamed placed graph for a MuData modality's stored graph too | a modality's graph is compressed and in a remote file: gathering its lines by ranges in another order decodes each chunk many times (39.6 s against 5.0 s built whole, measured); it keeps its one pass in stored order |
| Sorting a row's earlier cells one at a time as they are met, in the row merge | no faster: the cost is the random reads into the triangle, not the sort |
| Two passes over the lines for `'rows'` on every cell | 2.1 to 2.25 s in Firefox against 1.2 s once the counts came from the row pointers |
| A scope named in two places (the reads telling the store, the mount keeping the cells) | they agreed, and one should call the other: a scope is named in one place, the reader's |
| The reader holding every scope it was told of while the dataset is open | a refused or stopped run left its scope (4 bytes a cell) for the whole opening, and the working set never returned to its start |
| Holding a scope for a run from its naming to its mount | the reader cannot tell which claim a scope is for, and a queued run may wait behind other mounts |
| A count of a computed column's categories kept beside the field list by the page | the reader's own descriptor says it for a stored and a computed column alike |
| `modality: null` on every outcome array | It changed the recorded shape of every earlier step and of the history's kept outcomes |
| The gene-axis route helper in `element-slots.js` | It moved the `store` and `computed` fingerprints; it is a leaf of its own |
| Wave 1's nine structures in the slot table before their methods | They would have left the copy contract and both packages' structure tests red until the golden held them |

### Known limits and open items

- **Row neighbors of a placed graph come in another order than a stored
  twin's** (the same set, with the same weights): `getConnectivityRows` of a
  computed graph on other rows than its own lists a row's neighbors in the
  stored graph's order.
- **A result's place is named by the first 32 hex digits of its id**, in
  the reader's paths as in the store's: two ids that share them are one
  result by design.
- **`reason: 'evicted'`** is said only of a result the reader saw made
  while the dataset was open; one removed before that is `never`, as one
  that was never made here.
- **An opening's `obsKeys` include the mounted keys** once a mount is
  carried into it.
- **A MuData modality's stored `obsp` graph is still built whole** when a
  caller reads its matrix arrays (`modalities.js` `placedGraph`); its edges
  and rows never do. Two functions build one node shape: a single one
  needs ranges that follow the stored chunks.
- **A handler that cannot make the result** leaves the call refused with
  `COMPUTED_NOT_MADE`; what the person is told is the computed domain's.
- **A stored categorical of an `.h5ad` or `.h5mu` says no category count
  before it is read**, where a computed one and a Zarr store's do
  (Decisions).
- **What a fill holds that its rule does not count.** The store's own decode
  of a chunk (the chunk a slab's rows lie in, decoded whole) is the store's and
  the decode pool's: the rule counts the decoded values a slab holds. A
  gathered read in waves holds each wave's fragments (two numbers a fragment,
  `cell-subset.js`): the rule counts the values gathered, not their runs. A
  categorical's categories, read as text before its codes, are the fill's
  answer and are not counted.
- **A share's read by runs fetches a wave's chunks at once.** What a wave holds
  is its kept rows and, while they arrive, the stored bytes of its chunks (a Zarr
  store asks for every chunk of a wave together, as a `read()` of a selection
  does; an HDF5 file within its decode budget), about a slab of chunks a wave,
  two waves at once. A view with no `readRows` (a subsample's gathered array) is
  still read in stretches.
- **A price shown before a dispatch can differ from the run's by a graph's
  read-ahead.** A price made before a dispatch (the form's line, `compute.price`)
  is a planning of its own; the run plans again when it is dispatched, and its
  fills read by that planning's judgement, so they hold no more than the run's
  own price (the one its room is planned by). Where the link's judgement changes
  between a price shown and the dispatch, the price shown can still differ from
  what the run holds by the graph's read-ahead.
- **Fills of one scope that do not overlap in time make its rows each**: the
  rows are leased while a read of the scope runs, not kept (Decisions).
- **The check holds the triangle** while it runs: 4 bytes a stored entry
  (6 while lines in another order are placed), 114 MB at the 561,947-cell
  graph, about 1.2 GB at 125 million edges.
- **A computed graph asked for on its own scope** is read through its
  placed node and checked like any graph: correct, one check more than
  needed.
- **Not measured:** the reads above this size; a slow link (the store was
  on loopback); the mounted view's figures in a browser (they are Node's).
- Kept data this made again: {ref}`compute-record-store`, Known limits.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The refusal | `data/kept/not-made.js` | `mounted-elements-contract` |
| Nodes: placements, placed columns, rows and graphs, stand-ins, the roots | `data/anndata/views/mounted.js`, `views/placed-graph.js`, `views/view-nodes.js` (`groupWith`), `views/cell-subset.js` (`columnRows`, `obsmEntryRows`) | `mounted-elements-contract` (each fixture, each opening, held to a stored twin) |
| The reader's mount, a scope's life | `data/anndata/reader/mounted.js`, `data/anndata/reader.js` | `mounted-elements-contract`, `kept-catalog-bounds` (a mount of five results reads its own records), browser `compute-long-day.spec` |
| Worker, client, adapter | `data/anndata-reader-worker.js` (`mount`, `mounted`, `computedRefer`, the reads), `data/anndata-reader-client.js` (`setNotMadeHandler`), `data/base-anndata-adapter.js` (`applyMount`, `sharesReaderWith`, `mountedIds`) | `mounted-elements-contract`, `anndata-reader-worker-contract`, browser `mounted-elements.spec` |
| Layouts | `data/dimension-manager.js` (`rebind`) | `mounted-elements-contract`, browser `mounted-elements.spec` |
| A computation's reads | `data/anndata/reader/compute-reads.js`, `data/anndata/reader/fill-held.js`, `data/anndata/values.js` (`readKeptRows`, `keptRowsReadOf`, `keptRowSpan`), `formats/store.js` (`readRows`), `data/anndata/graph-lines.js` (`storedGraph`, `graphLinesOn`), `data/kept/handoff.js` | `compute-reads-contract`, `graph-csr-contract` (fixtures `tests/fixtures/graph-csr/`, against scipy) |
| The one check of a graph | `data/connectivity-edges.js` | `graph-csr-contract`; {doc}`../24_decisions_graph_edges_at_scale` |
| A categorical's count before it is read | `data/base-anndata-adapter.js` (`getObsFields`) | `mounted-elements-contract` (a stored and a computed twin say the same before either is read), `categorical-integration-contract` |
| The slots, a modality's rows, the names on the cells | `data/anndata/element-slots.js`, `data/anndata/var-axes.js`, `views/mounted.js` (`modalityRowsOriginals`), `views/modalities.js` | `mounted-elements-contract`, `mounted-placement-contract`, `compute-registry-contract` |
| Inputs, fills, the plan's modality and scope | `app/compute/resolve.js` (`madeOrStored`, `planModality`, `scopeOf`), `app/compute/run.js`, `app/compute/candidates.js`, `app/compute/computed-value.js` (`pageKey`) | `compute-run-contract`, `compute-reads-contract` |
| The page following a mount | `app/compute/computed-data.js` (`applyMounted`, `leavingOf`, `mappingWithout`), `app/actions/param-names.js` (`mappedGeneSlot`) | `computed-domain-contract`, browser `compute-first-class.spec` |

#### After the trajectory: parts, a feed read stored, a modality with no matrix

| What | Code | Tests |
| --- | --- | --- |
| Parts, a feed read stored, the stored refusal | `app/compute/structures.js` (`parts`, `record`, `partsRecordOf`, `outputPart`), `resolve.js` (`storedFeed`, `abstractionsRead`), `run.js` (`fillAbstraction`, `abstractionOf`, `sizedResults`), `price.js` (`chainSplit`, `boundedPlans`, `partOfResult`, `resultPartsRecord`), `candidates.js` (`storedResultKeys`, `storedRefusalWords`), `data/anndata/paga-record.js` | `compute-run-contract`, `compute-resolve-contract`, `compute-registry-contract`, `paga-record-contract`; browser `compute-first-class-trajectory.spec` |
| A result made again whose input another run replaced | `app/compute/kept-reads.js`, `resolve.js` (`keptFirst`, `keptRead`), `run.js` (`makeFirst`, `waitsFor`) | `compute-history-contract`, `compute-resolve-contract`, `changed-clusters-contract`, `compute-validation-gene-trends`, browser `computed-session.spec` |
| A modality with no matrix | `data/anndata/elements.js` (`storedElement`); cellucid-python `_source_arrays.py` (`stored_element`); `scripts/formats-corpus/` | `formats-corpus-conformance`, `data-mapping-modality-contract`; browser `layout-view-formats.spec`; cellucid-python `test_serve_input_formats` |

