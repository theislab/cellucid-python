# Decision record: Compute, the matrix pass

## At a glance

- **What it is.** A matrix pass reads the expression matrix whole, start to end, while a Prepare method's programs
  run: once for QC metrics, once or twice for gene selection, 13 or 23 times for PCA. It is one implementation for
  every format the app opens, both orientations and both transports. It delivers rows in grains of 64 in one sparse
  block form.
- **Where it lives.** `numerics/pass/` (pure, layer L0), `numerics/programs/matrix-totals.js` (the reference
  program), `data/anndata/reader/matrix-pass.js` (the reader's side), `app/compute/chain.js` and `run.js` (the
  run's side); the price of a traversal in `data/anndata/subsample-plan.js`.
- **What binds it.** The pass lives in the reader's compute reads, in scope space; per-gene sums in ascending pass
  row; the grain is 64 rows; the moments are plain sums with a stated cancellation bound; one block form for every
  kernel, sparse only (all 2026-11-16).
- **Numbers now.** A full traversal of Suo's matrix with no kernel, picked from this computer, takes 0.9 to 2.8 s
  (Firefox 4.2 s with one decode worker). Measurements has the table by engine and source.
- **Related.** The streams the pass feeds: {doc}`05_engine_and_worker_gang`. The Prepare methods:
  {doc}`15_prepare_methods`.

(compute-record-pass)=
## The matrix pass: reading the expression matrix for a computation

### What it does now

A Prepare method reads the expression matrix whole, start to end, while its
programs run: once for QC metrics, once or twice for gene selection, 13 or 23
times for PCA. That read is a **matrix pass**. It is one implementation for
every format the app opens, both orientations and both transports; its parts
are in `numerics/pass/` (pure, layer L0), the reader's side in
`data/anndata/reader/matrix-pass.js`, the run's side in `app/compute/chain.js`
and `run.js`, and the engine's in the stream protocol
({ref}`compute-record-engine`).

#### Rows, grains and the block form

- **Pass rows** are the run's scope cells in ascending stored row of the
  matrix read (the dataset's stored rows, or a modality's own rows through its
  cell map). For a file in its own order that is the scope's order; for a
  priority-ordered store it is the store's, and `numerics/pass/blocks.js`
  `passOrderOf` gives each pass row's scope row where they differ. A scope
  cell a modality has no row of never reaches the pass: the resolver cuts a
  modality's scope to the cells it measured, and every cell of a modality's
  matrix (no scope, what a price asks) is every cell it measured.
- A **grain** is 64 pass rows (`grain.js` `CELL_GRAIN`); a **gene group** 256
  selected genes (`GENE_GROUP`); a **row unit** is
  `clamp(2^⌊log₂(2^18 / density)⌋, 64, 4096)` pass rows, and no more than
  leaves 64 row units where the rows make them (so that every worker stays
  busy to a call's end), computed by doubling, never with `Math.log2` (Suo:
  2,048). A by-cells call that owns
  runs of genes cuts them with `geneRunsOf` (`geneRunFirst` / `geneRunEnd` a
  run): as many runs as the genes need (at most 64), none empty.
- **The block form.** A block covers majors `[head[0], head[1])` (pass rows
  by cells, selected genes by genes) with `head[2]` entries in traversal
  `head[3]`; `ptr` (i32) each major's first entry and the end, `minor` (i32)
  the selected gene or the pass row, ascending within a major, `val` (f32) the
  canonical value. Only the scope's cells and the selected genes are in a
  block. A dense source is delivered as sparse blocks. The parts are named
  `head`, `ptr`, `minor`, `val` (or `XHead`, `XPtr`, …); a stream declaring
  other parts is refused, so a program and the reader agree by name.
- **The canonical entry** (`entries.js` `canonicalInto`) is the rule a gene's
  column is read by for the analyses (`data/sparse-column-index.js`
  `sparseColumnOf` is a call of it), and a cell's row too
  (`sparseRowFrom`): sorted by minor index, the first entry of a coordinate
  stored as `fround(v)` and each duplicate added as `fround(sum + v)` in stored
  order, a sum of exactly zero no entry (scipy's `sum_duplicates` then
  `eliminate_zeros`), a NaN an entry. An unsorted major (every row of a 10x
  `.h5`) is ordered by one numeric sort of `Float64Array` keys
  `minor · 2^21 + position`, in runs of 2^21 entries merged stably, so the
  order is the stable one in every engine for any length and any index an
  index array holds. A row read for an analysis or a cell export holds no
  stored zero, as its gene columns and a pass do.
- **The kinds of entries** (`kinds.js`): `entryKind(v)` is a count, not
  finite, negative or not a whole number, in that precedence. A program that
  reads values as counts counts the kinds where it first walks the entries
  (four integer partials), so a matrix that is not counts is known after one
  traversal.
- **Cuts** (`cuts.js`): `passCuts` cuts greedy maximal runs of majors that fit
  a slot (a major larger than a slot is a block alone); `passPlan` adds, by
  genes, gene units of about 2^15 entries a block and the row unit. A slot is
  2^21 entries (`SLOT_ENTRIES`: 16 MiB of minor indices and values) unless the
  caller says otherwise, and never larger than the cut's largest block. Where
  a major's entries are only a bound (a CSR's rows counted over every gene, for
  a pass over a gene selection), a block is under-filled; no float changes.

#### The orders of the sums

Each kind of sum has one tree, in `numerics/pass/`: per cell, one float64 sum
from +0 in ascending selected gene (`sums.js`: `sumOfRow` by cells,
`addGeneToCells` by genes); per gene, one float64 sum from +0 in ascending pass
row (`moments.js` `addMoment`); over cells, a sum a grain folded in grain order;
over genes, a sum a gene group merged in group order. None depends on a cut, a
row unit, a worker or the orientation, so a matrix stored by cells and the same
matrix stored by genes give the same bits. A value that is not finite adds
nothing to a sum and is counted as missing; a cell's sum taken as its library
size refuses one (`matrix-totals`). The moments are plain sums (`Σx`,
`Σx²`, the non-zero entries, the missing ones) and scanpy's variance
`(Σx² − n·mean²)/(n − 1)`, clamped at 0. The Expression values' summed totals
are made by the same per-cell sum (`data/library-sizes.js`), so a computed
`total_counts` is the shown total rounded to float32, bit for bit.

#### The pass programs' one block form, and `matrix-totals`

Every program that reads the matrix pass (`matrix-totals`, `qc-pass`,
`hvg-pass`, `pca-krylov`) takes three things from `numerics/pass/stream.js`:
its shape (`streamShape` copies the cut's integers, gives the gene runs and
`permuted`, and refuses a `scopeRow` of the wrong length), its stream
(`streamBuffers` declares `head`, `ptr`, `minor` and `val` in each slot, plus
the `scopeRow` input) and its walk (`blockOf`, `grainOf`, `geneUnitsOf`,
`geneUnitFirst`/`geneUnitEnd`, `blockFirstRow`/`blockEndRow`, `scopeRowOf`);
the rows of a grain and of a row unit, and the genes of a gene group
(`grainFirst`/`grainEnd`, `rowUnitFirst`/`rowUnitEnd`, `groupFirst`/`groupEnd`),
are in `pass/grain.js` beside `geneRunFirst`/`geneRunEnd`, every range two
numbers. A change to the block form is one edit in
`stream.js`; `numerics-programs` holds that every pass program declares the one
block form and the pass's shape under every cut, and fails by the program's
name where one keeps its own copy. Each cell's factor is one function
(`cellFactor`), and a total given to a model (PCA's Pearson total) is known by
one rule (`pass/sums.js` `knownTotal`: `total ≥ 0` and finite, else none; gene
selection's models sum theirs over the genes they keep); `expression-transform`'s test runs each
program that normalises and holds what it reads to `cellFactor` (at awkward
totals: 0, NaN, negative, near the target, 2^24 − 1; PCA of log1p made from
counts against PCA of the same values given as stored, byte for byte).

`numerics/programs/matrix-totals.js`, the smallest pass program, reads the
matrix once as a stream and gives each cell's total and its genes with a value
(at scope rows) and the totals of the genes asked for, with the kinds of entries
in its summary; an entry that is not finite refuses the run
(`matrix-not-finite`). By cells a unit is a grain of the block, and the totals are plain
state; by genes a unit is a row unit owning its cells' totals (owned state, of
which a handed-over worker holds its own rows, gathered before `place`). It is
the totals step of every chain whose values normalise from counts with no
stored total, and it states its rates, so the first price of a method with a
totals step has a time.

#### The reader's pass

Six calls, each a line of the reader worker's table, the client and the
adapter (`reader/matrix-pass.js`):

| Call | Answers |
| --- | --- |
| `matrixPassFacts(element, {scope, genes})` | What a run is planned and priced by, from metadata and what the reader holds: orientation, pass rows, the gene axis and the selection, stored and read entries (exact where the pointers are held), the largest major, `permuted`, `prefix`, whether it holds counts (the data-mapping catalog's own answer, `reader/mapping-probe.js` `matrixValueFacts`, from the first stored values; a read of them that fails fails the facts, saying so), one traversal's cost and the cost at 10, 25, 50 and 100 % of the scope, a MatrixMarket folder's held rows |
| `matrixPassMajors(element, {scope, genes})` | The entries of each major the run's cut is made from (by cells one a grain, by genes one a selected gene) |
| `fillPassOrder(element, {scope, target})` | The scope row of each pass row |
| `streamMatrix(element, {scope, genes, plan, traversals, storeKey, hold, target})` | The blocks, traversal after traversal, two read at once (`READ_AHEAD`), posted as partial answers the page passes to the gang's first member, which copies them into the slots (on handed-over buffers, each member its share); those `hold` holds are handed over again, not read (below) |
| `heldPassWithin(name, bytes)` | Nothing: a pass held for the run is held in no more than `bytes` from now on, or let go (0) |
| `streamFree(id, upTo)` | The gang's release of the slots it read |

- **By layout.** A CSR or dense matrix (and a 10x feature type, a column window
  of its CSR; a Loom file through its view) is read by cells: the block's pass
  rows through the row access (`matrix-access.js` `rows.passBlock`), nearby
  rows one range, each row filtered to the selection and made canonical. A CSC
  matrix is read by genes: the block's selected genes in runs of genes stored
  together, kept at the pass rows on the decode workers (`passGenes`, the
  cell-subset read by gene, `retainPassRows`) and put together in the pass's
  block. The pass rows are held there as their lookup (`subset-entries.js`):
  for every cell or the first `k` stored rows none at all, a pass row being
  its stored row; for any other scope a rank bitmap, a bit a stored row up to
  the scope's last and the scope rows before each 32 of them, one lookup an
  entry at a quarter of a byte a row. A run of genes whose every entry is
  kept comes back from its decode worker as the arrays it filled, transferred;
  one that kept fewer copies what it kept, and each block is put together in
  the pass's scratch (`subsetByColumns`' `into`, which `passGenes` hands). A
  scope that is exactly the first `k` stored rows of a priority-ordered file
  reads each gene's counted entries (`varm['cellucid_prefix_counts']`).
- **MatrixMarket, read after its map.** The map's X holds no entry; the pass
  reads a store that holds the scope's rows, held for the call (`hold(rows)`:
  the stream's `ensure` when it holds fewer, then a second root). The page's
  reader is never swapped and its gene sample never grows. A share a pass holds
  is let go only once its last hold is released.
- **A layer read when it is first asked for** (the folder's other matrices,
  `transcode/later-matrix.js`). Until it is read the facts are the map's (its
  file's entries and size), so a price reads nothing and says what reading it
  first reads (`held.ensureBytes`); the hold is the reading itself, and the
  pass then reads the dataset's own store, as every pass after it.
- **What a pass holds**: its working-set part `compute read matrix <n>`,
  counted by the fill rule ({ref}`compute-record-mounted`) through one function,
  `fill-held.js` `passHeldBytes`, which the price calls too:
  - its pass rows of its own (a modality's matrix's: its rows of the scope's
    cells, those in stored order, the scope row of each); the scope's rows
    themselves are shared with the other reads of the scope;
  - whole: the blocks it makes, one a block read at once (`READ_AHEAD`), the
    pass rows' lookup on the reader and on each decode worker it may be sent to
    where it reads by genes, and what each block's reads make beside the block
    (by cells the longest row's entries as `passBlock` cuts them to the selected
    genes, or a dense block's list of the selected genes; by genes the block's
    kept entries until they are put together, at most the slot's);
  - the matrix as each block's reads decode it (`BlockRead`): a block's reads go
    out while the entries asked for and not yet handled are fewer than
    `inFlightEntries` (`AnnDataReader._inFlightEntries`: two slabs' worth on a
    disk, the link's largest request times its concurrency over a host), one read
    goes out whatever its size, and the read handed out is made into the block
    while the next go out; so a read holds at most `inFlightEntries` and the
    largest read past them (the longest stored row; the largest selected gene),
    each entry at its decoded size (a sparse matrix's index as stored and its
    value as `readNumbers` makes it, a 64-bit integer value twice), never more
    than the matrix stores, times the blocks read at once;
  - the blocks posted to the gang that have not landed. The writer
    (`numerics/engine/handoff.js` `openStreamWriter`) posts a block whole once
    its slot is free and fewer than `STREAM_WINDOW` (2) are under way, so these
    are two blocks at most, of a pass held resident too (the engine's
    `postedBytes` of the step); a block the gang freed has landed in every
    member, so the writer stops counting it on the release as well as on its
    landing, whichever word comes first.

  A MatrixMarket hold besides; all let go in one `finally`, however the call
  ends (done, stopped, superseded, a plan that ends early).
- **Background work on every decoder.** A pass's chunks, Zarr's and HDF5's
  alike, are `background` tasks on every decode worker the reader runs: a chunk
  a person's read needs is decoded first, and nothing caps how many of the
  pass's chunks are under way (`zarr/chunks.js` `decodeChunk` takes the read's
  flag, which its two calls in `zarr/array.js` pass from the read's activity).
  The gang and the decoders together may ask for more threads than the machine
  has cores ({ref}`compute-record-engine`).
- **Work nobody waits for gives way to a computation.** The reader worker does
  two kinds of work no one waits for: a gene index of a cell-major matrix built
  ahead of need (or going on after the genes it was built for were answered),
  and a built index being kept in this browser. Both run on the reader thread,
  the decode workers and the link, and take the reader thread only between
  parts of a few milliseconds (`INDEX_SLICE_MS`, 2), and only while no
  extraction the page waits for and no computation runs (`reader.js`
  `_backgroundTurn`). Every request of a computation the reader worker answers
  (its reads, its matrix pass, its result claimed, stored, read and mounted: the
  worker's `computation` group, `forComputation`) runs as the computation's
  (`_forComputation`), and a result being written holds the reader from its
  `computedClaim` to its `computedFinish` or `computedAbort` (`_holdComputation`,
  by write), the span of the run that computes it, so the gaps between a run's
  requests are its own too; the holds move to the reader that replaces the open
  one, and go with the computed store. A run claims its result as it starts and
  records or aborts it as it ends, so the reader knows a computation is under
  way without a message of its own; a result found kept is read, not computed,
  and holds nothing beyond its requests. A read that waits for the index (a gene
  a person asks for) makes it work someone waits for: it goes on whatever runs,
  and a paused index is woken as the read begins to wait (`onWaiting`). A kept
  index is made and written a piece at a time, each piece sized from what the
  one before took, so its making, its checksums and its write take about
  `INDEX_SLICE_MS` of the reader thread (`kept-column-index.js` `keepRun`,
  `KeptArray.pieces(nextBytes)`; the first piece 1 MiB). The index structure a
  slow link's pass 1 builds (`valuesOnDemand`) is filled in parts of
  `INDEX_SLICE_MS` (`_sliced`), with the reader's turn between them; a stop
  asked for meanwhile lets the fill end rather than lose what pass 1 read.
- **A decoded chunk's rate is its decoder's own time.** The decode worker times
  each chunk from the start of its decode to its end, a span shared with chunks
  decoding at once divided among them (`decode-worker.js` `DecodeTimes`), and
  answers it (`ms`); the pool notes that (`noteDecoded`). In this thread a chunk
  is timed from the start of its decode here. The rate never counts the wait
  behind the worker's other task, a new worker's start or the messages either
  way. It is the bytes over the time of the chunks decoded last, each byte
  weighing the same: a chunk of a few bytes (a path, a shape, an array's
  strings) takes a decoder half a millisecond, as one of 65,536 does, and an
  average of the chunks' own rates would be theirs.
  `decodingRate` (one decoder's rate times the chunks decoded at once) is
  what every reader of it takes, a local file's link rate among them
  (`linkMeasurementOf`).
- **Requests under way.** A pass keeps as many requests under way as the link
  runs for background work, from its first block to its last: each block asks
  for every chunk it touches at once (`matrix-access.js` `passGenes`, a run of
  genes stored one after another read as one range of the row indices and one
  of the values; `passBlock` by cells), and the next block's requests are
  queued while one is decoded, made and posted. The link decides how many run
  (`formats/io/link.js` `backgroundConcurrency`): over HTTP/1.1, five of the
  browser's six connections (the sixth is kept for a read a view waits for,
  {doc}`../22_decisions_link_model_and_request_planning`); over HTTP/2, one fewer
  than the highest concurrency its search found to pay, up to the host's
  streams. An `http:` host is known to answer over HTTP/1.1 from its first
  request (`link.js` `watchProtocol`): no browser asks for an `http:` address
  over HTTP/2 or HTTP/3 (HTTP/2 is negotiated by ALPN over TLS, RFC 9113 §3;
  HTTP/3 runs over QUIC). A burst's test of multiplexing holds a burst to its
  own round trip where that is shorter than the link's (the link's shortest is
  of earlier requests, an upper bound of a round trip now).
- **Generations and stores.** Every block asserts the reader's generation.
  Majors name the store they were made from (`'stored'`, or a MatrixMarket
  share's key); a stream whose store is another is superseded, and the run
  ends with "the cells were read again … Run it again", as it does when the
  reader released the read (its generation moved). Nothing plans it again.
- **Work shared by several calls.** Everything the AnnData reader reads once
  and keeps for the reads after it runs on a signal of its own and answers each
  read on that read's signal (`utils/abort.js` `SharedWork`, `SharedWorks`,
  `sharedOnce`): a read cancelled while another waits for the same work never
  fails the other; work every waiter left stops (nothing waits at the store any
  more) and is begun again by the next read; work that failed is kept by no one
  and read again by the next read. The reader's shared work, each with its home:

  | Work | Home | Kept |
  | --- | --- | --- |
  | A CSC matrix's column access | `reader/matrix-pass.js` `columnsOf`; the open view's `reader/matrices.js` `_matrixColumns` | the node / the matrix state |
  | Whether a matrix holds counts | `reader/mapping-probe.js` `matrixValueFacts` | the matrix as stored and log1p base |
  | The keys the file stores in a group | `resolve.js` `storedKeysOf` | an adapter |
  | The prefix counts of a level around a gene's rows | `reader/gene-columns.js` `_prefixLevelCounts` (`_levelCounts`) | the opening |
  | Open rows in store order (a subsample's CSR or dense matrix) | `reader/gene-segments.js` `_storeOrderMatrix` (`_storeOrdered`) | until the segment takes it |
  | Whether a 64-bit integer obs column holds identifiers past 2^53 | `reader/fields.js` `_holdsIdentifiers` (`_identifierColumns`) | the opening |
  | A subsample's kept rows' pointers (every kept row's, and first rows by count) | `views/cell-subset.js` `readRowPointers` (`ctx.pointerReads`, `ctx.prefixReads`) | the view |
  | The prefix counts of the level an opening opens | `prefix-reads.js` `startPrefixReads` (the reader's `_prefixReads`, `data/anndata/reader.js`) | the opening |

  What an opening reads ahead of need is the store's: a CSC matrix's column
  pointers (`_pointerReads`) and the title are read while the dataset opens, on
  no signal of the opening, so the opening's own signal stopping after it opened
  stops none of them, and the store's close does. They are carried to another
  opening of the same store. A read ahead that fails is forgotten (`reader.js`
  `readAhead`): the first gene that needs it reads it itself, and only a read
  that was waiting for the failed read is told of the failure. A data-mapping
  completion that failed is forgotten too (`BaseAnnDataAdapter`
  `completeMappingCandidates`), so the next ask reads again, and the counts
  fact's one chunk read stops once every asker has left (`probe.js`
  `storedValueFacts` takes read options; the reader's `probeMapping` takes a
  `signal`).
- **Whether a matrix holds counts has one home**, `reader/mapping-probe.js`
  `matrixValueFacts`: the data-mapping catalog (what the form says) and the
  pass (`matrixPassFacts`' `holdsCounts`, and `estimated` of counts that hold
  fractions, what a run is planned and priced by) ask it of the matrix as stored, once a matrix and an `uns['log1p']` base. A
  read of the first values that fails is kept by no one: the facts fail with
  "The first values of X could not be read (…), so whether it holds counts is
  not known.", the price reports it, a run ends with it, and the next ask reads
  again. Nothing is guessed in its place.
- **What the reader read** (its entries, the whole numbers a float32 rounds)
  reaches the kernel beside its arrays (`filled[role].matrix`).

#### The pass in a run

A kernel's `chain` names the steps that read the matrix by its expression
input's role: `streams: { X: { matrix: <role>, order: <its u32 order input>,
genes: <its genes input> } }`. A pass is one matrix and one gene set
(`chain.js` `passKey`: `matrix` and `matrix@mask`), each cut from its own
majors and priced from its own facts. When the chain opens (`run.js`
`openEngine`) the reader says the majors and the pass is cut from them; the
fills are the matrix, block by block during the step, and the pass order where
it is permuted (where it is not, the order input is handed over empty). A
selection's var positions are read on the page when the chain opens and handed
to every program of the pass. A run's chain stops before a plan whose pass
reads a gene selection an earlier plan of the same run makes (`chainSplit`):
that plan opens its chain once the selection is stored, so PCA, neighbors and
UMAP still share one chain. A later step of the same method reads the matrix as
later traversals (PCA's totals step, then its Krylov steps), so only the first
traversal pays the transfer where the source keeps what it fetched.

(compute-record-held-pass)=
#### A pass held between its readings

A run may read one pass many times: doublets on Suo read it 3 times for the totals and the gene selection and 24
times for the samples' components, PCA 13 or 23 times. The reader holds such a pass as its first reading made it and
hands it over again (`reader/held-passes.js`): nothing is asked of the file, decoded or cut a second time. The gang is
posted the same blocks in the same order, so no kernel knows of it and no byte of a result changes.

- **What is held** is each block packed (`numerics/pass/packed.js`): an entry's minor in 16 bits, with where each
  major's entries pass each multiple of 65,536, and its value as a whole number of 8 or 16 bits, with the entries whose
  value is not one listed apart by its bits (a larger count, a fraction, −0, NaN). Where that is no fewer bytes a
  block's minors or values are held as they are. Suo's 306 million entries of 8 bytes take 0.93 GB, 3 bytes each;
  a matrix of fractions takes 6.
- **Which passes** is known from the run's plan before anything is read: every pass more than one reading is made of,
  by one step or by several, in one chain or in the two of a method in two parts. A run that reads a pass once holds
  nothing and packs nothing.
- **One place decides** (`kernel-run.js` `planFor`, {ref}`compute-record-engine`), for the price and for the run: how
  many bytes a pass may hold, by the room the workers and the output streams leave. Where the room holds a part, the
  first blocks are held and the rest read on every traversal. A pass whose later readings would download again is
  always held; any other only where they take the reader longer than packing it once and handing it over again: a file
  of this machine read twice is not.
- **Before the first reading** what a pass will hold is known as a bound (`packedMostBytes`: 6 bytes an entry and its
  pointers, 8 at most), so the price says "holding up to"; once a run has held it whole, the reader's facts carry the
  size it had (`facts.packed`) and later prices are exact.
- **Let go** after the last step that reads it, and however the run ends: done, stopped, failed, or its dataset closed
  or replaced. Nothing is held from one run to the next. It is a part of the working set while it is held (`compute
  held matrix <n>`), counted block by block.

#### The price of a pass

A price is made of the same plan as the run, cut by the same rule from the same
counts (`passSizeOf` answers both; `numerics/pass/majors.js` `passCutOf`):

- by genes, each selected gene's stored entries, at most one a pass row;
- by cells, the stored entries of each grain of rows, from the row pointers the
  reader holds. A price reads them itself where the file is on this machine; over
  a link the first pass reads them, and the reader keeps what they say of the grains
  (`grainEntries`), 125 kB for a million cells, where it lets go of the pointers: a run that
  needs the memory has it do so (`trimResident`), as gene selection does in a page that
  hands its buffers over;
- where they are not known yet, the most any cut of the same entries can be
  (`cuts.js` `passPlanAtMost`): blocks that each hold more than a slot less the
  longest major, and two in a row more than a slot; a slot of a whole block or of
  the longest major. Such a price says "up to" of its memory, not of its time;
- for genes the run chooses first (PCA of a dataset with no selection yet), the
  fullest genes, as many as it may choose (`majorsOfMost`); the entries it is expected to
  read are said in {doc}`11_run_queue_and_price`;
- by cells, the most the selected genes hold bounds what the rows hold of them
  (`geneMost`, `cuts.js` `selectedMost`): a row pointer says how many entries a row
  holds, not of which genes. Each gene's entries are counted by any traversal of every
  gene (a gene selection's, QC metrics') or read from the matrix's gene index, and the reader
  keeps the last counts of every row and of the last scope (`matrix-pass.js` `geneEntries`).
  A traversal over a scope bounds that scope alone. What a pass holds packed of the
  selected genes, and what a program lays out of them, is planned within it; before any
  such traversal it is the rows' entries, or every selected gene in every cell;
- for a share of the cells the price has not told the reader of, the reader counts
  those cells for the price (`given`); for a share nobody has named, each gene's
  mean and four deviations of it (`majorsAt`).

So a price's memory is never under what the run counts. Spreading the entries
evenly instead said 3 to 23 % too little wherever the genes or cells differ
({ref}`compute-record-pass`, the price's memory, measured). The reads under way
at once are of one size for both as well: the reader keeps the size it chose
while that size still fills the link and is not twice what would
(`reader.js` `_inFlightEntries`), so a link measured again between a price and its
run changes neither. A step that reads a stream takes, traversal by traversal, the longer of
its share of the phases that read the stream and the reader's time for that
traversal, plus the phases that read none. A traversal after the first of a
stream held resident has no read term; one the reader holds takes what handing its
entries over again takes (`heldPassNs`, stated until a pass measured it). Of one
the reader holds in part, the blocks held are the first: the kernels take those
with nothing read beside them, and only then are the rest read, so each of the two
takes the longer of its own (`kernel-run.js` `passReads`).

The reader's time is the read plan's one cost model (`subsample-plan.js`
`passReadMs`). A traversal like one the reader made already is priced as that
one went: the reader times its delivery (`readMs`, from asking for each block
to holding it, without slot waits, reads under way at once counted together
once) and keeps what its last traversal of each matrix took an entry, by
fetching or not (`delivered`), which the next facts carry (`cost.readNs`). A
traversal is kept as one that fetched only where the host sent most of its bytes:
one the page's memory or this browser's kept parts answered for the larger part
took neither's time (at Suo the small scores after a module score read their genes
partly from memory, 17 to 26 ns an entry against 50 to 53 fetched, and so priced
UCell's pass at 0.87 to 1.13 s for about 2.2). The price asks the same of the
traversal it is of: one that will fetch a last few bytes of what is mostly held here
is priced by its own reads, not at the fetching pace (at Suo a score with all but 14
of its 1,896 chunks in the page's memory was said to take 1.6 s and took 0.6).
What a read was answered from on this
machine is counted where it is answered (`formats/io/activity.js`, `held`). Whether later
traversals read here or fetch again is the rule by which the parts are kept
(`kept-parts.js` `keepsFile`), asked by both: a server on this machine keeps nothing,
whatever version its file names, so its later traversals are priced as fetched. A
first traversal is the longest of the transfer over the link the facts carry
(`matrix-pass.js` `passLinkOf`: a host on this machine at its round trip at rest,
as every other read of it, `data/host-link-memory.js` `thisMachinePricing`; a remote
host at the round trip under load the reader measured; either at no less a
request than the host's pace, below, or before a pass has measured one than what a
browser takes itself, `STATED_REQUEST_MS` at this machine's pace; at the link's background concurrency, which
a pass's requests run at, and `passLinkOf` carries no other: six requests at once
is what reads are shaped for, five what a pass keeps under way on an HTTP/1.1
host), what it reads of what this browser holds already (the kept parts or the page's
memory, each read `STATED_KEPT_READ_MS`; a later traversal of a source that keeps
what it fetched reads all of it there), the decoding (the decoders' measured rate, `cost.decodeBytesPerMs`, times
their number) and the reader thread's own work: on the entries (`passEntryNs`,
stated at 14 ns an entry by cells and 0.5 by genes until a pass is measured,
`STATED_PASS_ENTRY_NS`: the filter, the canonical form, the copy into a block)
and on the decoded bytes it takes in, as this page measured it on its last
passes (`passIntakeNs`, `kernel-run.js`, an average with half the weight on the
newest) or, before any, as stated (`STATED_PASS_INTAKE_NS`, 0.7 ns a byte). What is
stated of a request, an entry and a byte is work of the browser's own threads, so it is
taken at this machine's pace once that is known (`price.js` `atPace`, {doc}`11_run_queue_and_price`). Each
place that thread spends its own time on a read's bytes counts it to the read's
activity (`ReadActivity.spent`): the decode pool sending a chunk or a run of genes
to a worker and taking its answer (a message of several reads' tasks shared by
their bytes), the stores placing a decoded chunk in its range
(`hdf5/read-plan.js`, `zarr/array.js`) and keeping a copy of one it used in part,
the conversions of a slab (`data/anndata/values.js`: 64-bit integers widened,
values converted), and the pass posting each block from the moment its slot is
free (the wait for the gang before that is the gang's). The pass reads what its
traversals added (`streamMatrix`'s `intakeMs` over its `decodedBytes`), apart
from its loop over the entries (`readerMs`). For the first traversal of a
versioned remote file the writes through to the kept parts are added, at the
rate this browser writes them (`keptWriteBytesPerMs`). An unsharded Zarr array on a web host fetches each
chunk by its own request (`stores/http.js` `objectRequests`, the array's
`chunkObjects`); this holds for every caller of `priceParts`. A pass by cells
that reads every gene counts each gene's entries (`geneEntries`), so a later
pass over a gene selection is priced at the share of entries those genes hold
(on the PBMC the deviance's 4,000 genes hold six times their share of the
genes). A traversal made only where an earlier one found it needed is counted
apart (a stream's `fewest`).

**A pass's time a request.** A host that answers one request at a time (a
server on this machine; the reader thread taking each answer in) takes a pass of
thousands of small requests at its own pace, not at its round trips over the
requests under way. The link measures it over its own requests of background
work (`formats/io/link.js` `passRequestMs`): over a stretch of ends with the
background concurrency of such requests under way (a pass keeps exactly that
many under way and none queued), the time between completions less their bytes'
transfer, over every end of the stretch, kept once the stretch ends. A pass is
priced at no less a request (`passLinkOf`), a host of this machine's too: the
pace is the host's, not a moment of the machine (`thisMachinePricing` still
prices such a host's round trip at rest and takes no live time a request under
load). Requests a page's view waits for are not counted (Tried and reverted).

**The round trip of a host on this machine, asked for at rest.** Until a pass has
measured such a host, a first pass is priced at the shortest round trip known,
and an opening's requests all go out while the page and its workers start: on a
machine at work with other programs even the shortest of them is several round
trips, and a pass of a thousand small requests carries all of it. So where the
page measures this machine's pace ({doc}`11_run_queue_and_price`, "A short
measure before any run"), once it is idle, it asks the host first, three times
one after another, for one byte (`formats/io/link.js` `measureAtRest`, asked by
`matrix-pass.js` `measureLinkAtRest`), and a form prices again where the round
trip got shorter. Nothing is asked of a web host, of a file, of a host a pass has
measured, or while anything is under way. The round trip cannot be bounded by a
stated value: a tunnel to a far server is a host of this machine too, and its
round trip is real.

**Kept across visits.** What a pass's requests took the host is kept per host in
this browser with its other link measures (`data/host-link-memory.js`; the reader
worker reports it in its link measurement, `linkMeasurementOf`, and the page
keeps it, `rememberHostLink`). A visit's passes are priced at the kept pace until
one of its own measures the host (`rememberedPassPace`, inside `pricingLink`),
whatever else the opening measured: an opening's reads cannot measure it. The
kept pace is not scaled by the round trips as the kept rate and round trip under
load are: it is a floor of a request's price that binds only where the host's
own pace is slower than its round trips over the requests under way (a server
answering one request at a time), and that pace does not follow the path; where
the round trips bind, they price the pass. A host never visited has none: its
first pass is priced at its round trips, or at the 0.35 ms a browser takes for
each request however near the host is, and the price says it is estimated
(`price.js` `unknownPassPace`: a pass whose first traversal fetches requests, is
not priced from what an earlier traversal took an entry, over a link that knows
no pace or is not measured; `passLinkOf` hands the pace, null where none is
known). No method is named. While the machine's link is held, the kept pace is
not weighed, as nothing else kept of the host is (`plannedHostLink`). A visit's
measures are blended into the record's by one function (`blendedMeasure`): each
weighed by the bytes it rests on, the record's at half its weight. The round
trip and the rate are measured by every visit and rest on its delivered bytes
(`evidenceBytes`); the round trip under load and a pass's time a request are
measured by some visits only, and each rests on the bytes of the visits that
measured it (`loadedEvidenceBytes`, `passEvidenceBytes`). A visit that measured
none of one leaves it and its weight as they are.

**What the page's memory holds.** The page keeps the last bytes its readers
fetched (`data/byte-range-cache.js`, the `fetchedRanges` share of
`memory-budget.js`), the least recently read let go of first. A traversal that
fetches no more than that share finds all of it again: a price counts what is
there now as read, not fetched, and every later traversal as a local one. The
reader says both costs, with what is there and without (`subsample-plan.js`
`matrixPassCost`, `inMemory`). The share is of what the working set leaves, so it
shrinks as a run takes its arena: the price takes the first where the traversal fits
the share beside what the run it prices holds (`app/compute/price.js` `costOf`,
`staysInMemory`; half the room for a run not planned yet). A larger one finds
nothing of the last when it comes to it, whatever is there now, and is priced as
fetched. The cache tells each reader what it lets go of
(`formats/io/range-cache.js`), so a price asks nothing and a traversal of a matrix
larger than the share does not ask for each chunk it no longer has.

**Work over the genes that hold an entry.** A phase that works only on the genes
holding an entry states its work over them: gene selection's loess fit
(seurat_v3), each point's local fit over its window of the genes that vary, and
the shares of the Pearson residuals and the deviance, one a gene with counts in
each batch (`hvg-pass.js` `work`, over `genesWithEntries`). The pass's cut says
how many of its selected genes hold an entry as far as the reader knows
(`numerics/pass/cuts.js` `passPlan`, `integers.genesWithEntries`): by genes the
stored columns (`matrixPassFacts`, `matrixPassMajors`); by cells, what the last
traversal of every gene and every row counted (`geneEntries`), else what the
matrix's gene index counted in its first pass (`sparse-column-index.js`
`entryCount`, through the access's `countedEntries`): an index built ahead of
need after the opening or kept in this browser, used only where it is of every
stored row of the matrix (an index of a subsample's open rows says nothing of
cells it does not hold). The index counts stored entries, a stored zero or a
duplicate among them, so it is a bound of the canonical count a traversal makes;
on the PBMC both give 23,036 genes. A traversal of fewer rows (a scope of some
cells) counts fewer and bounds nothing of a larger scope: it gives a selection's
share of the entries, never the count. Where the reader knows none (a CSR file
before its index has counted or any traversal of every row, a dense matrix
before one, a MatrixMarket folder's matrix), the facts say null, the cut takes
every selected gene, and the price is said to be estimated wherever that count
changes it (`price.js` `priceOfPlans` prices the run once more with none: a
method whose work does not follow the count, QC metrics, is not). The kept
runs of a phase (`cellucid:kernel-runs:v2`, {ref}`compute-record-engine`) are
each the calls and the count its work states with the time it took, so a run
kept for one count is placed by its stated time, never read as a rate of
another. A later traversal fetches again
only where the source keeps nothing of what it read. The price says the
traversals, the bytes downloaded, kept already and kept by the run, the bytes
held, and the matrix read (`passes`, `downloadBytes`, `keptBytes`, `keepsBytes`,
`reads`, {ref}`compute-record-run`). A price on a share of the cells takes the
reader's cost at the least of the priced shares that holds it (`costAt`), so a
share never costs more than every cell.

**What making a result again costs** is in its record (`cost.ms`, what the
computed store's room weighs a result by): for a method that reads the matrix,
its price in the run's own chain with nothing the kept parts hold now, from the
rates the run just measured (`price.js` `remakeMsOf`, `made.remakeMs`); for
every other method, what the run took.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-22 | A price is cut by the run's rule from the run's counts (`passSizeOf`, `passCutOf`), and by the most any cut can be where a count is not known | An even spread is no bound: where genes or cells differ, a block that ends early and a slot of the largest block hold more, so PCA, gene selection and ComBat were priced 3 to 23 % under what they counted | A margin on the even spread: no margin bounds an uneven matrix, and it overstates an even one |
| 2026-12-22 | The reader holds a pass a run reads more than once, packed, and hands it over again; the run's one plan says how many bytes of it, for the price too | A page that does not share memory with its workers, or whose room does not hold a resident stream, read Suo 27 times for doublets, each time tens of thousands of requests. Packed it is a third of a resident stream's bytes and in one place, so a room that holds the run nearly always holds it | A resident stream alone: handed over, its shares are held on every worker at about twice the block. A copy kept for the next run: nothing says there is one, and the room is the page's |
| 2026-12-22 | A stream stays held resident where the room holds that as well as the pass packed | It is for small data, which fits: there the packing, the posting and the unpacking of a block weigh as much as the kernels that read it. On 10,000 cells PCA took 4.4 to 4.6 s with it and 5.8 to 6.3 without, Seurat v3's gene selection 0.8 s and 1.6 to 1.8. On Suo, with shared memory, it saves doublets 4 to 6 % for 2.6 GB more | The packed pass alone, one choice fewer for the plan |
| 2026-12-22 | A pass is held where a later reading would fetch again, or where the later readings take longer than packing and handing over again | A file of this machine read twice is read in less time than it takes to hold (a gene-major matrix: about 5 ns an entry against 13) | Holding every pass read twice |
| 2026-12-22 | A read of what this browser holds already is priced at 0.3 ms (`STATED_KEPT_READ_MS`) until a traversal measures it | A matrix of many small chunks is as many small reads of the kept parts, or of the page's memory: a traversal of Suo waits 9 to 12 s for them, and was priced at the entries alone, under 2 s | Counting kept bytes as free |
| 2026-12-23 | The page's memory is counted where the traversal fits its share beside the run being priced, by the bytes that run holds | A run was taken to hold half the room, whatever it held: at Suo on a page of 16 GiB each step of Prepare after the first was priced as downloading 1.4 GB again, 25 to 30 s for runs of 5 to 13 that asked for nothing (Measurements) | Half the room for every run |
| 2026-12-22 | The page's memory is counted only where the traversal fits its share beside a run that holds half the room (what the run holds since 2026-12-23) | The share is of what the working set leaves: Suo's bytes fitted it at rest and not beside gene selection's arena, so a run priced at 6 s fetched everything again in 26 s | The share as it is before the run |
| 2026-12-22 | A time said as a ceiling takes a request at 0.6 ms where none is measured (`STATED_REQUEST_MOST_MS`); an expected time keeps 0.35 | "Up to" is a promise, and 0.35 is the middle of what machines take | One stated rate for both |
| 2026-12-23 | A host on this machine is asked three small requests while the page rests, where the first pass over it is to be priced (`measureLinkAtRest`) | The opening's own requests measure the machine's load with the host: with other programs at work while Kanemaru opened, PCA's first price was up to 1.5 times its time, and up to four times on a busy node; asked at rest it is the same whatever ran during the opening (Measurements) | A stated ceiling on a loopback round trip (a tunnel's is real); dropping the opening's round trip (then nothing is known until a pass ran) |
| 2026-12-22 | A pass's requests before one is measured are priced at 0.35 ms each at least (`STATED_REQUEST_MS`) | A host on this machine was priced at its round trip at rest, about 0.28 ms a request, and a browser takes 0.29 to 0.36 ms of its own, so the price could name a pace no browser reaches. Under Playwright's driver a request takes more still: the scale spec measures that and adds it to the first price it judges | The round trip at rest alone |
| 2026-12-23 | A traversal of a pass held in part is priced as two stretches, the blocks held and those read, each the longer of its own kernels and its own reading (`kernel-run.js` `passReads`) | The blocks held are the traversal's first, and nothing is read beside the kernels that take them. PCA of 100,000 cells × 4,000 genes, 69 % of its pass held, took 194.6 s where the longer of all its kernels and all its reading said 139.7: the reading was said at 127.1 s and took 136.5, and for 49.7 s the reader waited for the workers | The longer of the two over the whole traversal; the blocks held spread over the pass, so that reading overlaps them (the reader and a step that keeps blocks would have to choose the same ones: not built) |
| 2026-12-22 | What the page's memory holds of a matrix is priced as read there, for a traversal it can hold whole | Module scores and UCell after another score, and every later traversal of a matrix under the share, made no request and took a third of their price | Counting what is there now of any matrix: the least recently read goes first, so a traversal of a larger one finds none of it |
| 2026-11-16 | The pass lives in the reader's compute reads, in scope space (original positions, the run's scope, no gene sample), and reuses the row and gene reads of `matrix-access.js` | One read path for every format; the open cells' gene stream works in another space (the open cells, a gene sample) | A page-side pass driver; the analyses' gene stream |
| 2026-11-16 | Per-gene sums in ascending pass row, which is the stored row order; per-cell sums in gene order; one sequential float64 sum a gene | One result per recipe whatever the cut, the workers, the orientation or the engine. A compensated sum would change no result that matters and cost a pass | A tree that depends on the cut; Welford with runs of zeros |
| 2026-11-16 | The grain is 64 rows | Small enough that a block of a few thousand rows splits over every worker; large enough that folding the grains costs nothing | 4,096 rows |
| 2026-11-16 | The moments are plain sums, with the cancellation bound written here (Measurements) | scanpy's own formula; the bound is small for counts | A two-pass variance (another traversal) |
| 2026-11-16 | A `matrix-totals` step in each chain that normalises from counts with no stored total | One program every normalising chain reuses; the totals traversal is at most about one thirteenth of the default chain (Measurements) | Each program summing its own totals in a first phase |
| 2026-11-16 | One block form for every kernel, sparse only; a dense source is delivered as sparse blocks | A fully dense block costs 0.99 to 1.14 times the same arithmetic without an index through the sparse kernels | A dense block flag every kernel reads |
| 2026-11-17 | `canonicalInto` holds the canonical rule alone; the kinds of entries, the search of a block and the order of keys live beside it | `entries.js` is in the kept gene indexes' and converted stores' code fingerprints: a helper added to it would empty them whenever it changed | Helpers in `entries.js` |
| 2026-11-17 | A row read is its canonical entries (`sparseRowFrom` calls `canonicalInto`) | One rule for a cell's row, a gene's column and a pass; a row read for an analysis held stored zeros a column did not | Rows read as stored |
| 2026-11-17 | An unsorted major is ordered by a key sort (`minor · 2^21 + position`), in runs of 2^21 merged stably | The comparator sort cost 88 to 98 ns an entry, the key sort 15.2 (same bits on 71.8 M entries of 121 matrices); runs of 2^21 keep every key exact for any index an index array holds, with no limit and no refusal | A comparator sort; one span chosen per call, which loses bits past a minor index of 2^27 |
| 2026-11-17 | One block made at a time; the reader reads the next block while the gang works on the slot just written (two blocks read at once since 2026-11-18, below) | Reading binds, not the copy | Several blocks made ahead |
| 2026-11-17 | The CSC pass reuses the cell-subset read by gene, with the pass rows retained on the decode workers for the pass's life | One implementation of keeping a gene's entries at some cells, its canonical path for a duplicate or unsorted gene included | A second gene read for passes |
| 2026-11-17 | A kernel names the matrix by its input role; the run's chain cuts it | The cut depends on the data (the majors, known when the run opens) and, for a price, on the facts; a kernel then never learns whether a pass is permuted | A cut in the kernel |
| 2026-11-17 | The majors are read when the chain opens, once a run | The chain's layout depends on the cut | A layout before the data is known |
| 2026-11-17 | No per-block synchronisation term in the price | A phase's measured time holds each of its calls' barrier | `blocks × syncMs` |
| 2026-11-17 | The remake cost is the price with nothing kept, not the run's time | A run that read its file's kept parts was fast because of them; once they are removed, making it again fetches the file, and the room should know that | The run's wall time, which wave 0 recorded |
| 2026-11-17 | The writes through to the kept parts are added to the first traversal, not overlapped | Measured: on a fast link the writes add 4.0 s to a 5.6 s pass (what the measured write rate gives); on a slow link they fill its waits. Adding prices both within 0.95 to 1.03; overlapping prices the fast link at 1.83 | `max(transfer, decode, entries + writes)` |
| 2026-11-17 | MatrixMarket keeps its held store (the parsed matrix) rather than parsing on every traversal | It is only 1.5 to 2.5 times faster a traversal on a local file, but a remote share would be downloaded again on every traversal, and gunzip is one thread | Parsing the text on every traversal |
| 2026-11-18 | A held subset's lookup on the decode workers is a rank bitmap; every cell and a prefix are rows below `k`, looked up not at all; the gallop over sorted rows stays for a one-off subset (an analysis's cells) | One lookup an entry, as fast as a table of each row's position (2.6 against 2.6 ns an entry for a tenth of Suo's cells, 6.9 against 6.5 for a half) at a quarter of a byte a stored row where the table takes 4 (Suo: 140 KB against 2.2 MB on each decode worker; a 100 M-cell file: 25 MB against 400 MB). A pass row is its stored row for every cell or a prefix. A subset read once puts each cell at its place in the order it was given, which a rank cannot say | A row table `Int32Array(nObs)`; the identity held as a subset (8 bytes a cell on each worker, galloped through on every entry); one lookup for every subset |
| 2026-11-18 | Whether a matrix holds counts is read once, in the data-mapping probe, and the pass asks it there; a failed first-values read fails the facts | The form and the run must read one answer; a second home (the pass's own cached probe) kept a failed read as "unknown" for the node's life, and a run then resolved Automatic to seurat and PCA's values to stored without a word | A cached null; a second probe; resolving Automatic from an unknown |
| 2026-11-18 | Work several reads share (column access, stored keys, the counts fact, the reader's prefix counts, rows in store order, the identifier scan, row pointers) runs on `SharedWork`, each waiter on its own signal; what an opening reads ahead runs on no caller's signal and is forgotten if it fails | One caller's stop never fails another, the rule `utils/abort.js` states for every shared read. A read ahead joined by the opening would stop once the opening ended or was stopped after it returned, and the first gene would read it again; reported to a read that did not wait for it, its failure failed the first gene read (and was carried to the next opening) | A promise cached with its first caller's signal; a hold handed from the opening to the reader (the same result with a release on every path) |
| 2026-11-18 | A superseded pass ends its run, and nothing plans it again; a recipe's file inputs are checked against the catalog before any read | The run cannot know whether the person still wants it on the new cells; the recipe path must refuse a missing input with words and a code, as the run path does, and a read must not be its check | Re-planning from the majors inside the reader; the reader's plain error reaching the person |
| 2026-11-18 | Every cell of a modality's matrix is the cells it measured | A computation on a modality runs on the cells it measured at most, so that is what "every cell" means for its matrix; a price, which tells no scope, priced every cell and failed | A refusal of the price; telling a scope on every form change |
| 2026-11-18 | A pass reads two blocks at once | QC metrics' time followed the test host's answer time (3.1 to 3.5 s at 0.7 ms a request, 6 to 9.6 s at 1.5 to 4 ms): a block was read only once the one before was posted, so the link was idle while a block was decoded, cut and posted | More blocks at once (each holds a block and its slabs more; two kept QC within one mode) |
| 2026-11-18 | The pass programs take their shape, stream and walk from `pass/stream.js`; `matrix-totals` is the smallest, no longer a template | Four programs restated the stream's declaration and the shape: `blockOf` had four copies, `rowsOfUnit` three, `grainRows` two, the scope-row placement five, and the guides told the next builder to copy `matrix-totals.js` | A template program each pass program copies |
| 2026-11-19 | A first pass over a host on this machine is priced at its round trip at rest (since 2026-11-20 at no less than the host's own time a request of a pass, below); an `http:` host is HTTP/1.1 from its first request | The round trip under load is the median of the opening's last requests, taken while the opening's own reads kept the reader busy: the moment the file opened in, not what a pass's requests take (QC's first price on Suo varied 2.7 to 9.5 s on one code path). A loaded machine could make a burst pass the multiplexing test: the loopback test host was taken for HTTP/2 (`backgroundConcurrency` 99) in one of six loaded runs | The round trip under load for a host of this machine; learning an `http:` host's protocol from bursts |
| 2026-11-19 | The reader's request scheduling is not changed; the sixth HTTP/1.1 connection stays free during a pass | Nothing in the reader holds the requests under way below the link's concurrency (Measurements), and the price follows the depth already (0.54 to 1.01 of the run's time at every answer time measured). A browser serves what it queues beyond its connections first come, first served: a pass holding all six would make a read a view waits for wait behind up to two blocks' requests. The cost is at most a sixth of a request-bound pass over HTTP/1.1, and nothing over HTTP/2 | Reading more chunks at once (a block already asks for every chunk it touches; the link decides how many run) |
| 2026-11-19 | A Zarr chunk read for a pass is a `background` task, as an HDF5 chunk already was | `decodeChunk` sent every Zarr chunk as a foreground task whatever its read: a pass over a Zarr store (Suo) went ahead of the page's own reads, against the decode pool's priority rule | Foreground by format |
| 2026-11-20 | The reader's work nobody waits for (a gene index built ahead of need, one being kept) waits while a computation's requests run and while its result is written, and takes the reader thread in parts of about 2 ms; a read that waits for the index makes it work someone waits for | Opening the PBMC (CSR) lists its genes right after the first view, which starts the by-gene index about 0.4 s before QC metrics is asked; its keeping followed, ten pieces of 16 MiB each a CRC-32 and a synchronous write of 40 to 55 ms on the reader thread, yielding only to a graph's extraction. QC's first three `computedPut`s took 116 to 136 ms each (1 to 10 ms without) and its `mount` 356 ms (6 ms). Gating on a computation's requests alone left each request behind at most one piece; smaller pieces alone left the index taking turns between a run's requests (the landing's 20 sequential requests). Holding the reader for the run's whole write removes those turns | A grace after each computation's request (a fitted timeout); pausing the index during every page read (a field's or a gene's colours is one short read; the index's 2 ms parts already keep it near its idle time) |
| 2026-12-23 | How fast chunks decode is taken from chunks a running decoder decoded on a worker; a worker's first of its decoders and a chunk decoded in the reader's thread say it only until there is one (`decode-pool.js` `noteDecoded`, the worker's `ready`). A chunk decoded between two ticks of the clock counts, with no time | Opening a PBMC file in Firefox decodes 34 chunks, 28 of them small ones in the reader's thread: one of 114 bytes took 118 ms, its decoder's loading and the thread's other work in it, and a worker's first of 413 KB took 51. All together said 4 MB/s a decoder, the chunks after them 37, and QC metrics was first said to take 15 to 20 s and took 4 | Counting every chunk; leaving out what the clock says took no time; no rate until a decoder runs, which prices a pass without its decoding |
| 2026-12-22 | How fast chunks decode is the bytes of the last ones over their time, forgotten by the bytes decoded since (`decode-pool.js`, `RATE_RESTS_ON_BYTES`) | The average gave each chunk's own rate one vote in eight. Opening a mapping's reference decodes some twenty chunks of 8 to 328 bytes around one of 262,144: the decoders then stood at 36 to 40 MB/s, two chunks later at 196 to 295, and one pass over one matrix was priced at 30 s in one step of the mapping and 7 in another. By bytes they are 300 and 370 | A part a chunk and a part a byte, fitted: closer for tiny chunks, which cost a pass nothing; the average over chunks |
| 2026-11-20 | A decoded chunk is timed on its decode worker, from the start of its decode | The rate is one decoder's, and the price multiplies it by the decoders a pass keeps busy (`decodingRate`). Timed from the hand-off, a chunk sent while its worker decoded another (two a worker), or to a worker still starting, counted the wait as decoding; beside the index's decodes the PBMC's first QC price was 0.84 to 1.16 s instead of 0.71 s | Timing from the hand-off |
| 2026-11-20 | A pass's reader is priced a time a decoded byte it takes in, beside its time an entry | The reader thread's time on a traversal was 700 to 766 ms on the PBMC (by cells) where its loop over the entries took 397 to 420; the rest, 255 to 370 ms for 287 to 291 MB decoded, was the chunks handed to the decoders and taken back, placed in their ranges, the indices widened from 64 bits, the blocks posted. By genes on Suo the same work took 350 to 410 ms for 350 MB beside a loop of 27 to 35 ms. The price had counted the loop alone, so QC metrics' first traversal of the PBMC was priced 445 ms for about 800 | A larger stated time an entry (the work follows the decoded bytes, 12 a stored entry on the PBMC's int64 indices, 8 on Suo's); the residual of a traversal less its other terms as the reader's time (it takes in whatever the link term misses) |
| 2026-11-20 | The reader's intake a decoded byte is measured on each pass, counted where the thread spends it, and the stated value is the same quantity | A first statement of 1.1 ns a byte came from a sampler of the thread's whole busy time, which held yields and waits that are no work of the pass. Counted where it is spent: 0.56 to 0.77 by cells on the PBMC, 0.60 to 0.86 by genes on Suo shared, 0.78 to 0.86 handed (25 passes, median 0.71): stated as 0.7 | Keeping the sampler's 1.1 as the stated value beside a measured value of another quantity: the first price and every later one would disagree by the difference |
| 2026-11-20 | A pass's fetches are priced at the link's background concurrency | `passLinkOf` passed the link's shaping concurrency beside it, and the transfer took the shaping one (six on an HTTP/1.1 host): a pass's requests run behind the page's reads at five, measured 4.9 under way on average over Suo's 5,334 | Pricing a pass at every connection |
| 2026-11-20 | A pass's requests are priced at no less than what the host took a request of the last pass over it, measured over the link's own requests of background work at the background concurrency, requests waiting or not, and kept once the pass ends; a host of this machine's too | Suo's pass keeps exactly five requests under way and none queued, so the link's time a request under load (which needs requests waiting) was never measured, and it was forgotten at every break anyway. During Suo's pass each request took 2.03 to 2.08 ms on average with five under way, against a round trip of 1.13 to 1.45 ms: the host answers about one request every 0.4 ms. Measured over a pass's own requests it is 0.39 to 0.64 ms on Suo (loads 10 to 76), its 5,334 requests then 2.1 to 3.4 s against traversals of 2.4 to 3.8 s, where its round trips over five priced 1.6 to 1.7 s | Counting every stretch with the background concurrency under way, the page's own reads included (an opening's bursts measured 0.15, 0.41, 0.53 and 1.06 ms a request and priced QC metrics' first run on Suo at 0.89 to 2.12 times its run); keeping only a stretch's last window (16 ends) |
| 2026-11-20 | seurat_v3's fit and the shares are stated over the genes that hold an entry, as the reader knows them, carried by the pass's cut | The fit was stated as `B·G·window(G)` over every gene; it runs over the genes that vary (on the PBMC 23,036 of 33,538), each point's window theirs, so the PBMC's step was priced 5.2 s for a 1.8 s run. Over the genes that hold an entry: 2.3 to 2.4 s for 1.8 to 1.9 s shared, 3.14 s for 2.98 s handed | A second count after the run (the plan's own `fitCount`), which no price before it can read; a stated rate refitted to the PBMC |
| 2026-11-20 | A row-major file's genes with entries are read from its gene index once the index's first pass has counted them, at no read; before, the price is said to be estimated where the count changes it | seurat_v3 as the first computation of a fresh PBMC page was priced over all 33,538 genes, 2.06 times its run; once the index built ahead of need has counted them (0.4 to 0.7 s after the opening on an idle page), 2,362 and 2,368 ms for 2,149 and 2,128 ms (1.10, 1.11; load 16 to 17). Before it has, 3.82 s for 2.07 to 2.26 s (1.70 to 1.85), said estimated | A sampling read of the gene indices for every first price (it costs every person a read); another dataset's share; a count from a traversal of fewer rows (it bounds nothing of more) |
| 2026-11-20 | A traversal's genes with entries bound a later scope only when it read every row; a dense matrix's traversal counts them too | The count a traversal of a scope of some cells made was kept as the bound of every later pass, of more cells too (QC metrics of the visible cells, then seurat_v3 of every cell priced over too few genes); a dense matrix's traversal counted none | Keeping a traversal's counts of fewer rows as a bound |
| 2026-11-21 | A pass's time a request is kept per host across visits and prices a visit's passes until one of its own measures the host; a host never visited is priced at its round trips, said estimated | The first pass of every visit was priced at the round trips: QC metrics' first price on Suo 0.62 to 0.89 of its run. Kept, a revisit's first price is 0.92 to 1.01 of its run where the first visit's was 0.77 to 0.84 (loads 15 to 19) | A stated time a request for a host of this machine (a fitted constant); scaling the kept pace by the round trips as the kept rate is (the pace that binds is the server's, not the path's) |
| 2026-11-22 | A pass's count and its price are one function of the fill rule (`passHeldBytes`): the reader counts from what it opened (the link's `inFlightEntries` at the read, the dtypes, the longest row, the largest gene), the price from the facts the reader gives of the same (`matrixPassFacts`' `blockRead`) | A pass counted `READ_AHEAD × 2 × SLAB_BYTES` of slabs (128 MiB) and the price three 1 MiB pieces under way, whatever the matrix held: a 360-entry matrix's pass counted 134,223,032 bytes. Two slabs at 8 bytes an entry also undercounted a disk read of float64 values (12 bytes an entry) and a remote host whose window (its largest request times its concurrency) passes two slabs. A bound the two compute differently would drift | A bound of the reader's beside the price's |
| 2026-11-22 | Each read is bounded by the matrix, and the blocks read at once multiply it | Two blocks read at once read disjoint majors within a traversal, but a stream of one block a traversal reads the same majors in consecutive traversals | One bound of the matrix for all reads together |
| 2026-11-22 | The blocks posted and not landed are bounded by the engine's `streamBytes` (shared: the slots in the arena; handed: each member's shares of its slots, every member counted), and a freed block counts as landed | The writer posts a whole block at once, so a piece size bounds nothing, and it dropped a block only on its landing word: a landing that came after the release kept the block counted with nothing to bound the count. The release is posted only once every member has passed every call naming the blocks it frees, so their pieces are in every slot that takes them | Three pieces under way; dropping a block on its landing alone |
| 2026-11-21 | Each kept link measure rests on the bytes of the visits that measured it, blended by one function | The round trip under load was weighed by every visit's bytes, also of visits that never measured it, and two copies of the rule were written out beside a third: a browse of 1 GB that measured none held a kept 400 ms against a next visit's 800 ms at 464 ms where the visits that measured it say 667 (`host-link-memory-contract`) | Weighing an optional measure by every visit's bytes; fading a measure on a visit that did not measure it (nothing to weigh it against) |

### Measurements that justify it

**A full traversal with no kernel** (2026-11-16, two reads in flight, blocks of
2^21 entries, the selection and the scope applied; load averages beside):

| Source | Picked from this computer | Served over loopback HTTP |
| --- | --- | --- |
| Suo, Cellucid-ready Zarr (CSC; 561,947 × 5,103; 43,691,461 entries; 16,384-element zlib chunks) | Chromium 0.93–2.1 s (load 52–79); Firefox 4.2 s at 1 decode worker, 1.4–1.7 s at 4–8 (load 24–28); WebKit 1.9–2.8 s (load 17–18) | request-bound, about 10,700 requests a traversal: Chromium 3.7–7.6 s (load 21–30); WebKit 5.2–6.5 s; Firefox 14–44 s at a load of 57–163 (not a usable number) |
| Its CSR copy | Chromium 0.85–1.5 s; Firefox 1.3–2.1 s at 4–8; WebKit 3.2–4.3 s | Chromium 9.9–22 s (load 50); WebKit 6.5–10.5 s |
| 10x PBMC 10k v3 `.h5` (CSR by cell; 11,769 × 33,538; 24,825,783 entries; int64 indices) | Chromium 0.49–1.1 s; Firefox 0.69–1.4 s at 2–8; WebKit 0.28–0.77 s | about 600 requests: Chromium 0.40–1.2 s; WebKit 0.29–1.2 s; Firefox 0.72–3.1 s |

What binds: decoding in Firefox below 4 decode workers; the request count of a
Zarr folder of small chunks over HTTP (the reader thread busy 4–20 % of the
time); the reader thread on the 10x `.h5` from 4 decode workers on (busy 60–85
%, converting int64 indices and ordering unsorted rows). The reader's own time
an entry with no kernel was 20–45 ns from a picked file in Chromium and WebKit,
30–100 ns in Firefox at 1–2 decoders, 100–200 ns from a served Zarr folder and
12–50 ns from a served 10x `.h5`.

**Nothing is reused from one traversal to the next.** The decoded-chunk cache
(256 MiB in Chromium, 128 MiB in WebKit) is smaller than a traversal's decoded
bytes (Suo: 333 MiB), and least-recently-used over a cyclic scan keeps nothing:
traversal 2's hit share equals traversal 1's (1.5 % with every gene, 55 % with
4,000 genes). This is why a pass read more than once is held for the run
where the room holds it ({ref}`compute-record-held-pass`).

**The share of a block a bound leaves empty**: CSR with 4,000 of Suo's 5,103
genes 21 %; CSR with 4,000 scattered genes of the PBMC's 33,538 89 %; the PBMC
with scanpy's `seurat` top 4,000 88 % (they hold 12 % of the entries); CSC under
a half-cell scope 50 %. No float follows from it.

**MatrixMarket** (the PBMC as 10x-style text: 302 MiB, 77 MB gzipped; Node, load
40): a traversal parsing the text took 0.82–1.4 s, gunzip alone 0.67–1.5 s (one
thread, binding from 2 decode workers on), against 0.3–0.8 s for a stored matrix
of the same size.

**The totals traversal's share of the default chain** (2026-11-16): one
PBMC-size cell-major traversal reads in 0.3–0.8 s in Chromium and WebKit and
0.7–1.5 s in Firefox; the default Prepare chain on the PBMC reads the matrix
about 13 times, each costing at least one such read, while the kernels on top
are small (PCA's work over the 12 % of entries the selected genes hold is under
0.1 s a traversal). The totals traversal is therefore at most about 1/13 (7.7
%) of the chain, under the tenth that would have moved the totals into each
program.

**The variance's cancellation bound.** A sequential float64 sum of `n` squares
has a relative error of at most about `n·ε` (ε = 2^-53), so the variance's
relative error is at most about `n·ε·(1 + mean²/var)`. For a gene of counts,
whose variance is at least about its mean, at a million cells and a mean of 100
the worst case is about 1e-8 of the variance and the typical error (`√n·ε`)
about 1e-11; the values summed are float32 (6e-8). The test holds the mean and
the variance against numpy's two-pass formula within 1e-13 and 1e-11.

**`matrix-totals`** (Node 26, one thread, a 20,000 × 4,000 matrix of 4,799,215
entries, load 19): by cells 9.5 ns an entry, by genes 13.0; with 2,000 genes'
totals asked for, by cells 34.7 (every unit's binary search of every row), by
genes 15.7. Its stated rates are 1.3 ns an entry on shared memory and 1.5 on
handed-over buffers (the three engines' kernel rates, 0.9–1.8).

**The price against the run** (2026-11-17, `matrix-totals` over every cell and
gene, Chromium 158, three runs in one page, alone among heavy jobs; the first
run has no rate and says "time not known yet"; at the gang and decoder split of
that day, 6 workers and 2 decoders):

| Source | Transport | Load | Run 2: price / took | Run 3: price / took | Peak priced | Reader ns an entry |
| --- | --- | --- | --- | --- | --- | --- |
| PBMC `.h5`, picked | shared | 8.8 | 2,598 / 2,515 ms | 2,554 / 2,496 ms | 113.7 MiB | 87.8 |
| PBMC `.h5`, served | shared | 7.7 | 2,653 / 2,600 ms | 2,623 / 2,578 ms | 113.7 MiB | 87.4 |
| Suo Zarr, picked | shared | 7.2 | 2,225 / 2,107 ms | 2,160 / 2,105 ms | 138.6 MiB | 1.3 |
| Suo Zarr, served | shared | 6.0 | 4,082 / 4,086 ms | 4,081 / 4,092 ms | 138.6 MiB | 1.3 |
| PBMC `.h5`, picked | handed | 6.3 | 2,636 / 2,727 ms | 2,606 / 2,677 ms | 269.8 MiB | 88.4 |
| Suo Zarr, picked | handed | 5.6 | 2,325 / 2,388 ms | 2,276 / 2,303 ms | 373.9 MiB | 1.3 |

The PBMC's reader time an entry was mostly the comparator sort of rows a 10x
file stores unsorted; on Suo (by genes) the reader thread waits while the decode
workers subset each gene. **After the key sort**, the reader's time an entry on
the PBMC was 15.6 ns (87.9 before) and its part of a traversal 0.38 s (2.18 s):

| `matrix-totals`, runs 2 / 3, ms | 6 workers and 2 decoders, comparator sort (load 7) | 6 and 2, key sort (load 4) | every worker and decoder, key sort (load 5) |
| --- | --- | --- | --- |
| PBMC `.h5`, picked, shared | 2,553 / 2,495 | 739 / 734 | 646 / 630 |
| Suo Zarr, picked, shared | 2,093 / 2,104 | 2,210 / 2,174 | 2,121 / 2,111 |
| Suo Zarr, served, shared | 3,986 / 3,803 | 4,108 / 4,073 | 3,968 / 3,939 |
| PBMC, handed over | 2,681 / 2,672 | 908 / 910 | 859 / 857 |
| Suo, picked, handed over | 2,275 / 2,286 | 2,393 / 2,313 | 2,366 / 2,358 |

**The write-through of the first traversal** (Suo's folder served under a
name that is not loopback, a pass over every gene: 63.6 MB in 5,334 requests;
Chromium, load 10–17): this browser writes kept pieces at 13–17 MB/s (origin
private storage, checksums included). On a fast link the pass took 9.6 s
keeping and 5.6 s not; over 50 Mbit/s and 20 ms, 28.1 s against 28.2 s. Priced
with the writes added, measured / price was 0.95–1.03 kept and 1.15–1.72 not
kept.

**A slow link** (2026-11-16, a prototype of PCA at four Krylov steps on Suo
served under a mapped name through a throttle of 20 ms a response and 50 Mbit/s
shared, Chromium): with kept parts the run took 39.5 s against a price of 25.4
s (1.56); with nothing kept 143.6 s against 114.8 s (1.25); with nothing kept
and the stream resident 51.3 s against 38.6 s (1.33). With kept parts every
traversal after the first fetched nothing and took 0.9 s, the local rate: the
selected genes' chunks are a subset of those the totals traversal kept. The
price held within a factor of 2; most of what it missed was the link's request
turns under load. Every run gave the same bits; the longest frame was 17 ms.

**The decode workers' lookup** (2026-11-18, Node 26.11.1, alone among heavy
jobs, load 7 to 16; `keepSubsetRun` over Suo's real CSC rows, 43,691,461
entries in 43 runs of about 2^20, one thread, median of 5, two rounds):

| Scope | Before: sorted rows walked by gallop | After |
| --- | --- | --- |
| every cell | 30.9 and 31.0 ns an entry (1.35 s a traversal) | rows below: 6.9 and 6.6 ns (0.29–0.30 s) |
| every other cell | 27.9 and 27.5 ns | rank bitmap: 8.8 and 8.5 ns |
| every tenth cell | 15.0 and 15.3 ns | rank bitmap: 3.8 and 3.8 ns |

The every-cell case is what every gene-major pass of a Cellucid-ready file
pays on every traversal: at Suo 1.35 s of decode-worker CPU a traversal for the
lookup alone, about four times the traversal's inflate. A rank bitmap against a
table of each row's position (same loop otherwise, median of 7, load 20 to 23):
every other cell 6.88 against 6.54 ns, every tenth 2.60 against 2.58, every
cell 3.72 against 2.70; the bitmap holds 140,488 bytes a worker at Suo, the
table 2,247,788. A whole gene-major traversal of Suo's X through the reader's
pass (every cell, 22 blocks, 8 decode workers on Node's threads): 3.16 to 3.49
s before, 1.86 to 2.06 s after (one first traversal of 11.68 s at load 14.5,
not seen again, its cause not found and left out of the ratio); the reader
thread's own time a traversal 24 to 33 ms before, 12 to 15 after. In Chromium
(the scale spec, alone, load 6 to 14) gene selection went from 9.0 and 10.9 to
6.8 and 7.2 s shared (10.6 → 7.4 handed), seurat_v3 from 4.5 and 5.7 to 3.5
(5.8 → 3.8), QC metrics from 4.9 and 5.9 to 3.4 (5.4 → 3.9); PCA, held resident
after its first traversal, moved little. What the pass counts of its rows on
the decode workers: one more worker adds exactly the bytes one worker is sent
(before, a pass of every other cell of 300 counted 600 bytes a worker where each
was sent 1,200, and Suo's every cell 2.2 MB counted for 4.5 MB sent).

**The reader's requests under way** (2026-11-19, QC metrics on Suo: a CSC Zarr
folder of 16,384-element chunks, 5,432 to 5,441 requests a traversal, 65 MB;
handed-over buffers, Chromium, runs alone at a load of 2.1 to 7.0, three runs
each; the datasets' host held Suo in memory and answered every request only
after a fixed time; "under way" is time-weighted over the span the step's
requests covered):

| Host | Answer time | QC metrics | Requests under way (mean; most) | Share of the span at five | Price said |
| --- | --- | --- | --- | --- | --- |
| HTTP/1.1 | 0 ms (answer 0.05 ms) | 2.81 to 2.86 s | 0.20 to 0.21; 6 | 0 (the host idle 79 % of the span) | 2.39 to 2.61 s |
| HTTP/1.1 | 10 ms | 14.3 to 14.5 s | 3.94 to 4.01; 6 | 72 to 73 % | 12.3 to 12.4 s |
| HTTP/1.1 | 30 ms | 36.2 to 36.8 s | 4.50 to 4.54; 6 | 84 to 86 % | 28.9 to 30.3 s |
| HTTP/2 | 0 ms (answer 0.3 ms) | 3.12 to 3.14 s | 0.59 to 0.76; 32 to 55 | (not request-bound) | 2.83 to 3.18 s |
| HTTP/2 | 10 ms | 2.91 to 2.97 s | 18.5 to 21.2; 99 | (not request-bound) | 1.61 to 1.76 s |
| HTTP/2 | 30 ms | 2.98 to 3.01 s | 47.9 to 48.3; 99 | (not request-bound) | 2.66 to 2.71 s |

Over HTTP/1.1 the time is the requests times the answer time plus each
connection's turnaround (the browser handing a body to the reader's worker and
the worker asking again, 1.9 to 2.4 ms), over five: 5,441 × (30.7 + 2.3) ms / 5
= 35.9 s against 36.2 to 36.8 s measured. A timeline of a 30 ms run in quarter
seconds holds 4.5 to 4.8 requests under way from the pass's first block to its
last. Over HTTP/2 the pass keeps 48 requests under way at 30 ms and is bound by
the reader's own work, 3.0 s at every answer time. The PBMC's `.h5` (one file,
CSR) is read in a few dozen large ranges: 1.7 to 1.9 s at 0, 10 and 30 ms. An
earlier reading of "about 1.2 requests under way" was the host's busy share on
a host answering in under a millisecond (the step bound by the reader's and the
gang's work, the host idle most of it), not the pass's depth: read as the depth
it predicted 2.3 minutes at a 30 ms answer time. Before the read ahead, at a
median answer of 1.1 to 1.2 ms, QC took 5.6 to 6.0 s; after, 3.1 to 3.5 s, and
the slow runs left (6.1 to 7.1 s, 3 in 27) were a host reading its files from a
disk cache another run had emptied (its median answer 3.2 ms instead of 0.8),
which the scale spec's host holding Suo in memory took away.

**The reader's work an entry**, measured as a pass's reader-thread time over
its entries: by cells 9 to 23 ns (the synthetic file, the PBMC), by genes 0.48
to 0.51 ns after Suo's first traversal in six quiet runs (stated 14 and 0.5).

**The reader's work nobody waits for, beside QC** (2026-11-20; the PBMC, 11,769
cells × 33,538 genes, CSR `.h5`, opened on the deployed origin and the six steps
dispatched one after another, Chromium, each run a fresh browser, alone; price /
run in seconds). Before, QC metrics and QC flags only (load 3.2 to 3.8):

| | QC metrics | QC flags |
| --- | --- | --- |
| index ahead of need (as shipped), 5 runs | 0.84–1.16 / 1.39–1.89 | 0.14–0.35 / 0.05–0.29 |
| no index ahead of need (in a scratch tree), 5 runs | 0.71 / 1.03–1.08 | 0.06–0.07 / 0.05–0.06 |

With the per-request gate and pieces only (15 runs, load 3.9 to 7.5): QC 0.76–0.77
/ 1.07–1.19, flags 0.06–0.13 / 0.07–0.08. With the run's hold, on the final tree
merged with the integration branch (15 runs, load 3.6 to 7.1):

| | QC metrics | QC flags | gene selection | PCA | UMAP | Leiden |
| --- | --- | --- | --- | --- | --- | --- |
| handed (8) | 0.76–0.77 / 0.99–1.04 | 0.04–0.07 / 0.07–0.08 | 1.91–2.02 / 1.99–2.07 | 7.23–7.29 / 8.77–9.20 | 1.67–1.68 / 1.39–1.43 | 0.17 / 0.15 |
| shared (7) | 0.75–0.77 / 0.92–0.98 | 0.03–0.07 / 0.06–0.07 | 1.74–1.86 / 1.90–1.92 | 6.73–6.76 / 8.14–8.44 | 1.19 / 1.17–1.23 | 0.17 / 0.15 |

QC metrics takes what it takes with no index at all, in one mode. QC flags'
first price there is the price's own question, answered at its cause in
{ref}`compute-record-run` (the start of the pool's workers under way, and the
action's own stages).

**QC metrics' first traversal, term by term** (2026-11-20, Chromium, alone, an
instrumented copy of the tree; the reader thread's busy time sampled by a
zero-delay message loop during the pass, gaps over 1 ms counted; one-minute load
1.4 to 5.7):

| | PBMC (CSR `.h5`, by cells, 24.8 M entries, 13 blocks) | Suo (CSC Zarr, by genes, 43.7 M entries, 22 blocks) |
| --- | --- | --- |
| the traversal | 775 to 841 ms | 2,181 to 2,293 ms |
| priced read before (transfer or decode, + entries × 14 or 0.5 ns) | 438 to 457 ms (decode 98 + reader 348) | 1,220 to 1,478 ms (requests 5,334 ÷ 6 × 1.45 ms + 22) |
| the reader thread's busy time | 675 to 766 ms, of which its loop 397 to 420 | 383 to 440 ms, of which its loop 27 to 35 |
| its other work: decoders' messages, placing, widening, posting, yielding | send 24 to 29, answers 24 to 35, place 30 to 32, widen 66 to 68, post 23 to 91, yield 18 to 58 ms | send 78, answers 21, post 45 to 116, yield 48 to 71 ms |
| decoders (5, or 4 at times) | 512 to 603 ms of their own time for 288 to 291 MB | 886 to 919 ms for 350 MB, and 266 to 277 ms cutting genes |
| requests | 30 to 33, 35 MB | 5,334, 66.7 MB, 2.03 to 2.08 ms each on average, 4.9 under way |
| the pool's first start | 27 to 41 ms for 8 | 35 to 48 ms for 8 |

With the intake, the background concurrency and the bundle's start counted:
QC metrics' first price over its run 0.88 to 0.95 on the PBMC (15 fresh browsers,
load 7.8 to 15.6), 0.86 to 0.92 shared and 0.80 to 0.87 handed on Suo (before:
0.72 to 0.78 and 0.61 to 0.70); seurat_v3 on the PBMC after QC metrics and the
deviance 2.33 to 2.40 s for 1.77 to 1.88 s shared, 3.14 s for 2.98 s handed
(before: 5.2 s for 1.8 s, and 5.33 s for 2.95 s), on Suo 1.07 to 1.13. The fit's
own rate (one worker of a full gang, ns a count of the new statement): Suo 98.0
to 99.9 shared, 102.6 to 106.5 handed; the PBMC 42.0 to 42.9 shared, 98.6 to 99.9
handed, stated as their geometric means, 65 and 100. The shares (deviance,
PBMC), stated likewise in the new count: 830 and 1,300.

**A pass's time a request and its intake, measured** (2026-11-20, Chromium,
alone, a fresh browser each, the tree with logging; the stated intake still 1.1
in these runs; the other project's processes held the machine at a load of 4 to
76 throughout):

| | one-minute load | QC metrics' first price / run | traversal | intake, ns a decoded byte | a pass's time a request |
| --- | --- | --- | --- | --- | --- |
| Suo shared (by genes, 5,334 requests) | 7 to 76 | 0.62 to 0.89 (13 runs; 1.24 once the opening's bursts were counted) | 2.40 to 3.38 s | 0.60 to 0.86 | 0.41 to 0.64 ms (load 31 to 76) |
| Suo handed | 10 to 12 | 0.71 to 0.87 (5 runs; 1.05 and 2.12 with the opening's bursts) | 2.36 to 2.53 s | 0.78 to 0.86 | 0.39 to 0.41 ms (load 10 to 11) |
| PBMC shared (by cells, about 30 requests) | 13 to 19 | 0.84 to 0.91 (5 runs) | 0.80 to 0.93 s | 0.56 to 0.77 | none: no stretch of a window of ends |

The pass's time before and after the intake is counted (QC metrics' run, the two
trees in turn under one alone slot): Suo 4.39 and 3.01 s before, 3.15 and 3.33 s
after (load 15 to 20); the PBMC 1.06 and 1.10 s before, 1.02 and 1.05 s after
(load 6 to 9). A counted point costs 52 ns (two `performance.now()` and an
addition, Node, loaded machine); a Suo traversal counts about 27,000 (0.06 % of
it), the PBMC's about 2,400. On the final tree (load 8 to 19), the PBMC's six
steps in 15 fresh browsers: every step within 1.28 to 1.51 of its price; the
scale spec's Suo Prepare passes on both transports (load 9 to 13); the workflow
walk's price tests pass on both datasets (load 7 to 10).

**A first visit and a revisit** (2026-11-21, Chromium, alone; each run a fresh
browser that opens Suo from the datasets host on this machine and runs QC
metrics, then a fresh page of the same browser profile that opens it from the
same host again and runs it again; the host holds Suo in memory and keeps no
version, so both visits fetch the whole pass, 350 MB in 5,334 requests; load 15
to 19):

| | first visit: price / run | revisit: price / run | the pace the first visit kept |
| --- | --- | --- | --- |
| Suo shared | 2,098 to 2,242 ms for 2,731 to 2,779 (0.77, 0.79, 0.82), said estimated | 2,593 to 2,681 ms for 2,729 to 2,834 (0.92, 0.95, 0.96) | 0.355 to 0.371 ms a request |
| Suo handed | 2,285 to 2,392 ms for 2,830 to 2,872 (0.80, 0.81, 0.84), said estimated | 2,746 to 2,761 ms for 2,724 to 2,809 (0.98, 1.01, 1.01) | 0.379 to 0.381 ms a request |

The revisit's price rests on no rate this machine has not measured (it is not
said estimated): its kernels' rates were measured by the first visit's run, and
the host's pace by its pass.

**A price's memory against the count** (2026-12-22, Chromium, 16 CPUs of an EPYC
9745 node alone, the datasets host on the same machine; what the price says over
what the memory model counted, by the steps QC metrics, gene selection in both
flavors, PCA on a selection made first, PCA on one that is there, and gene
selection and PCA of half the cells):

| | entries spread evenly | cut by the counts |
| --- | --- | --- |
| PBMC (by cells), shared memory | −8.2 to +4.3 % | +2.7 to +6.4 % |
| PBMC, handed over | −20.6 to +1.7 % | +3.0 to +8.3 % |
| Lung (He), 71,650 cells, shared memory | −9.9 to +8.0 % | +1.5 to +8.0 % |
| Lung (He), handed over | −13.2 to +8.3 % | +3.0 to +8.3 % |
| mouse pancreas, 3,696 cells, shared memory | −20.9 to +12.0 % | +8.1 to +13.1 % |
| mouse pancreas, handed over | −23.4 to +19.6 % | +4.7 to +19.6 % |

The PBMC's rows are of a file whose row pointers a pass has read. Before that its
price says 33 to 51 % more than the count, as "up to". Its file names no groups, so
it has no half, and its first column leaves out PCA on a selection that is there.

**A request of a browser's own** (2026-12-22, the same node; a worker fetching
80,000 objects of 11 KB, five at once, from a host on the same machine): 2,800 to
3,400 a second in a Chromium nobody inspects, 2,500 to 2,600 with the Network domain
of its DevTools on, as Playwright has it; about 1,780 a second for the reader worker
of a page under Playwright, reading a matrix in chunks of that size. Inspected, the
page's process also keeps about 5 KB for each request
(1.1 to 1.4 GB after 77,000, against 0.8 GB throughout when it is not): a long run's
time and memory in a test are not a person's.

**A host on this machine asked while the page rests** (2026-12-23, Chromium;
Kanemaru by its genes, a fresh profile each run, the price of PCA's first run
as its form opens against the run; six runs of each, turn about):

| Node, and what ran beside the opening | By the opening's own requests | Asked at rest |
| --- | --- | --- |
| EPYC 9745, 16 CPUs: nothing | 7.1 to 7.5 s | 6.8 to 7.3 s |
| the same: 32 programs | 7.9 to 11.3 s | 7.3 to 8.3 s |
| the same: 64 programs | 8.7 to 12.3 s | 6.9 to 7.4 s |
| EPYC 9745, 8 CPUs: nothing | 13.2 to 15.2 s | 13.3 to 15.2 s |
| Xeon Gold 6142, 8 CPUs: nothing | 22.2 to 23.8 s | 22.7 to 24.9 s |

The runs took 7.8 to 8.8 s on 16 CPUs of the EPYC, 11.5 to 13.1 s on 8 and 22.4
to 23.5 s on the Xeon, whatever ran beside the opening. On a busier node an
opening's requests gave 10.5 to 22.9 s for runs of 5.4 to 6.9 s. The three
requests go with the page's first measure of its pace, which took 0.41 to 0.5 s
on the EPYC and 0.7 s on the Xeon with or without them.

**A pass held packed, measured** (2026-12-22, Chromium started as a person's is,
with no inspector on its network; Suo, 560,646 cells and 1,800 genes, 306 million
entries, a request a chunk; 14 workers of an EPYC 9745; QC metrics, gene selection,
then doublets of 25 samples in one page, a new one for each row; both columns of a
row ran one after the other in one job, and no two rows compare unless they name one
node). A far host answers after 15 ms at 400 Mbit/s and names each file's version, so
the browser keeps what it reads.

| Node | Room of the page | Page and host | Doublets reading again (requests) | Holding the pass (requests) |
| --- | --- | --- | --- | --- |
| A | 8.7 GB | handed over, this machine | 778 s (999,884) | 280 s (37,052) |
| A | 8.7 GB | shared memory, this machine | 280 s (148,148) | 232 s (37,052) |
| A | 8.7 GB | handed over, far | 556 s (10) | 305 s (10) |
| B | 17.1 GB | handed over, this machine | 225 s (80,228) | 190 s (6,164) |
| B | 17.1 GB | shared memory, this machine | 186 s (10) | 179 s (10) |
| C | 17.1 GB | handed over, far | 203 s (10) | 190 s (10) |

A second visit to the far host, its parts kept in the browser, computed QC metrics in
15.6 s where the first took 139, and doublets in 310. QC metrics and gene selection,
which read a pass once or hold it resident, took the same with and without. On small
data from a host on this machine doublets took 5.3 s for 7.5 (PBMC, 10,000 cells, shared
memory; 6.8 for 9.0 handed over) and the same to 4% on two others, where 48 gene
selections and 16 PCAs each, with shared memory, took the same to 1%.

### Tried and reverted

| What | Why it went |
| --- | --- |
| A table of each row's position (`Int32Array(nObs)`, −1 outside) as the pass rows' lookup | As fast as the rank bitmap (within 5 % on Suo's rows) at 16 times its memory on every decode worker |
| Reading more chunks at once in the pass | A block already asks for every chunk it touches (about 250 requests a block at Suo, two blocks at once), and the link decides how many of those run |
| A prototype reader that copied a 10x row's entries in stored order | A member's binary search then found the wrong entries: the block form's minor indices must ascend, which is the canonical rule's first step |
| Column sums a member's rows at a time | The same variances but other bits between orientations; grains folded in grain order made every run equal |
| A CSC pass of every cell read in-thread, the subset kernel only for a subset | Two paths for one rule; retaining the pass rows on the decoders makes the one path cost a gallop over rows that are all in scope |
| CSR row pointers of a column window cached in a map of the pass's own | Memory nobody counted; they are read for the call |
| A price of a share from every cell's facts scaled down | A CSR share was priced as every cell; the price takes the cost at the share instead |
| One span for the key sort (2^26), refusing a longer major | Keys pass 2^53 above a minor index of 2^27 and reorder silently; runs of 2^21 are exact |
| A key buffer kept by the module | 5 % faster, held for a worker's life |
| The writes through inside the reader's term | Measured / price 1.83 on a fast link |
| Gating the reader's background work on a computation's requests alone, with 2 ms pieces | Within the factor, but QC flags' first price reached 1.86 times its run, and QC ran about 80 ms longer than with no index: the index took a turn between each of the landing's 20 sequential requests (its stores took 140 ms against 30) |
| A host's time a request from every stretch of the link under load, whoever's requests they are | On Suo the opening's bursts left 0.15, 0.41, 0.53 and 1.06 ms a request in four fresh browsers, against 0.41 to 0.51 for a pass's own; QC metrics' first price came out at 0.89 to 2.12 times its run. Requests a view waits for are timed by what else the reader thread does as their answers come, and are of other kinds (metadata, obs columns) than a pass's chunk reads |
| Dropping a block from what is under way only on its landing, and bounding the price by the slots | The count could then pass the bound when a landing word came after the release; the writer drops on either word instead |
| The last window of a pass's ends alone | Kept at a break, the last 16 ends stood for the whole pass: 0.25 to 0.35 ms on Suo, where the pass took 0.44 to 0.53 a request |

### Known limits and open items

- **A Zarr folder of small chunk files served over HTTP/1.1 is
  request-bound**: its time is its requests times the answer time and the
  connection's turnaround, over five. A host that multiplexes (HTTP/2, HTTP/3;
  GitHub, Hugging Face and most CDNs do) or a store with fewer, larger objects
  (a sharded Zarr v3 store, a `.zarr.zip`, an `.h5ad`) is not. The turnaround of
  2 to 2.4 ms a request on each HTTP/1.1 connection is the browser's and the
  worker's.
- **An `https:` host's protocol is still learnt from bursts where the host
  hides its Resource Timing**: a thread busy enough to handle every completion
  of a burst together, late, can still make an HTTP/1.1 host's burst pass the
  multiplexing test when the link's shortest round trip is also above the
  burst's.
- **The decode pool's rate prices a pass's decoding as every decoder at once**,
  as if each ran on a core of its own; on Suo it never binds.
- **The first pass ever over a host is priced at its round trips.** Nothing can
  measure a pass's time a request before a pass has run, and an opening's reads
  do not: on a host this browser has not read a pass from, QC metrics' first
  price on Suo is 0.77 to 0.84 of its run, and the price says it is estimated.
  Every later pass, in that visit and in later visits to the host, is priced at
  what the last pass measured.
- **A pass too short to measure the pace leaves the host unmeasured.** A pace
  needs a stretch of a window of ends with the background concurrency under way
  (`RECENT_REQUESTS`, 16): the PBMC's pass of about 30 requests measures none, so
  a first pass over another matrix of such a host stays priced at its round
  trips and said estimated; its round trips price it within the factor there
  (QC metrics 0.66 to 0.91 of its run).
- **An origin is one host.** The pace is kept by origin (scheme, host and port):
  a different server answering on the same port of this machine is priced at the
  earlier server's pace until its first pass measures it.
- **The seconds before a row-major file's gene index has counted its genes.** The
  index is built ahead of need after the opening, behind every read the page
  waits for and every computation (`_backgroundTurn`): on the PBMC, 0.4 to 0.7 s
  on an idle page, about 10 s while a computation runs beside it at a load of 19.
  Until then seurat_v3's fit, the residuals' and the deviance's shares are priced
  over every gene, 1.70 to 1.85 times the run on the PBMC, and the price says it
  is estimated.
- **The reader's time not counted to a read.** The thread also handles each
  fetch's answer, schedules the promises between them, collects garbage and
  yields: none of it is counted to a read (`spent`), so a pass's read term is
  under its traversal by it, as is the run by the stages around the pass: QC
  metrics' first price on the PBMC is 0.66 to 0.81 of its run with the stated
  intake of 0.7.
- **A fitted value is made once a distinct x.** The loess fits each distinct log
  mean once, and genes of equal totals share one: the PBMC's 23,036 genes that
  vary have 5,643 distinct means (Suo: 3,489 of 5,102). No price before the run
  knows the ties; the stated count is the bound over the genes that hold an
  entry, and a rate measured on one dataset carries its ties to the next. Within
  the factor on both datasets.
- **Stated work over a guess or a bound elsewhere.** Gene selection's and PCA's sums
  of the Pearson residuals of no count go by the cells' distinct totals, taken for
  4,096 of them, at most one a cell, until the run counts them (`DISTINCT_PRICED`,
  {ref}`compute-record-run`); Leiden and UMAP count a graph's entries at
  their bound (`entriesMost`): over by its ratio, within the factor on both
  datasets (Leiden 1.25 to 1.33 on the PBMC).
- **A computation that reads a gene through the gene index** (no Compute method
  does) waits for the index as a person's read does: the index then goes on for
  it whatever runs. An analysis's reads (differential expression, a dot plot) are
  page reads, not a computation's: work nobody waits for takes 2 ms turns between
  their parts, not none. The kept parts of a remote file whose version is known
  are written as their responses arrive (`kept-parts.js`), the pass's own work;
  on the PBMC served from memory none are written, so this was not measured.
- **A chunk a pass and a page's read share** (one decode for both) keeps the
  priority of the read that started it, as an HDF5 chunk group does. A
  MatrixMarket folder's stream share is parsed as foreground work: it is one
  stream for every caller, a person's genes read among them.
- **The pass rows' lookup is counted once for each decode worker** the pool may
  run, the most it is sent to; a pass whose runs reach fewer workers holds less
  than it counts.
- **A stream the run holds whole has its posted blocks bounded by its whole
  first traversal.** Its slots are that traversal's blocks, so the writer never
  waits for a slot and could post all of them before one lands: the price counts
  them so (Suo's gene selection, shared: priced 0.89 GiB against 0.58 GiB
  counted, within the factor of 2), though landing is prompt and the count never
  comes near it. A writer that also waited for block `b − STREAM_SLOTS` to land
  before posting block `b` would bound every stream at two blocks; it would pace
  a resident stream's first traversal by the landing word's round trip through
  the page, and is not built.
- **The decoded chunks a store keeps** are the memory model's decoded chunks
  (`formats/io/decoded-budget.js`, the `decodedBlocks` share), not the pass's
  part; a chunk being decoded on its way into a range is in neither.
- **An opening cancelled while it reads a CSC matrix's column pointers of a
  store another opening still reads** (a step taken over in place) lets that one
  small read finish; the store's close stops it otherwise.
  `embedding-payload.js` `_transformOf` and `_embedding` answer a read whose
  shared transform was cancelled by reading again for itself rather than
  joining shared work: correct, but it reads the embedding again.
- The moments' variance loses digits for a gene whose values are huge and
  nearly equal, as scanpy's same formula does.
- `blocksOf` and `inMemoryMatrix` hold a matrix in both orientations and its
  selected copy: they are for examples, tests and the in-memory fill.
- A by-cells call that sums very many genes' totals costs every unit a binary
  search of every row of the block.
- A modality's matrix is read whole by genes for a prefix scope (the prefix
  counts are the root X's).
- R objects (`.rds`/`.rda`) are read as the stores they are transcoded to; their
  pass is held by the store layouts' tests, not by an R corpus case of its own.
- Kept data this made again: {ref}`compute-record-store`, Known limits.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The pass's parts | `numerics/pass/` (`blocks.js`, `cuts.js`, `entries.js`, `grain.js`, `kinds.js`, `moments.js`, `sums.js`, `pearson.js`; `pass/README.md`) | `numerics-pass` |
| The reference program | `numerics/programs/matrix-totals.js` | `numerics-programs`, `numerics-pass` |
| The reader's pass | `data/anndata/reader/matrix-pass.js`, `data/anndata/reader/fill-held.js` (`passHeldBytes`, `BlockRead`), `numerics/engine/handoff.js` (`openStreamWriter`), `data/anndata/matrix-access.js` (`rows.passBlock`, `passGenes`, `retainPassRows`), `data/anndata/subset-entries.js` (`rankLookupOf`), `data/anndata/reader/mapping-probe.js` (`matrixValueFacts`), `data/anndata/transcode/matrix-market.js` (`hold`), `formats/zarr/chunks.js` (`decodeChunk`) | `compute-reads-contract` (a pass's rows looked up in every form; the working set read with one and two decode workers; a pass keeps every request the link runs at once under way: a stand-in link of 4, 16 or unlimited connections answering 10 ms late on a virtual clock; every decode task under way during a pass of a Zarr store, a Cell Ranger file and a CSC Zarr store is background work) |
| A pass held between its readings | `data/anndata/reader/held-passes.js`, `numerics/pass/packed.js`, `app/worker-pool/kernel-run.js` (`passesHeld`), `app/compute/chain.js` (`Pass.held`), `app/compute/run.js` (`computeSteps`) | `numerics-pass` (a block unpacked is the block, over random blocks), `compute-reads-contract`, `compute-run-contract`, `mounted-elements-contract` |
| Shared work, reads ahead | `utils/abort.js` (`SharedWork`, `SharedWorks`, `sharedOnce`), `data/anndata/reader.js` (`readAhead`), `prefix-reads.js` (`startPrefixReads`), `data/base-anndata-adapter.js` (`completeMappingCandidates`) | `gene-reads-fetch-once`, `open-cells-resize-orchestration`, `data-mapping-log1p-hvg-contract`, `formats-io-contract` |
| The link's protocol, depth and a pass's pace | `formats/io/link.js` (`watchProtocol`, `backgroundConcurrency`, `passRequestMs`), `data/host-link-memory.js` (`thisMachinePricing`, `rememberHostLink`, `rememberedPassPace`, `blendedMeasure`), `data/anndata/reader/matrix-pass.js` (`passLinkOf`), `app/compute/price.js` (`unknownPassPace`) | `formats-io-contract`, `subsample-share-cost-contract`, `host-link-memory-contract`, `compute-reads-contract`, `compute-run-contract` |
| The reader's intake and its genes with entries | `formats/io/activity.js` (`spent`), `formats/io/decode-pool.js`, `data/anndata/values.js`, `data/sparse-column-index.js` (`entryCount`), `numerics/pass/cuts.js` (`genesWithEntries`), `app/worker-pool/kernel-run.js` (`passIntakeNs`) | `compute-reads-contract`, `compute-run-contract`, `numerics-pass` |
| Work nobody waits for, and a decoder's own time | `data/anndata/reader.js` (`_backgroundTurn`, `_forComputation`, `_holdComputation`), `data/anndata/kept-column-index.js` (`keepRun`), `formats/io/decode-worker.js` (`DecodeTimes`), `formats/io/decode-pool.js` (`noteDecoded`, `decodingRate`) | `compute-reads-contract` (every compute read and `computed…` request is in the worker's `computation` group) |
| The price of a traversal | `data/anndata/subsample-plan.js` (`matrixPassCost`, `passReadMs`), `data/kept/kept-parts.js` (`keptWriteBytesPerMs`) | `subsample-share-cost-contract`, `kept-parts-contract` |
| The pass in a run | `app/compute/chain.js` (`runChain`, `passKey`), `app/compute/run.js` (`openEngine`), `app/compute/price.js` (`passesOf`, `remakeMsOf`, `chainSplit`) | `compute-run-contract` |
