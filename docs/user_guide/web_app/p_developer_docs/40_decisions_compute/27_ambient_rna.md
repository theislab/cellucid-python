# Decision record: Compute, ambient RNA (decontX's `decontX`)

## At a glance

- **What it is.** DecontX in the browser: the share of each cell's molecules that is ambient RNA, each sample on its own,
  what a gene's counts are corrected by in each cluster, the genes each sample's ambient RNA is made of, and the counts without it.
- **Where it lives.** `app/compute/methods/decontx.js`, `app/compute/kernels/decontx.js`;
  `numerics/programs/decontx-counts.js`, `decontx.js`; its plots in `app/compute/diagnostics.js` (`by-group`,
  `ambient-genes`). The raw droplets: `data/anndata/droplets.js` (what a matrix of them is, and its two reads),
  `data/anndata/transcode/matrix-market-droplets.js` (one stored as text), `data/raw-droplets-files.js` (which files of a folder
  are a capture's), `data/library/droplets.js` and `own-droplets.js` (what is kept of them), `data/anndata/droplet-choice.js` (raw
  droplets opened by themselves), `data/barcodes.js`, `app/analysis/shared/beside-file.js` (those beside the matrix opened). The counts without it: `numerics/corrected-counts.js`, `data/anndata/reader/corrected.js`,
  `data/anndata/views/corrected-matrix.js`, `data/anndata/corrected-layers.js`. Tests: `droplet-choice-contract`, `corrected-matrix-contract`, `compute-validation-decontx`, `compute-library-inputs-contract`, the examples of both programs and of the
  kernel; browser `compute-quality.spec`, `compute-first-class-quality.spec`.
- **What binds it.** A sample is judged by itself, and needs two clusters with counts to be told from. A corrected count is
  made from what is stored, never stored twice: `count / (1 + ratio · c / (1 − c))`. It is read only where a person or an agent
  names it, and is never corrected again.
- **Numbers now.** Against the mean of ten of decontX's seeds, on a quarter of the PBMC 10k (2,642 cells, 20 clusters): r 0.99979 from the
  clusters, 0.99986 from the droplets, where a seed's own answer is at 0.99965 to 0.99996. All of its 10,565 kept cells in 7.5 s
  on one core and 1.8 s on eight, decontX in 64 to 70 s; Suo in 39 s in the page.
- **Related.** Samples told by a field's codes before a run: {doc}`23_integration`. The matrix read as a stream:
  {doc}`07_matrix_pass`. A second part laid out by the first: {doc}`11_run_queue_and_price`.

(compute-record-ambient)=
## Ambient RNA: the counts by pair, the rounds, what is kept

### What it does now

A run is a chain of two programs (`kernels/decontx.js`).

1. **The counts by pair** (`decontx-counts`). Every cell belongs to a *pair*, a sample and a cluster of it (`pairsOf`, from the
   two fields' codes on the page). One traversal gives each cell's total, the cells with a count in each pair, and for
   each gene in how many cells of each pair it is. From those come the *units* of genes, up to 64, cut so that each holds as many entries and
   genes as the others.
2. **The rounds** (`decontx`). The second traversal keeps the counts in the workers, in the order gene, pair, cell: a run of
   counts of one gene and one pair is corrected by one ratio, so the inner loop reads nothing else. A round is one pass over
   what is kept (*expect*: each count's own part), the fold of the units' sums over the cells, the profiles, and a fit of
   the sample's prior; it reads no file. A sample is through when no cell's share of its own moves by *Stop at*.

**What it is laid out by.** The second program's sizes follow from the first's counts, so the chain is in two parts. Samples
are independent, so they are taken in *turns*, as many samples a turn as half the memory left holds (`soupTurns`); each turn
is one traversal of the matrix. The numbers do not depend on the turns.

**It writes** the contamination and the pair of each cell under decontX's names; `decontX_ratio`, a column a pair: η / φ, the
ambient profile over the cluster's own; `decontX_ambient`, a column a sample: the genes' shares of its ambient molecules; and
a record with a list a number, one item a sample; and the layer `decontXcounts`, which says what it is made of
({ref}`compute-record-ambient-corrected`).

**The raw droplets.** A run reads what is kept of them (`data/library/droplets.js`), never the raw file: for each capture the
sum by gene of its droplets of 1 to 100 molecules, and a 64-bit code of the barcode of each droplet with more, a line of JSON and then the arrays' bytes. Where surface proteins were
counted, what DSB reads of them is beside it ({doc}`30_surface_proteins`), so one reading serves both. The kernel's
sizing (`soupOf`) gives each sample the capture that has nine in ten of its cells' barcodes or more; the sample's soup is then
that sum, the same for all of its clusters and in every round (the program's `background`).

### Decisions and why

- **No seed.** decontX draws each cell's first share from Beta(10, 10) by a seed. Every cell starts at 0.5 here, the mean of
  that draw, and a run has one result. Both stop when no share moves by 0.001 a round, which is before the start is
  forgotten: decontX's answers for two seeds differ (below), so the reference is the mean of ten of its seeds, and this
  answer lies as near that mean as a seed's own.
- **Where the rounds stop is part of the answer**, so *Stop at* keeps decontX's 0.001. Run on until nothing moves by a
  millionth, the shares go on falling for thousands of rounds, in decontX as here.
- **Every sum is made in one order.** A pair's cells are seated by scope row, and where the matrix holds them in another order
  each gene's counts are put in theirs once, after they are read (`arrange`): the result does not depend on how the cells are
  stored. The last bits matter here. A gene's own share of a cluster can fall to a ten-billionth in the first rounds, while
  half of every cell is still called ambient, and grow back to a real one in the later ones.
- **The prior is at its most likely values in every round.** decontX fits it with MCMCprecision's `fit_dirichlet`, which stops
  at a step under 0.1; here Newton's method runs to the end (`special.js` `logmdigamma`, `trigamma`). A share of 0 counts
  as a hundredth of the smallest share above 0, as that function's documentation says.
- **What is stored is the contamination and the ratio, not the share θ.** decontX corrects by θ, the share after the
  prior; the contamination is the share before it. Built from the contamination, the corrected counts of every gene of the PBMC
  correlate with decontX's at 0.99997 or more, and the total taken out is 10.015 % of the molecules against 10.013 %. One column says it all, and it is the one decontX
  writes. *Weighed against:* writing θ too (a second column nobody reads), or the corrected matrix's values (as large as the counts).
- **The ambient profile that is stored is of the molecules taken out**, over all clusters of a sample, not η, which is another
  profile for each cluster. It answers what a person asks: which genes is my soup made of.
- **A sample of one cluster is left out and named; the run goes on.** decontX stops. A dataset of 40 samples with one small one
  would have no result at all. Where no sample can be judged the run is refused, before anything is read
  where the fields' codes already say so.
- **The clusters are found by name, and with none the run is refused** (*run Leiden first*), not made first: what a clustering
  is made of (its latent space, its resolution) decides the answer, and a person should see it.
- **The raw droplets are a file of the library, of a person's own.** So a step names them by digest, a session carries them,
  the store keeps and removes them, and a run made again reads the same sums. *Weighed against:* opening the raw file as a
  dataset, or another input kind: 6.8 million rows for one sum a gene.
- **Where the folder opened holds them, they are read without being asked for** (`automatic: 'beside'`), once, when a form or a run
  first needs them. The step then names what was read, or `false` where there was nothing: an Automatic that meant "whatever
  lies there" would make another result in another folder.
- **A sample finds its capture by barcodes, not by names.** A 10x barcode is 16 letters drawn from 737,000 or more, so
  another capture has a few of a sample's by chance and its own has all but the cells of 100 molecules or fewer; nothing has
  to be typed. The code is of the letters alone, so a sample's name before it and `-1` or a batch after it do not matter. A
  sample no capture is of is judged from the clusters and this is said; one capture and one sample without barcodes are taken
  as each other's, and that is said too; several with none refuse the run.
- **A sample whose cells are of several of the captures refuses the run** (a donor run on two lanes, or *One sample* for
  two): it has a soup a capture, and judging it by one of them would be wrong for the rest without a word.
- **1 to 100 molecules is an empty droplet**, for every file: Cell Ranger's own and EmptyDrops' lower bound. A droplet with more may be a cell
  Cell Ranger passed over, so it is left out of the soup, where decontX takes every droplet that is no cell. A cell of 100
  molecules or fewer is in the sum with the rest: one of a million droplets.
- **The genes are matched by identifier, else by name, with no table of names**: the two files are of one run, of one
  annotation.
- **`decontX_clusters` is never taken as a clustering by a later method** (`field-roles.js`): its categories are a sample's
  cluster each.

(compute-record-ambient-opening)=
### Raw droplets, whatever holds them

**What it does now.** A capture's matrix of every droplet is a `DropletMatrix`: its size, its names, its genes and one pass over
its entries. A stored matrix is one by cell (CSR), by gene (CSC) or dense (`storedDroplets`: Cell Ranger's `.h5`, `.h5ad`, AnnData
Zarr, `.loom`; a file of an older AnnData layout as the current one, `currentLayoutView`); three text files are another (`matrixMarketDroplets`), read as bytes with nothing converted. Two things are asked of it:
which droplets to open (`openedDroplets`, where a person can be asked), and the soup of its empty ones (`readDroplets`).

**What tells one is its values.** In this order, the cheapest first, so that a matrix of cells is hardly read:

1. No slide (a Space Ranger file or folder, names of its bins), and no embedding: rows that lie somewhere were chosen already.
2. Its first names hold 10x barcodes.
3. It holds few values a row: by the row pointers more than half hold 100 or fewer; with none, 300 or fewer on average.
4. Its totals, one pass over the entries (`holdsEveryDroplet`): more than half of the rows hold 10 molecules or fewer, and so
   does a quarter or more of those that hold any.

The droplets chosen become the store: rows of the stored matrix (`storeOfRows`), or the entries of those cells alone converted
(`transcode/matrix-market.js`). Everything after it, a computation's pass, a share of the cells, the gene index, a copy, reads that
store as any other. Of a matrix stored by gene those rows' entries lie among every other row's: each entry's row is read once to
know which they are, and a read keeps them (`views/by-gene-rows.js`).

**To be read for its soup** a matrix needs less (`holdsEmptyDroplets`): 30 % of its rows at 100 molecules or fewer and 5 % at 10 or
fewer. A person chose it there, and a kit most of whose barcodes caught something passes too.

- **10 molecules, not 100, and of those that hold any.** Cells nearly reach 100: over half of a published filtered matrix of
  nuclei hold as few, and none 10. Rows of zeros alone say nothing: a layer kept for some of the cells is zero in the rest.
  *Weighed against:* the file's name, which a person changes; a knee
  in the ranked totals, which a filtered file has too.
- **Text is read whole before the question.** It has no index, and its entries are ordered by cell only by custom. One pass gives
  every droplet's molecules, a second converts the chosen cells: together a small part of converting every droplet.
  *Weighed against:* a question after the first part of the file, whose numbers would be a guess.
- **A list of cells that is a table is not asked about**: it came from an analysis, whose cells were chosen.

- **The dataset is the droplets chosen, not a share of all of them.** A share of a dataset's cells stands for the whole: its
  counts are said *of* the whole, and it can be raised. 12,218 of 6.8 million droplets stand for nothing: the others are no
  cells. *Weighed against:* the subsample's own path, which would have said "12,218 of 6,794,880 cells" everywhere.
- **500 molecules, as a number to change.** It is the lower end of what is kept in practice, and close to Cell Ranger's own
  choice on the PBMC 10k v3 (12,218 droplets against its 11,769). *Weighed against:* EmptyDrops, which tests each droplet's
  genes against the empty ones': Cell Ranger has run it already, and its answer is the filtered file, which the question names.
- **Asked at each opening, and once in it.** The number belongs to what is open (`_source.droplets`): other cells, a reader
  started anew and a reload of the page's reader read the same droplets. An opening with no one to ask (a listing, a reference)
  takes every droplet.
- **What is kept of some droplets is not the file's**: a row of theirs is another droplet's under another number, so the
  identity what is kept is filed under names the number (`dropletsOf`).
- **Ambient RNA reads the file that is open** (`rawDroplets`): the empty droplets left out here are what it needs.

(compute-record-ambient-corrected)=
### The counts without it: a layer that holds no value

**What it does now.** The result's element `layers.corrected` is `{of: {slot, key}, share, groups, ratio}`: the matrix of counts it
is made of, and the keys of the result's own contamination, clusters and ratios. The reader answers every read of
`layers/decontXcounts` (a gene, its entries, some genes in some cells, whole cells, a pass in blocks) with a read of the matrix
it is made of, under the corrected name, and corrects the values in place (`reader/corrected.js`). It shares that
matrix's gene index, row pointers, gene sample and price. A row's odds and cluster are read once for the open cells and once for
the stored rows, 12 bytes a row, held with the mounted elements; a gene's ratios are read with the genes.

- **Worked out, not stored.** Corrected values are as large as the counts (9 GB for a million cells of every gene), and
  what they are made of is a few megabytes, so the layer is there as soon as the run ends and leaves with its result. *Weighed
  against:* writing the matrix to the computed store, which the browser's quota would refuse at the sizes that matter.
- **One spelling of the arithmetic**: float64, rounded to float32 once. The browser, Python and R write the same bits, and the
  round trip compares them.
- **No count becomes 0**, so a corrected matrix has the entries of its counts and one gene index serves both. A share of 1 is
  read as the largest float32 below 1. *Weighed against:* dropping the entries of a cell that is all ambient, which would
  give the two matrices two indexes for a handful of cells.
- **What nothing is known of stays as it is**: a cell with no estimate or outside the run's cells, a gene with no ratio in
  the cell's cluster. NaN would take those cells out of every gene.
- **Never by itself.** Automatic reads the counts as measured; a landing maps nothing and its menu offers *Use as expression
  matrix*. Removing soup can remove low expression that is real, so a person chooses it and can compare.
- **Counts that need not be whole.** The probe says `corrected` where it says `counts`; every method of counts takes them, and a block of a
  pass keeps its values as float32 (`fractional`, `numerics/pass/cuts.js`), where whole counts are packed. A file's own corrected layer is told by the
  name its tool gives it (`corrected-layers.js`).
- **Never twice.** DecontX refuses a corrected matrix, and its row says when the file holds one already.
- **Not for `raw.X`**: a layer has the genes of `var`. The run on it writes everything else, and its notes say why there is no layer.
- **Each cell's total of it is written with it** (`decontXcounts_total`, `cellTotals: 'corrected'`), one pass more over the counts
  the program holds. Every reader of normalized values divides by a cell's total, and a layer of its own has none in
  the file, so the first of them would read the whole layer for it, gene by gene, and a computation twice. It is the one
  computed total that is divided by: it says nothing of any other matrix, and only where every cell of the file has one.
  *Weighed against:* the counts' own totals less the contamination, which are the layer's to a part in a thousand and not to the bit.
- **Made again it is another matrix under the same name.** It names its parts and holds no value, so its digest says theirs, and
  they are written before it. The mounted view then says which matrices left or are other ones (`computedMatricesChanged`,
  `matrix:changed`): the cells' totals and the genes kept under the name go, and the genes shown are read again. An analysis and a
  step that read it name it among the arrays they read, so a result of the earlier one is out of date. A mapping whose matrix
  leaves goes to the counts it was made of. *Weighed against:* a digest of the names alone, by which nothing on the page could tell
  the two apart: normalized values of the second divided by the totals of the first.
- **A copy and both packages write the values.** The copy streams them, matrix entry by matrix entry; Python and R make them from the
  object's own counts, and only where those are whole numbers: an object normalized since holds none, and the row says so.

### Measurements that justify it

**Against decontX 1.8.0**, whose answer depends on its seed. `reference.json` is the mean of ten seeds (12345, its default, and
1 to 9) on every fourth kept cell of the PBMC 10k v3 in its Louvain clusters, with each seed's distance to that mean:

| | r with the mean | Farthest cell | Median contamination |
| --- | --- | --- | --- |
| Clusters: here | 0.99979 | 0.016 | 0.0255 |
| Clusters: ten seeds | 0.99965 to 0.99993 | 0.018 to 0.034 | 0.0230 to 0.0253 (their mean 0.0242) |
| Droplets: here | 0.99986 | 0.018 | 0.0290 |
| Droplets: ten seeds | 0.99965 to 0.99996 | 0.007 to 0.023 | 0.0279 to 0.0307 (their mean 0.0295) |

On all 10,565 kept cells, against the default seed: r 0.99992 from the clusters (seed 1 against it: 0.99965) and 0.99987 from
the droplets (0.99989); cells over 10 %, 1,898 of decontX's 1,944 and 1,889 of 1,949.

**Where the rounds stop.** At a stop a thousand times tighter both go on for 2,000 to 3,000 rounds and the median of the quarter
falls to 0.0128 here and 0.0124 in decontX (r 0.9997 with each other, 0.96 with their answers at the usual stop). A
contamination is an estimate at a stated stop, and is compared between samples and clusters, not read to its last digit.

**The raw file.** That of the PBMC 10k v3 (`raw_feature_bc_matrix.h5`, 176 MB, 6,794,880 droplets, 33,538 genes): 1,088,029
droplets of 1 to 100 molecules with 7,182,148 molecules, the same sum for every gene as R's of the same matrix; read in 9 to 12 s in
one thread with 0.6 GB resident, and 1 MB is kept.

**Time and memory**, the same 23,767,970 counts on one node (EPYC 9745):

| | Time | Peak memory |
| --- | --- | --- |
| decontX, one core (it uses one a sample) | 64 to 70 s | 2.9 GB (3.8 GB with the droplets) |
| Here, one core | 7.5 s | 1.2 GB, Node and the file's reader with it |
| Here, eight workers | 1.8 s | 1.6 GB |

In the page, Chromium on 14 workers of the same node, every cell of the dataset, the page drawing at 60 frames a second
throughout (longest frame 33 ms):

| | Counts | Workers share memory | They hand it over | Most memory counted |
| --- | --- | --- | --- | --- |
| Suo, 560,646 cells, 25 samples, 1,800 genes | 306 million | 39 to 42 s | 52 to 55 s | 4.5 GB; 5.4 GB |
| Suo and its first cells again: 1,000,000 cells, 50 samples | 546 million | 77 s | | 5.7 GB |
| 100,000 cells of 10 samples, every one of 33,538 genes | 225 million | 33 s | | 3.2 GB |
| 1,000,000 cells of 95 samples, every one of 33,538 genes | 2,250 million | 22 min 30 s | | all the page may use, 7.4 GB |

By genes, a block's counts are kept by the one or two workers that own its genes, so `keepGenes` goes at one worker's pace:
3.5 of the 39 s at Suo.

### Tried and reverted

- **Exact sums by rounding each count's own part** to a fixed fraction of a molecule, so any order adds up alike: a share that
  falls below the fraction is lost for good and cannot grow back, and the median contamination of a quarter of the PBMC 10k
  went from 0.0255 to 0.0374 (decontX: 0.0230 to 0.0253, by its seed).
- **The counts kept by gene and cell**, the ratio looked up by each cell's pair: 6.8 ns an entry a round in one thread. In the
  order gene, pair, cell it is 3.8 ns.
- **Two counts an iteration of the inner loop**: 10 % faster in a benchmark of the loop alone, not worth its lines.

### Limits and open items

- **Droplets whose names hold no 10x barcode** (a combinatorial kit's) open whole; nor is a set in the cloud whose text is undone by its
  host, or one read as another format's layer, asked about.
- **A barcoded matrix of cells that measured only a few features** (guides) and says neither their type nor an embedding could be asked about.
- **Fine clusters.** Two clusters of one cell type are each other's soup when there are no droplets to tell by. The form's (i) and the
  guide say so.

### Where the code and tests live

- `tests/compute-validation-decontx.test.mjs`: planted soup, samples alone, the refusals, and decontX's numbers.
- `scripts/generate-decontx-reference.R`: decontX 1.8.0 (MIT) in the environment `ambient-ref`.
