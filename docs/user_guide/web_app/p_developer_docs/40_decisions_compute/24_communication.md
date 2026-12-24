# Decision record: Compute, ligand and receptor inference (LIANA's `mt.rank_aggregate`)

## At a glance

- **What it is.** LIANA's `mt.rank_aggregate` in the browser: every pair of cell types and every known ligand and
  receptor the two express, scored by seven published scores, one of them a permutation test, and joined into two
  ranks. The answer is a table of rows of its own in `uns`, LIANA's data frame column for column.
- **Where it lives.** `app/compute/methods/liana.js`, `app/compute/kernels/liana.js`; `numerics/interaction-scores.js`,
  `rank-aggregate.js`, `numpy-random.js`; `numerics/programs/type-sums.js`, `interaction-rows.js`,
  `interaction-scores.js`, `shuffle-starts.js`, `label-shuffles.js`, `rank-aggregate.js`, `interaction-table.js`;
  `data/library/ligand-receptor.js`. Tests: `numerics-interactions`, `compute-validation-liana`,
  `compute-library-inputs-contract`; browser `compute-communication.spec`, `compute-first-class-clustering.spec`. The page
  that draws it: {ref}`below <compute-record-communication-page>`.
- **What binds it.** The table is LIANA's to the letter, so LIANA's plots read a saved file. The shuffles are numpy's at
  LIANA's seed. How many rows there are is known only after the matrix was read once, so a price says "from", the least
  the run takes, and the run lays its second part out at the rows found and says what is left of it then.
- **Numbers now.** On the 10k PBMCs with LIANA's consensus list, 12,993 rows: scores within 4e-6, ranks within 2e-3, p
  equal in 99.98 % of the rows. 560,646 cells of 68 types take 46 s and a million 86 s, nearly all of it reading.
- **Related.** The table's form: {doc}`08_computed_store`, {doc}`13_results_travel`. A library file as an input:
  {doc}`19_clustering_and_scores` (activity). A pass over some genes: {doc}`07_matrix_pass`. The price of a chain in two
  parts: {doc}`11_run_queue_and_price`.

(compute-record-communication)=
## Ligand and receptor inference: the rows, the scores, the shuffles, the ranks, the table

### What it does now

A run is a chain in two parts (`kernels/liana.js`).

1. **The first part** reads the whole matrix once. `type-sums` adds up each gene of the list in each cell type (sum,
   cells with a value, the sum before the logarithm), each gene's squares, and the whole matrix's sum, which
   SingleCellSignalR's score is held against. `interaction-rows` says which gene each partner stands for in each type (of
   a complex, the part of the lowest mean) and counts the rows: a row is a source, a target and a pair whose every gene
   is seen in enough of its type's cells.
2. **The second part**, laid out at the rows found: the rows and their six scores (`interaction-scores`); where each
   shuffle starts in numpy's one line of random numbers (`shuffle-starts`, in WebAssembly) and how often each row's mean
   is reached in the shuffles (`label-shuffles`, passes over the genes of the list alone); the two joined ranks
   (`rank-aggregate`); and the table in its order and precision (`interaction-table`).

**The list** is an input of kind `library`: LIANA's consensus of the data's organism, CellPhoneDB's, a person's own table
or pairs a call hands over. `place` lays it over the genes of the matrix: a pair with a gene the data lacks is left out,
and of two pairs that are the same genes of the data the first counts. A partner is named by the data's names of its
genes. The method asks for **orthologs** (`orthologs: true`): the genes of a list of the other organism are found by the
library's table of them, whose digest the recipe holds as `orthologsBy`, beside `genesBy`. It **selects** (`selects:
true`): `place` answers the positions of the genes it reads, and a stream of the chain over them alone is planned,
priced and read as a gene list's is.

**It writes** `uns['liana_res']` (`uns.table`) and `uns['liana_res_params']`. `source` and `target` are kept as places
among the field's categories, so a cell type renamed later is renamed in the table; the record names no cell type.

### Decisions and why

- **One table to the letter.** The columns, their names, order and precision are LIANA's (nineteen; eighteen without
  shuffles). What Cellucid adds is in the record beside it. LIANA's plots read `uns_key` and need the text columns as
  text.
- **Rows of one magnitude rank are in the order of source, target and pair.** LIANA sorts by the rank alone and leaves
  ties to pandas.
- **The scores are summed in float64** in one order of the cells, whichever way the file is read; LIANA sums in
  float32. The table is then written in LIANA's precision. The mean z-score and log fold change follow the order of the
  cells in their last bits (about 1e-12), as any sum of floats does; no rank, no p and no order of rows does.
- **A shuffled mean equal to the real one counts as reaching it**, within one part in a million, as LIANA counts it.
  CellPhoneDB's own code asks for more than the real one.
- **In a shuffle a complex is the part that was lowest in the real data**, as in LIANA; CellPhoneDB finds the lowest part
  again each time.
- **Values below 0 are refused.** LIANA reads them; the zero of a z-score says nothing about whether a gene is expressed.
- **Counts are log-normalized** by Automatic, any other matrix is read as stored, as Activity and PCA take theirs.
- **Orthologs before case.** A gene of the other organism that matches only when capital letters are ignored is usually
  right and sometimes another gene. The table decides, and a gene with two orthologs is not found.
- **No row for a pair below the least share.** "Not in the table" says "not expressed enough".
- **A price says the least the run takes, never the most its rows could make** (`second.least` of the kernel). Every pair
  in every two types is 21 to 56 times the rows found. The best bound the page could draw from what it holds, how many
  types a gene can pass the least share in by the count of its stored values, is still 3.5 to 28 times (the table below).
  A price of 44 s and 5 GB for a run of 2.5 s and 290 MB keeps a person from running it. The rows carry little of the
  work, so the least is near the whole: a second less at 128 types. The time left is said again once they are counted.
- **A list goes by the library's title, in one place** (`library.json`): the step's outcome holds the title of each file
  read (`libraries`), and the sentence says that. The method knows only which entries LIANA holds under a name of its own.

### Measurements that justify it

- **Validation**, against LIANA 2.1.2 and its definitions in float64 (`numerics-interactions`,
  `compute-validation-liana`):

  | Data and list | Rows | Scores, relative | Ranks | p equal |
  | --- | --- | --- | --- | --- |
  | 10k PBMCs, LIANA consensus (4,567 of 4,620 pairs in the data) | 12,993 | 3.3e-6 | 1.2e-3 | 99.977 % |
  | Pancreas, LIANA consensus of the mouse (409 of 3,989) | 3,095 | 1.4e-6 | 1.1e-3 | 99.968 % |
  | Pancreas, CellPhoneDB's human pairs by orthologs (103 of 2,506) | 986 | 1.3e-6 | 1.9e-7 | 100 % |

  Where p differs it is by one shuffle, a mean LIANA's float32 puts on the other side of the real one. Against the
  definitions in float64 the scores are within 5e-15. CellPhoneDB makes the same call at 0.05 in 1,933 of 1,940 rows.
- **The page**: LIANA's human consensus, 1,000 shuffles, Chromium on eight cores of an EPYC 9745 (six workers). Each cell gives
  the run with shared memory, then with buffers handed over; the last column is the price said before that run, "from".
  The million cells are the 560,646 and cells of them again, drawn at random.

  | Data | Types | Rows | Time, s | Memory counted, MB | Price said |
  | --- | --- | --- | --- | --- | --- |
  | 10k PBMCs, 11,769 cells (4,587 pairs in the data) | 20 | 87,155 | 2.3, 2.7 | 271, 406 | 2.3 s, 272 MB; 2.5 s, 384 MB |
  | Developing lung, 10,000 cells (864) | 39 | 29,893 | 1.1, 1.3 | 223, 273 | 0.8 s, 229 MB; 1.0 s, 279 MB |
  | the same | 105 | 170,547 | 1.5, 2.0 | 235, 496 | 0.7 s, 240 MB; 0.9 s, 425 MB |
  | Developing lung, 71,650 cells (864) | 42 | 34,020 | 2.2, 2.5 | 268, 360 | 1.8 s, 274 MB; 2.3 s, 365 MB |
  | the same | 128 | 263,921 | 2.8, 3.3 | 291, 676 | 1.9 s, 288 MB; 2.3 s, 570 MB |
  | Developing immune system, 560,646 cells (310) | 16 | 22,662 | 45, 50 | 579, 925 | 40 s, 623 MB; 45 s, 964 MB |
  | the same | 68 | 360,364 | 46, 50 | 620, 1,112 | 42 s, 630 MB; 46 s, 1,006 MB |
  | A million cells of it | 16 | 22,803 | 85, 95 | 880, 1,480 | 88 s, 955 MB; 99 s, 1,544 MB |
  | the same | 68 | 361,762 | 86, 95 | 909, 1,658 | 84 s, 962 MB; 93 s, 1,586 MB |

  The first run of a page takes 1 to 4 s more and is not in the table. On a node whose memory other jobs were using, the
  same runs took up to 2.4 times as long, most of it in counting the shuffles (`label-shuffles`).

  The longest frame is 67 ms in a page's first run and 50 ms in a later one (68 types of the million cells). The lung and
  the immune system are shown with the genes their files hold, so few of the list's pairs are in them.
- **What a bound of the rows would say**: LIANA's human consensus, the rows of each run against two bounds.

  | Data | Types | Rows | Every pair in every two types | By each gene's stored values |
  | --- | --- | --- | --- | --- |
  | 10k PBMCs | 20 | 87,155 | 1,832,000 | 308,045 |
  | Developing lung, 10,000 cells | 104 | 166,972 | 9,323,392 | 3,503,908 |
  | Developing lung, 71,650 cells | 15 | 5,265 | 193,950 | 102,171 |
  | the same | 42 | 34,020 | 1,520,568 | 802,243 |
  | the same | 128 | 263,853 | 14,123,008 | 7,344,925 |

- **Orthologs**: of the library's 21,880 rows the page finds 16,289 pairs that are each other's only one, whichever
  organism the file is of; a count of the same table in pandas gives the same pairs. The tests hold CellPhoneDB's 1,253
  genes to the reference's 1,086.
- **Rates**: from runs' phases at the most rows, ns per count per worker (each program's `rates`).

### Known limits and open items

- **"From" is the least work, at the speed this page last measured.** A run can end before its price where that speed was
  a slow one: after a page's first run on the 10k PBMCs (4.7 s) the next was priced at 5.6 s and took 2.0 s, the one after
  at 2.3 s and took 2.3 s.
- **A page's first price is above the run on large data**, and says "about": the list is not downloaded yet, so every gene
  and pair the library's catalog counts is taken as in the data, and nothing was read yet, so the reading has a stated
  speed. 560,646 cells: 2.4 min and 2.9 GB for 47 s and 577 MB; a million, where 388 of 1,800 genes are the list's:
  5.7 min and 3.6 GB for 87 s and 879 MB. From the second price on both are known.
- LIANA's other options (another score alone, CellChat's and Geometric Mean's scores, a consensus of a chosen few) are not
  offered.
- The table is kept, saved and carried by a session. A table LIANA computed in Python and stored in a file is an entry of
  `uns` like any other: Communication does not draw it.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The method | `app/compute/methods/liana.js`, `kernels/liana.js` | `compute-validation-liana`, `compute-methods-contract`; browser `compute-communication.spec` |
| The numbers | `numerics/interaction-scores.js`, `rank-aggregate.js`, `numpy-random.js`, the programs above | `numerics-interactions`, `numerics-numpy-random`, `numerics-programs` |
| The list and its genes | `data/library/ligand-receptor.js`, `library-genes.js`, `app/compute/library-inputs.js`, `resolve.js` (`libraryFacts`, `listSelection`) | `library-contract`, `compute-library-inputs-contract` |
| The table | `data/kept/computed-format.js`, `app/compute/landing.js` | `computed-copy-contract`; the golden's tests in three repositories; browser `compute-first-class-clustering.spec` |
| The references | `scripts/generate-liana-reference.py` | |

(compute-record-communication-page)=
## The page: Communication draws the table

### What it does now

**One reading of the table.** `app/compute/interactions.js` is what a table says, with no page: its rows by each ranking,
what passes a filter, the counts of every two types. `interaction-reads.js` reads a mounted result into it, by what its
cell types are called now, and is what both the page and an agent's `compute.interactions` read. How a mounted table is
read, once, and kept while it is one of the last two is `table-reads.js`, which copy number's table is read by too.

**The page** (`app/analysis/ui/analysis-types/communication-ui.js`) runs nothing and keeps no result: a session and the
history hold its settings, and the table is Compute's. That is the class of every page that draws a table of Compute's
(`base/computed-result-analysis.js`). It reads when it is opened, when an option names another result,
and when the results change. Its reasons for being out of date are those of the results it draws.

**Two pictures** (`app/analysis/communication/communication-picture.js`), each drawn by a plot the page had: the counts of
every two types are the dot plot's matrix, the strongest interactions the plot of an enrichment, which draws any marks
with an effect (their color) and a strength (their size).

### Decisions and why

- **The page follows; it has no Run.** A second Run would make a second result to keep up to date with the first.
- **Interactions with a specificity rank up to 0.05 are counted**, as LIANA's tutorials filter them. Without a limit a
  matrix counts what is expressed at all, and every type that expresses many genes stands out. The line says how many of
  how many pass; the table and an agent's read take any limit.
- **The matrix takes no choice of types.** A square pressed sets From and To; the matrix still shows every type, so a
  person comes back to it whole.
- **Which interactions are drawn:** the strongest by their best row that passes, and the pairs of types they are strongest
  in. LIANA's plot takes a filter that keeps every row of an interaction that passes in one pair, and ranks by the best
  of those. Given the rows that pass, it chooses the same ones in the same order.
- **An interaction drawn is drawn in every pair shown**, also where it does not pass. An empty place then says one thing
  only: too few of the cells express it.
- **Two results are two rankings.** Each run ranks its own rows, so two are drawn side by side with one color scale and
  said to be no test, on the line, behind it, in the table and to an agent.
- **A p of 0 is drawn as one shuffle's share**: none of the shuffles reached the mean, which is less than one of them and
  not nothing.
- **A complex is colored by the gene that limits it**: the one of its lowest mean, which the table names.

### Measurements that justify it

On Pancreas (3,095 rows, 8 types), against `li.pl.dotplot` of LIANA 2.1.2 for the same rows: the 20 strongest by
magnitude, by specificity, by CellPhoneDB's mean, of every row and of those that pass, and of one receiver, are the same
20 in the same order in each of the five, and every mark both draw has LIANA's color and size to 1e-9. The table becomes
rows, orders and counts in 3 ms.

### Known limits and open items

- A table of LIANA's own in a file is not drawn (above).
- Three results or more are not drawn together.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a table says, and an agent's read | `app/compute/interactions.js`, `interaction-reads.js`, `table-reads.js` | `compute-interactions` |
| The page, its pictures, words and files | `app/analysis/communication/`, `options/communication-options.js`, `ui/analysis-types/communication-ui.js`, `base/computed-result-analysis.js` | `analysis-communication`; browser `analysis-communication.spec` |
