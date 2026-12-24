# Decision record: Compute, gene programs (cNMF)

## At a glance

- **What it is.** Consensus non-negative matrix factorization in the browser: sets of genes that move together, the share of
  each cell's expression that is of each, a score of every gene in each, and how firmly the data holds them. One number
  of programs, or several in one run.
- **Where it lives.** `app/compute/methods/gene-programs.js`, `app/compute/kernels/gene-programs.js`; `numerics/programs/`
  `cell-rows.js`, `nmf.js`, `program-consensus.js`, `program-usages.js`; `numerics/linalg/nnls.js`; the kernels
  `scripts/wasm-numerics/nmf.c`. What a program is, by the gene sets its genes are of: Enrichment, through
  `app/compute/program-reads.js` ([the decision](../37_decisions_analysis.md#analysis-enrichment-of-programs)). Tests: `numerics-nmf`, `numerics-gene-programs`, `numerics-nnls`,
  `compute-validation-gene-programs`; in the browser `compute-gene-programs.spec`, `compute-first-class-clustering.spec`.
- **What binds it.** A factorization has many local least errors, and which one a start reaches depends on the order its
  numbers are swept in and on when it stops. So both are the reference tool's, and what may differ is only what no
  consensus depends on.
- **Numbers now.** On 11,769 PBMCs, a run and one of cNMF whose starts settle alike agree at 0.9999 or more in every program's
  scores and usages, at 8, 10 and 12 programs, and two runs settle alike as often as two of cNMF's do. On 100,000 cells, 10
  programs take 172 to 212 s and 2.8 GB here, 763 s and 45 GB in cNMF on 8 cores alike; on 1,000,000 cells, 42 minutes here.
  The same bytes in Chromium, Firefox and WebKit.
- **Related.** A stream of the matrix: {doc}`07_matrix_pass`. The engine's owned state: {doc}`05_engine_and_worker_gang`.
  A ladder: {doc}`19_clustering_and_scores`.

(compute-record-gene-programs)=
## Gene programs: the factorization, the consensus, the usages

### What it does now

A run is a chain of up to five steps (`kernels/gene-programs.js`).

1. **Each cell's total** over every gene (`matrix-totals`), where the values are normalized and the file stores none.
2. **The selected genes' values laid out cell by cell** (`cell-rows`), each over its gene's standard deviation, not centered: of
   every cell, or of a sample drawn evenly from the samples.
3. **The factorization from every random start** (`nmf`): scikit-learn's coordinate descent, `init='random'`, stopped by
   scikit-learn's rule at cNMF's tolerance. Four starts run side by side, one a lane of a vector, and a lane whose start
   ended takes the next.
4. **The consensus** (`program-consensus`): the programs of all starts at length 1, those unlike their nearest left out, the
   rest in as many clusters as programs were asked (k-means), the median of each. The stability is the silhouette of all.
5. **The usages and the scores** (`program-usages`): the last part of cNMF's `consensus`. The usages of the counts; each gene's
   amount and score from the values normalized to one total; the usages again from those amounts, put to 1 a cell.

A ladder runs each step once for every number, and a number's result is the bytes of a run at that number alone.

### Decisions and why

- **The order of the sweeps is scikit-learn's: the cells' usages, then the programs, one sweep each, both from normal draws.** Other
  orders reach a lower error in fewer rounds and settle on other programs (below). A person who compares with the
  paper's tool must find the same ones.
- **A start stops when its slope is under a ten-thousandth of its first round's**, which is scikit-learn's rule. The rule that was
  here first, less than a ten-thousandth of the error in ten rounds, stops on a plateau: at 8 programs most starts rest on one for
  tens of rounds and then leave it. *The table below is the reason.*
- **The rows are laid out in the scope's order, not the file's.** A random start is drawn by the row, and a factorization follows the
  last bit of every sum over the cells. `prepare()` stores a dataset in an order of its own, and the same cells must give the same
  programs from either file. Where the file's order is its own, a byte a cell (`runOf`) says which run of rows lays it out: every
  run asks it of every cell a block holds. What is summed over the usages is summed in the scope's order too. Only each gene's sums of the last
  step are made in the order the file is read: nothing is iterated on them, so they move a score by no more than a rounding.
- **The rows are factorized by the runs of cells they were laid out by** (`cell-rows.js` `cellRunsOf`). The rows are the most a run
  holds, 7.2 GB for 1,000,000 cells. In a page that hands its buffers over each worker then factorizes the very rows it laid
  out, and they are held once ({doc}`05_engine_and_worker_gang`). Cut apart, they are held twice as they change hands, and
  at a million cells the run is left with one worker.
- **Depth is not corrected before the factorization**, as in cNMF: each gene is divided by its standard deviation and nothing else.
  Corrected first, 9 of 12 programs match cNMF's, at correlations of 0.76 to 0.97. The scores and the written usages are of
  normalized values, so a deep cell has no more usage than a shallow one, and a program that follows depth is said.
- **The counts of proteins are read as stored, and Normalized is refused for them.** Their one normalization is the centered log ratio
  ({doc}`30_surface_proteins`), a logarithm, and programs add up. Put to one total instead, they would have a second normalization that
  no other method has.
- **The usages, and each gene's amounts, are solved exactly** (non-negative least squares by an active set, `nnls.js`). With the
  programs fixed the problem is convex and has one answer, so there is no tolerance to choose, and none to explain.
- **Programs are numbered by the usage that is written, the largest first.** cNMF orders them by the usage before its last step, so the
  order it writes is not quite that of what it writes.
- **The error is a share** of the squares of the values factorized. cNMF's sum cannot be compared between two datasets.
- **Too few starts that agree is a refusal, not a result.** With fewer programs left than asked, a cluster would be empty. The refusal
  says how many agreed. Of a ladder, the run is refused as a whole and names the number: a ladder with a rung missing would
  read as if nobody had asked for it.
- **Learning from every cell is the default.** A sample is one option below it, and the line before Run prices either. It
  is drawn evenly from the samples, so one large sample does not decide the programs.
- **The number of programs has a default (10) and no automatic choice.** Stability falls slowly and error always falls: no rule
  names one number, and one that claimed to would be believed.
- **A program in one sample alone, one that follows the cells' totals, one that few starts found: said, never removed.** Each may be biology.
- **The programs are drawn by a field of the page, which is not of the result.** Where a program is strongest depends on what the
  cells are grouped by, and a person looks at one result by several fields. So the diagnostic declares that it reads one (`reads:
  {grouping: true}`), the pick above the plot chooses it, and nothing of it is in the recipe. An agent's read says which field its
  numbers are of, so the data guard holds it as any other number by a group.
- **A ladder says where its stability falls most, never which number to take.** The fall is a fact of the numbers beside it.
- **The programs are not Harmony-corrected** (cNMF offers a step before its own that is): the correction is of values that may then
  be below 0, which no program is.

### Measurements that justify it

- **The stopping rule**, on the 11,769 PBMCs of 10x (every cell, 2,000 genes of cNMF's choice), 32 starts of scikit-learn's own
  solver, each followed for 600 rounds. *Short of its end*: how many of the 32 a rule stops more than 0.00002 of `‖X‖²` above the
  error that start reaches.

  | Rule | Rounds, median, at 8, 10 and 12 programs | Starts stopped short of their end |
  | --- | --- | --- |
  | the slope under 0.0001 of the first round's (here, and scikit-learn) | 188, 63, 64 | 0, 0, 0 |
  | the slope under 0.0003 | 155, 55, 57 | 0, 0, 0 |
  | the slope under 0.001 | 65, 44, 44 | 17, 3, 0 |
  | ten rounds took less than 0.0001 of `‖X‖²` | 40, 40, 40 | 20, 6, 9 |
  | ten rounds took less than 0.00001 | 50, 50, 50 | 18, 4, 0 |

  With the fourth rule every seed of ours agreed with every other at 8 programs, and none with cNMF (the least like program of a
  pair at 0.90): a systematic difference that looks like a stable answer.
- **Our starts end where scikit-learn's do.** 480 starts of each solver on the same cells and genes, compared by the error they
  reach (their counts at each least, a chi-square test), and then in 24 runs of 20 starts each, by whether two runs find all the
  same programs (every program of one matched to one of the other at a correlation of 0.98 or more):

  | Programs | Same distribution of errors, p | Pairs of runs alike: scikit-learn's, ours with one of its, ours |
  | --- | --- | --- |
  | 8 | 1.00 | 100 %, 100 %, 100 % |
  | 10 | 0.79 | 60 %, 62 %, 62 % |
  | 12 | 0.20 | 45 %, 48 %, 48 % |

  So a run here differs from one of cNMF as two of cNMF's differ from each other. At 10 and 12 programs these cells hold more than one
  consensus, which is what the stability (0.86 and 0.84 against 0.92 at 8) says.
- **The committed proof** (`gene-programs-reference.json`, cNMF 1.7.1 at one seed; ours at a seed whose starts settle where its did):
  at 8, 10 and 12 programs every program's gene scores and usages correlate at 0.9999 or more, and 49 or 50 of its 50 best genes are
  the same. On counts planted with five programs, usages and scores are cNMF's at 0.999999, and the planted shares' at 0.995.
- **What the programs are, against fgsea** 1.40.0: ten programs of the 11,769 PBMCs, every gene ranked by its score, the 50 Hallmark sets. All
  500 enrichment scores are the same, the normalized ones within 0.44 % (median), the p-values within the errors both state. The program whose
  best genes are TOP2A, TYMS and MKI67 has E2F targets and the G2/M checkpoint first.
- **Time and memory**, 10 programs of 2,000 genes from 20 starts, in Chromium on 16 hardware threads (8 cores, 14 workers), on
  shared memory and in a page that hands its buffers over; the numbers of the two are the same:

  | Cells | Every cell: shared, handed over | Learned from 50,000 | Memory the page counts |
  | --- | --- | --- | --- |
  | 100,000 of 31,867 genes | 172 s, 211 s | 98 s, 126 s | 2.8 GB, 5.0 GB |
  | 561,947 (Suo, the sample dataset) | 277 s, 333 s | 82 s, 112 s | 5.0 GB, 5.5 GB |
  | 1,000,000 of 31,867 genes | 2,523 s, 2,881 s | 542 s, 698 s | 8.6 GB, 8.5 GB |

  Handed over, the workers hold what they read of the matrix twice between them, by its cells and by its genes, and the page's
  room (8.7 GB) holds a million cells' rows and starts for five workers in place of fourteen.

  The 100,000 cells in the other engines, and kept by cells, each one run on such a node, every cell (its gene selection
  made before). The result is the same bytes in the three engines and on both transports; kept by cells its last sums are made in
  another order, and differ by roundings:

  | | Shared memory | Handed over | Longest time the page did not draw |
  | --- | --- | --- | --- |
  | Firefox | 250 s | 314 s | 0.03 s |
  | WebKit | 196 s | 303 s | 0.28 s |
  | Chromium, that day | 212 s | not run | 0.05 s |
  | Chromium, the matrix kept by cells | 141 s | 193 s | 0.05 s |

  The same 100,000 cells and genes in cNMF, eight workers of one thread: 52 s to prepare, 668 s to factorize, 43 s for the consensus,
  17 GB in its first process and 28 GB in its workers. cNMF was not run at 1,000,000 cells. A ladder of 6, 8, 10, 12 and 15
  programs on 100,000 cells takes 767 s, and 4,000 genes in place of 2,000 take 401 s. The page draws throughout: the longest frame
  of every run is the one its result lands in, 0.25 s at most.
- **The rates of the price** are of the 100,000 cells above, a matrix kept by genes, on both transports. Kept by cells, its phases'
  rates stand to those as the two do outside the page.
- **How many rounds a start needs** (`ROUNDS_EXPECTED`, 160). Rounds of the 20 starts of 10 programs, four side by side: 570 on the
  PBMCs, 635 to 922 at Suo, 1,121 to 1,395 at 100,000 and 1,000,000 cells, about 1,260 for each number of a ladder, 1,704 with
  4,000 genes; the most is 5,000. Twenty starts of 160 rounds that end as `startsTime` says take 973. It is the largest error of
  a price that has learned its machine: a run's own starts take 0.6 to 1.8 times that, and nothing before the run says which.
- **What the line says against the run**, 10 programs, in Chromium on such a node with 14 workers, each the first of its page:

  | | Says | At most | Takes |
  | --- | --- | --- | --- |
  | 100,000 cells, the 4,000 genes selected in the same run | 4 min 4 s | 18 min 27 s | 4 min 52 s |
  | Suo, shared memory and handed over | 7 min 0 s, 9 min 44 s | 31 min, 43 min | 4 min 59 s, 5 min 58 s |
  | Suo learned from 50,000 cells | 1 min 13 s, 2 min 2 s | 2 min 4 s, 3 min 41 s | 1 min 30 s, 2 min 3 s |
  | 1,000,000 cells, 2,000 genes, shared memory and handed over (its runs were others) | 24 min 54 s, 42 min 12 s | 1 h 26 min, 2 h 20 min | 42 min 3 s, 48 min 1 s |
  | 1,000,000 learned from 50,000 (its runs were others) | 6 min 26 s, 9 min 50 s | 9 min 32 s, 12 min 5 s | 9 min 2 s, 11 min 38 s |

  On shared memory a million cells' rounds take 1.4 times as long an entry as a hundred thousand's, which no rate says.
- **A sample of the cells**, 100,000 cells of Suo, three seeds of each: how many of the programs of a run on every cell another run
  finds (their gene scores at a correlation of 0.9 or more), the mean of nine pairs (six in the first row):

  | The other run | Of 10 programs | Of 20 programs | Stability at 10, at 20 |
  | --- | --- | --- | --- |
  | every cell, another seed | 10 | 19.3 | 0.80 to 0.88, 0.78 to 0.84 |
  | 50,000 cells | 10 | 19.4 | 0.83 to 0.88, 0.81 to 0.83 |
  | 25,000 cells | 10 | 19.0 | 0.81 to 0.86, 0.75 to 0.82 |

  So 50,000 cells lose nothing another seed keeps, and 25,000 begin to.

### What was tried and reverted

- **Correcting for depth before the factorization**: above.
- **Three sweeps of the usages a round**, eight seeds at 12 programs: 38 % of the runs find all of cNMF's programs. **Usages that start at 0**:
  none. **Exact usages with an accelerated step of the programs** (Nesterov): 62 % at 10 programs, none at 12, at the lowest error of
  all. Measured with the stopping rule of ten rounds.
- **Four starts that wait for the slowest of them.** The last of four takes two to three times the rounds of the median, so a lane whose start
  ended takes the next.

### Known limits and open items

- **A sample of the cells can miss a program of very few cells.** Of a population the sample holds a handful of, no start has enough to
  settle on. No measurement here had one so small; the help of **Learn from** says it.
- **A matrix kept by cells is planned at the most entries its rows can hold of the selected genes until something has read every
  gene of it**: the file says how many each row holds, not of which genes. A gene selection, QC metrics or the matrix's own gene
  index, which is built after the opening, counts them, and then it is planned as one kept by genes: 100,000 cells at 2.8 GB on
  shared memory and 5.0 GB handed over, for 2.8 and 4.9 counted, where before it was 4.8 and 7.7. A run that makes its selection
  first is said at the most, and its later steps are planned again once the selection is there.
- **A million cells with the 4,000 genes a run selects by itself need 12 GB of rows**, where the page had 8.7 GB
  to use (Chromium, on the node of the measurements). The price says so, and how many cells would fit;
  2,000 genes selected before, or a sample of the cells, fit. The time it says of such a run is that of one worker.
- The number of programs is the person's choice; nothing here says which is right.
- A batch is described, never corrected.
- Every start is a run from normal draws; scikit-learn's `nndsvd` starts, which are one start, are not offered.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The method, its words | `app/compute/methods/gene-programs.js`, `kernels/gene-programs.js` | `compute-methods-contract`, `compute-kernel-examples`; browser `compute-gene-programs.spec`, `compute-first-class-clustering.spec` |
| The numbers | `numerics/programs/cell-rows.js`, `nmf.js`, `program-consensus.js`, `program-usages.js`, `linalg/nnls.js` | `numerics-nmf`, `numerics-gene-programs`, `numerics-nnls`, `numerics-programs` |
| The programs as Enrichment reads them | `app/compute/program-reads.js`, `app/analysis/enrichment/enrichment-source.js` | `compute-program-reads`, `analysis-enrichment-engine`, `analysis-enrichment-form` |
| The kernels | `scripts/wasm-numerics/nmf.c` | their twin, `tests/helpers/nmf-twin.mjs` |
| The reference | `scripts/generate-gene-programs-reference.py` | `compute-validation-gene-programs` |
