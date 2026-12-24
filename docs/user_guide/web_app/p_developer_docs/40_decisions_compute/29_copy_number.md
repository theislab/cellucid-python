# Decision record: Compute, copy number from expression (infercnvpy's `tl.infercnv`)

## At a glance

- **What it is.** Which cells carry gains and losses of whole chromosome arms, a tumor's among normal ones, from their
  expression along the genome against normal cells a person names: inferCNV's approach in infercnvpy's arithmetic.
- **Where it lives.** `app/compute/methods/copy-number.js`, `app/compute/kernels/copy-number.js`;
  `numerics/genome-windows.js`, `numerics/programs/genome-windows.js`, `numerics/linalg/gram-krylov.js`,
  `numerics/pass/place-rows.js`; `data/library/gene-positions.js`. Tests: `compute-validation-copy-number`,
  `numerics-linalg`, `numerics-programs`, `compute-library-inputs-contract`; browser
  `compute-first-class-clustering.spec`. The page that draws it: {ref}`below <compute-record-copy-number-page>`.
- **What binds it.** The windows of every cell are never kept: they would take many times the matrix. What is kept of them
  is made in one run, so the run holds as many cells' windows as fit and goes through the matrix again for the rest. No byte
  of the answer follows how many that was, how many workers there were, or whether the file is read by genes or by cells.
- **Numbers now.** Two whole datasets against infercnvpy 0.7.0: every score within 7e-9 on 3,000 lung cells and 6e-5 on a
  43,700-cell breast section, and against that section's DNA a correlation of 0.76 and 0.69 for its two clones over 38 chromosome
  arms (0.80 and 0.75 with no quiet band).
- **Related.** The genes' means in the normal types: {doc}`24_communication` (`type-sums`). A pass over the matrix in
  parts: {doc}`07_matrix_pass`. A library file as an input: {doc}`19_clustering_and_scores`.

(compute-record-copy-number)=
## The windows, the band, what is kept, the components

### What it does now

A run is one chain (`kernels/copy-number.js`): each cell's total where the values are normalized by totals of the matrix
(`matrix-totals`), each gene's mean in every normal type (`type-sums`), then `genome-windows`:

1. **The layout.** The genes with a position, by chromosome and start, in windows of `window_size` every `step`, whole ones
   only, the middle genes weighing most; a chromosome of fewer genes is one even window. A gene's change is how far its value
   lies outside the range of its means over the normal types, cut to `lfc_clip`.
2. **The normal cells' band**: their mean over all windows, and the mean of their own standard deviations.
3. **What is kept of a cell** once its median is taken off and what lies within the band made 0: its score (the mean
   magnitude), its mean on each arm, and each group's mean of every window; with them the Gram matrix of the windows.
4. **The components**: each cell on the leading eigenvectors of that matrix, not centred, as infercnvpy's `tl.pca`.

It writes `obs['cnv_score']`, `obsm['cnv_arms']` (a column an arm), `obsm['X_cnv_pca']`, `uns['cnv']` (a row a group and
window) and `uns['cnv_params']`.

### Decisions and why

- **The windows of every cell are not written.** For half a million cells they are several GB, and nothing reads them but a
  heatmap of single cells, which is drawn of groups here. "In scanpy" gives the lines that make them.
- **The library's positions go first, and a file's own `var` columns are not read.** `var` holds no chromosome arm, and
  the arms are what a person reads. A table of one's own may name them.
- **The normal cells have no default.** A wrong guess (the tumor's own tissue among them) erases the signal and says nothing.
- **All genes, not those above a mean** (`min_mean` 0). R's inferCNV advises 0.1 for droplet data: against the DNA of the
  breast section it does worse (tried in infercnvpy with no quiet band: 0.73 and 0.62 on 30 arms, for 0.80 and 0.72 on 38).
- **No hidden Markov model and no call.** A yes or no would be read as a diagnosis.
- **The score is a cell's own.** infercnvpy's `tl.cnv_score` is the mean of it over a cluster, which any view by a group gives.
- **Genes of one start keep the matrix's order.** pandas leaves it open, so infercnvpy's windows over such genes differ
  between machines; the reference data give every gene a start of its own.
- **Sums over cells are exact.** Their terms are put on a grid on which they add up without rounding, so neither the parts nor
  the order of the cells shows in a bit (`sumGrid`, `productGrid`). The products' grid is 1/8192 for a million cells: under
  the noise of one cell by far.
- **The components are eigenvectors of the windows' Gram matrix**, not a Krylov iteration over the cells: the windows are few
  (one or three thousand) and their matrix is made while the cells pass, so the matrix is read once more, not once an iteration.
- **Rows of the Gram matrix are added four cells at a time** where most of a cell's windows are not 0 (every one, with no
  quiet band): reading and writing a number of the matrix once for four products is the greater part of the work saved.
- **By cells, a unit has a run of its block's cells, and a batch takes the next 64 of each run.** A block is laid out about
  2,048 cells at a time. Handed over, a member is given its share of a block once, for every batch of it, so what a unit
  reads follows from the block alone (`engine/share.js`). A run in one thread with the write guard refuses a program that
  reads by the batch, and the program's last example has a block of more cells than a batch.
- **`obsm.space`, not `obsm.latent`.** The components of the copy number are no representation of the cells' state: they are
  never the dataset's latent space by themselves, nor guessed as one by their name.

### Measurements that justify it

Two public datasets with a known answer, whole, in the page and in infercnvpy 0.7.0 (2026-12-23):

| | Lung tumors, 3,000 cells × 55,556 genes, 3,062 windows | Breast section, 43,700 × 18,028, 1,521 windows |
| --- | --- | --- |
| Scores, the largest difference | 7.3e-9 | 5.9e-5 |
| Arms | 6.8e-8 | 0.0045 (a window on the band's edge) |
| Groups' means | 6.7e-8 | 2e-5 |
| Components, \|r\| of each of the 30 | 1 | 1 |

- **Against DNA.** The section's two clones were sequenced. The mean of a clone's epithelial cells on each arm against the log2
  ratio of its DNA, over 38 arms: 0.756 (clone A) and 0.692 (clone C) at the defaults, 0.801 and 0.750 with no quiet band.
  The band makes most of a cell's windows 0, which is what the pictures and the score are for, and costs the weak arms.
- **Clusters against the sequenced clones.** Cluster by copy number on the whole section (22 s) makes 15 clusters; four hold 89% of
  the epithelial cells. One of them is clone C's alone (494 of its 502 cells in sequenced regions), the largest holds both
  clones. scanpy's Neighbors and Leiden on the same components do the same, and on the epithelial cells alone no better. The
  normal cells part by single arms, which is noise: the guide says how to tell them from a clone.
- **Time**, Chromium on eight cores of an EPYC 9745 (six workers), from Run to the result in the page; the section's cells
  repeated make 100,000 and 1,000,000:

| Cells | Shared memory: defaults, no band | Handed over: defaults, no band | infercnvpy, 8 processes: `infercnv`, `pca`, with reading and normalizing | Its memory |
| --- | --- | --- | --- | --- |
| 3,000 (lung) | 6.3 s, 7.5 s | | 5.5 s, 0.7 s | 1.5 GiB |
| 43,700 | 9.7 s, 13.9 s | 11.1 s, 17.9 s | 7.6 s, 1.4 s, 13.4 s | 1.2 GiB |
| 100,000 | 15.6 s, 28.5 s | 19.1 s, 33.8 s | 5.2 s, 2.6 s, 12.3 s | 2.0 GiB |
| 1,000,000 | 342 s, 410 s | 394 s, 512 s | 15.3 s, 20.8 s, 57 s | 25.4 GiB |

  A run may take 2.0 GB at 100,000 cells and 6.9 GB at 1,000,000, where the matrix is read up to four times: reading it is most of the
  time there. No cell's windows are written; infercnvpy's are the greater part of its memory.

### Known limits and open items

- A window on the very edge of the quiet band falls on one side here and on the other in infercnvpy, whose sums are in
  float32 in another order: 43,700 cells by 1,521 windows hold some, and an arm of such a cell differs by up to 0.0045.
- Mouse chromosomes have one arm. Another organism needs a table of positions of one's own.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The method | `app/compute/methods/copy-number.js`, `kernels/copy-number.js` | `compute-validation-copy-number`, `compute-methods-contract` |
| The numbers | `numerics/genome-windows.js`, `programs/genome-windows.js`, `linalg/gram-krylov.js` | `numerics-programs`, `numerics-linalg`, `compute-validation-copy-number` |
| The positions | `data/library/gene-positions.js`, `own-gene-positions.js`, `app/compute/library-inputs.js` | `library-contract`, `compute-library-inputs-contract` |
| The reference | `scripts/generate-copy-number-reference.py`, `scripts/copynumber-reference.lock` | |

(compute-record-copy-number-page)=
## The page: the Genome heatmap draws the table

### What it does now

**One reading of the table.** `app/compute/genome-table.js` is what `uns['cnv']` says, with no page: its groups, chromosomes
and arms, and each group's mean on an arm. `copy-number-reads.js` reads a mounted result into it (`table-reads.js`), by what
its groups are called now, with the normal cells it was read against.

**The page** (`app/analysis/ui/analysis-types/genome-heatmap-ui.js`) follows the results as Communication does, by the class
both extend ({ref}`compute-record-communication-page`), and runs nothing.

**The picture** (`app/analysis/copy-number/genome-picture.js`, drawn by `plots/types/genome-heatmap.js`) is one Plotly
heatmap over two linear axes, its rows of unequal height: a band a group, with an empty row above it that parts two bands,
or holds the group's name in a narrow panel.

### Decisions and why

- **Groups, not cells.** The windows of every cell are not kept (above), and a clone is read from a group's row.
- **Another field's groups are drawn by arm, from what every cell keeps** (`arms-by-field.js`). The mean over a group's cells of
  their means on an arm is what a run by that field would say of the arm, so clusters are looked at without a second run.
- **Clustering by copy number is one press and three ordinary steps** (`app/compute/follow-ups.js`): Neighbors, Leiden and UMAP
  on the result's components, at their defaults, one group of the history. Any of them there already is used, so a person's
  own neighbors stand. It is offered under the plot, where the groups raise the question, and in the result's Use menu; the
  run's own notification has one button, which shows the result.
- **The normal cells stand last, under a caption**, where the rows are of the field they were named by. What they show is the
  color that means nothing, and it is read by comparison.
- **The colors reach what 99% of the squares lie within**, the same for a gain and a loss, so one window of a few hundred does
  not pale the rest. What lies beyond has the darkest color and the color bar says so (≤, ≥).
- **Windows that share a pixel are averaged, within an arm.** Drawn one by one a browser would show one of them, whichever
  it paints last; a mean says all of them, and never mixes two arms.
- **A square pressed colors by the arm**, not by the window: a window of one cell is not kept, and is noise where it is.
- **Dotted lines part the arms only where they are twelve pixels wide on average.** At the panel's width a line an arm would
  hide the colors.

### Known limits and open items

- Window by window only the field of the run is drawn. Another field window by window is another run.
- No single cells are drawn, and no tree of the groups.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a table says | `app/compute/genome-table.js`, `copy-number-reads.js`, `table-reads.js` | `analysis-genome-heatmap` |
| The page, its picture, words and files | `app/analysis/copy-number/`, `options/genome-heatmap-options.js`, `plots/types/genome-heatmap.js`, `ui/analysis-types/genome-heatmap-ui.js` | `analysis-genome-heatmap`; browser `analysis-genome-heatmap.spec` |
| Cluster by copy number | `app/compute/follow-ups.js`, `ui/follow-up.js` | `compute-follow-ups`; browser `analysis-genome-heatmap.spec` |
