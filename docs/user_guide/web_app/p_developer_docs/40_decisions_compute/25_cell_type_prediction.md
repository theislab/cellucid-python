# Decision record: Compute, cell type prediction (CellTypist's `annotate`)

## At a glance

- **What it is.** CellTypist's `annotate` in the browser: each cell's type by a linear model trained on annotated cells,
  one label for each cluster by the vote of its cells, how sure the model is, the type that came next, and the genes
  behind a cluster's label. The models are files of `cellucid-library` or a person's own.
- **Where it lives.** `app/compute/methods/celltypist.js`, `app/compute/kernels/celltypist.js`;
  `numerics/programs/linear-model.js`, `cluster-vote.js`, `logged-totals.js`, `label-sets.js`, `vote-reasons.js`;
  `data/library/celltypist-model.js`; the words of a prediction, `app/compute/computed-data.js` (`predictionsOf`) and
  `app/state/managers/field/dataset-fields.js` (`predictionOf`). Tests: `numerics-cell-type-model`,
  `compute-validation-celltypist`, `compute-library-inputs-contract`, `library-contract`; browser
  `compute-prediction.spec`, `compute-first-class-clustering.spec`.
- **What binds it.** A model holds only on the values it was trained on: ln(1 + x) of 10,000 counts a cell over all
  genes. And a model names every cell, also one of a type it never saw, so the page says that a label is a prediction, how sure it
  is, and why.
- **Numbers now.** 11,769 PBMCs with `Immune_All_Low`: every label, second choice and vote is CellTypist 1.7.1's, each
  confidence within 2e-7. About 1 s once read; 560,646 cells take 33 s, nearly all of it reading.
- **Related.** A library file as an input: {doc}`19_clustering_and_scores`. A pass over some genes: {doc}`07_matrix_pass`. What a method computes first: {doc}`11_run_queue_and_price`.

(compute-record-prediction)=
## Cell type prediction: the values, the scores, the vote, the reasons, the words

### What it does now

A run is a chain of up to six steps (`kernels/celltypist.js` `stepsOf`).

1. **Before**, the whole matrix is read once where something of every gene is needed: of counts with no stored totals, each
   cell's (`matrix-totals`); of logged values, what they were logged from (`logged-totals`), which decides how the next step
   reads them, so the chain is in two parts.
2. **The model** (`linear-model`) reads the model's genes alone. A score is the sum over genes of (value − mean) / scale ×
   weight, a scaled value cut at 10. The program starts from the score an all-zero cell has and adds the entries. It answers each cell's
   best and second type, their scores and confidences, on request every probability or the types above a threshold, and
   for each cluster the mean scaled value of every gene.
3. **The labels of several types** (`label-sets`, probability match only) are numbered in the order of their names.
4. **The vote** (`cluster-vote`): the label most cells of a cluster have, a tie by the order of the names.
5. **The reasons** (`vote-reasons`): the ten genes that add most to the first type over the second.
6. **Again** (the voted label's confidence only): the model a second time, asked for one type a cell.

**The model** is an input of kind `library`. `place` lays its genes over the matrix's; it `selects` them, so the pass holds
those genes alone, and asks for `orthologs`. **The clusters** are a labeling whose Automatic is `own`: Leiden's action
makes them first on the mapped graph at CellTypist's resolution, under the name `over_clustering`, and they stay. Those of a file
are read where its record says the same resolution and seed, or it has none (`resolve.js` `ownClustersOf`).

**It writes** three columns under CellTypist's names, two beside them, two tables and a record. An output says of itself
that its values are a model's (`predicts`) and from which value they are sure (`sureFrom`).

### Decisions and why

- **The values are decided by the matrix, not by the display.** Of the PBMCs below, labels that stay the same on
  other values: scanpy's default target (the median cell) 95.9 %, raw counts 77.9 %, 1,000,000 a cell 75.8 %. So counts are normalized to 10,000
  whatever the Expression values say (`ownTarget`: the form offers no target beside it), and logged values of one other total are
  rescaled, which is exact. CellTypist warns and goes on.
- **Logged values whose totals differ are read as they are**, with a note. They come from genes cut after normalizing,
  and no arithmetic brings the cut genes back.
- **Nothing is refused for how few genes there are.** The labels degrade slowly, and no share is the one where they stop
  being of use. The confidence alone does not say it (counts of selected genes keep it up, below), so under half of the
  model's genes the share stands under the legend's title and in the result's note. No gene at all is refused.
- **The vote is on by default**, where CellTypist's is off: single cells' labels are noisy, and both are written.
- **The runner-up and the genes are not CellTypist's.** The score is a sum, so what a gene adds to one type over another
  is a number of its own and nothing is estimated. A person who sees marker genes behind a label can judge it.
- **A gene that speaks by its absence is named apart** (`low_genes`, `mean_z`, *low* on its bar). A weight below 0 times a mean below
  0 adds as much as two above. Of the PBMCs below, *CD8B* and *CD8A* are the first two genes behind the helper T cells of two
  clusters, and seven of the ten behind the cluster of the lowest confidence are ribosomal genes it has little of: from one list, an
  agent called that cluster rich in them.
- **The words on the page stay until a person changes a label.** A prediction that looks like an annotation is the risk of
  this method. Renaming or merging a label is the sign that somebody looked, so the line then goes (`predictionOf`
  compares the shown categories with those written). Recoloring or hiding one is no such sign.
- **A name of the method's own that a person has taken is refused**, never overwritten: an `over_clustering` in the file that
  is no labeling (`own-name-taken`), or whose record says another resolution or seed (`stored-made-differently`, as of a
  file's neighbors), is one to name under Vote within or to rename. Clusters of 3,000 cells at resolution 5, saved, are not
  the ones 30,000 cells are voted within. With no record they are read: CellTypist writes its own clusters without one. The
  iterations are not compared: scanpy, and so CellTypist, runs until nothing changes, and either's clusters are as fine.
- **Of two genes of a model that are one gene of the data, the one named as the data names it counts**, else the first in the
  file: one rule with a network's weights (`data/library/same-gene.js`). CellTypist matches exact names, so it is the one whose
  weights it reads. Some models list a gene under its name of today and an earlier one: over the genes of today, 119 pairs in
  the 58 models of the library meet so, and in 66 of them, in 13 models, the earlier name stands first (`AIM1` before `CRYBG1`:
  38 in the yolk sac model, 12 in the one of mouse dendritic cells). *Weighed against:* the first in the file whatever its name,
  which gives those genes the weights, means and scales of another name; adding the two, which counts one value twice.
- **A chain is cut before a file that is not here.** How large a model is laid out follows from its file. When an earlier step of
  the same run goes first, the chain that reads the file is laid out after its download (`price.js` `chainSplit`).
- **The confidence is not called a probability.** Each type is scored alone against the rest, so a cell's do not add up to
  1, and 0.9 is no nine in ten.
- **A CSV of a field holds the labels alone.** Its columns are read by programs; the record in `uns` and the step in the
  history name the model.

### Measurements that justify it

- **Validation** against CellTypist 1.7.1, the model's genes matched as the page matches them (`uns` names those it lacks):

  | Data, `Immune_All_Low` | Labels, second choices, votes | Confidence, largest difference |
  | --- | --- | --- |
  | 11,769 PBMCs, counts, voted in 20 clusters of the file | all equal | 1.4e-7 |
  | the same, voted in the 115 fine clusters the page made | all equal | 1.4e-7 |
  | the same as ln(1 + x) of 10,000, read by genes | all equal | 3.0e-8 |
  | the same as ln(1 + x) of 6,521 (the median), read by cells, rescaled | all equal | 2.2e-7 |

  The sums themselves are within 1e-12 (`numerics-cell-type-model`); a confidence is stored as a 32-bit number.
- **What finding a gene by its Ensembl id is worth.** That file names 117 of the model's genes by id alone. CellTypist, by name,
  uses 5,727 of the 6,639 and the page 5,844; 209 of the 11,769 cells then have another label, and every vote is the same.
- **Genes the data lacks**, by CellTypist 1.7.1 itself on the same PBMCs, against its labels with every gene (5,727 of the model's
  6,639). Three draws where genes are left out at random; *sure* is a confidence of 0.5 or more:

  | What is left | Of the model's genes | `Immune_All_Low`: same label, median confidence, sure of another label | `Immune_All_High`: the same |
  | --- | --- | --- | --- |
  | 20 % left out at random | 69 % | 94 %, 0.88 to 0.89, 0.4 to 0.7 % of the cells | 99 %, 1.00, 0.2 to 0.5 % |
  | 50 % | 43 % | 84 to 88 %, 0.09 to 0.19, under 0.1 % | 97 to 98 %, 0.90 to 0.91, 0.1 to 0.2 % |
  | 80 % | 17 % | 54 to 75 %, 0.01, none | 64 to 87 %, 0.10 to 0.18, under 0.5 % |
  | 2,000 selected genes, normalized before the cut | 13 % | 86 %, 0.10, 0.2 % | 79 %, 0.80, 1.6 % |
  | counts of 2,000 selected genes alone | 13 % | 74 %, 0.40, 4.9 % | 89 %, 0.61, 4.4 % |
  | counts of 5,000 selected genes alone | 27 % | 82 %, 0.90, 6.0 % | 97 %, 1.00, 1.8 % |

  A missing gene takes its part out of every type's score and leaves the intercepts, which are below 0, so confidence falls with the
  labels. **Counts of selected genes alone are the exception**: a cell scaled to 10,000 over few genes has high values, and the
  confidence stays up. CellTypist says how many genes it used, warns of values that do not add up to 10,000, and so says nothing of that
  last case. The page says the share of the model's genes under the legend's title and in the result's note below half (`predicts`' `limit`),
  and takes the totals a file stores where genes were left out of it. On 20,000 cells of a developing lung whose file holds counts of 8,192
  selected genes, 36 % of those of `Cells_Fetal_Lung`, 41 % of the labels are sure, and the common ones among them are
  of the lineage the study gives those cells.
- **The page**, Chromium on eight cores of an EPYC 9745 (six workers). Each cell gives the run with shared memory, then with buffers
  handed over. The first run of a page, which also fetches the model and starts its workers, takes 1 to 6 s more and is not in the table.

  | Data | Run | Time, s | Priced, s | Memory counted, MB |
  | --- | --- | --- | --- | --- |
  | 11,769 PBMCs, counts | vote in the file's 20 clusters | 0.9 (1.2) | 6.9 (6.5) | 280 (442) |
  |  | the same, confidence of the voted label | 1.9 (2.2) | 7.2 (7.4) | 332 (480) |
  |  | the same, every probability | 1.3 (1.8) | 6.3 (6.2) | 289 (483) |
  |  | fine clusters made first, 115 | 1.9 (2.2) | 6.5 (6.4) | 289 (509) |
  |  | types above 0.5, voted in those | 1.3 (1.5) | 6.3 (6.2) | 306 (511) |
  | 71,650 cells of a lung, counts | vote in the file's 42 clusters | 0.6 (0.8) | 1.2 (1.4) | 310 (425) |
  |  | the same, confidence of the voted label | 1.2 (1.4) | 1.1 (1.4) | 338 (439) |
  |  | the same, every probability | 1.1 (1.2) | 1.1 (1.3) | 366 (673) |
  |  | fine clusters made first, 494 | 2.4 (2.5) | 2.1 (2.2) | 324 (527) |
  |  | types above 0.5, voted in those | 1.3 (1.5) | 0.8 (0.9) | 326 (561) |
  | 560,646 cells of an immune system, counts | vote in the file's 16 clusters | 33 (35) | 34 (36) | 792 (1,115) |
  |  | the same, confidence of the voted label | 45 (47) | 47 (58) | 1,705 (2,016) |
  |  | the same, every probability | 35 (37) | 37 (39) | 1,229 (3,056) |
  |  | fine clusters made first, 353 | 44 (46) | 41 (42) | 1,089 (1,649) |
  |  | types above 0.5, voted in those | 34 (37) | 34 (36) | 817 (1,254) |

  The confidence of the voted label reads the matrix twice; on the 560,646 cells the run holds it packed and downloads it once.
  The PBMCs' price counts their 195 MB as downloaded again: a price keeps what the fetched bytes may take beside a run that
  holds half the page's memory (`matrix-pass.js` `keptBesideRunBytes`), and this run holds far less.
  No frame of a run after the page's first is longer than 70 ms. The lung and the immune system are shown with the genes their
  files hold, 28 % and 26 % of the model's.
- **Rates**: from those runs' phases at the most cells, ns per count per worker (each program's `rates`).

### Known limits and open items

- **A type the model never saw cannot be told.** Low confidence, a split vote and genes that do not fit are signs, not tests.
- **No file of a million cells was run.** The largest is 560,646 cells.
- Counts of selected genes alone cannot be told from counts of a small panel, so their confidence is not corrected; the page says how few genes it read.
- The first run on a logged matrix is priced low: how many of its entries are of the model's genes is known once read.
- CellTypist's own fine clusters come from its own neighbor graph and Leiden draws; ours differ as two Leiden runs do.
- Training a model and converting one to another organism are not offered; orthologs do the second for one-to-one genes.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The method | `app/compute/methods/celltypist.js`, `kernels/celltypist.js` | `compute-validation-celltypist`, `compute-methods-contract`; browser `compute-prediction.spec` |
| The numbers | `numerics/programs/linear-model.js` and the four beside it | `numerics-cell-type-model`, `numerics-programs` |
| A model's file and its genes | `data/library/celltypist-model.js`, `library-genes.js`, `same-gene.js`, `app/compute/library-inputs.js` | `library-contract`, `compute-library-inputs-contract` |
| Clusters made for its own vote | `makes.sets` of its input, `app/compute/resolve.js`, `candidates.js` | `compute-library-inputs-contract`, `compute-run-contract` |
| The words of a prediction | `computed-data.js` `predictionsOf`, `dataset-fields.js` `predictionOf`, `names.js` `predictedTitle`; the legend, the card, the figure | browser `compute-prediction.spec` |
| The references | `scripts/generate-celltypist-reference.py`, `generate-clustering-fixtures.py` (a stored vote and its table) | |
