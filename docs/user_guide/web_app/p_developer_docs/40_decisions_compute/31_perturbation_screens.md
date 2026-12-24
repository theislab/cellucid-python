# Decision record: Compute, perturbation screens (perturbation strength, perturbed cells)

## At a glance

- **What it is.** The questions a perturbation screen asks, in the browser: how strongly each knockout, guide or compound
  moved its cells (the energy distance to the control's cells and its permutation test, pertpy's `DistanceTest`), and which
  of the cells that carry a guide are perturbed (Mixscape, pertpy's `Mixscape`).
- **Where it lives.** `edistance.js` and `mixscape.js` in `app/compute/methods/` and `app/compute/kernels/`; what every
  method of a screen shares, `app/compute/kernels/screen.js` and `CONTROL_OPTION` in `app/compute/methods/shared.js`; the
  control found by its name, `app/utils/field-roles.js` and `app/compute/candidates.js` (`automaticControl`);
  `pair-distances`, `screen-cells`, `changed-genes`, `nearest-references` and `mixture-classes` in `numerics/programs/`.
  Tests: `numerics-perturbation`, `compute-validation-edistance`, `compute-validation-mixscape`,
  `compute-resolve-contract`; browser `compute-perturbation.spec`, `compute-first-class-perturbation.spec`.
- **What binds it.** The cells are the unit of every test here, never the donors or the replicates, and each text says so. A
  distance of few cells is larger by chance alone, so a bar is never shown without what the test said of it.
- **Numbers now.** 20,729 cells of 25 targets (Papalexi et al. 2021), 50 components: each distance within 5e-8 of pertpy
  1.4.0's, the same 16 targets at an adjusted p under 0.05 with 10,000 permutations. Mixscape: the same changed genes of all
  25 targets, and every cell the class pertpy gives it with exact neighbors and a start from the groups' means.
- **Related.** A field's role by its name: {doc}`01_methods_and_registry`. A test on neighborhoods of cells between
  conditions: {doc}`20_quality_and_graph_tools`. What a method computes first: {doc}`11_run_queue_and_price`.

(compute-record-perturbation)=
## Perturbation strength: the control, the distance, the null, the result

### What it does now

**One option names the screen**: `control`, a field and one or more of its categories, merged into one control. Every other
category that holds a cell is a perturbation. Left to Automatic it is the best field by name that has a category named like a
control, with every category so named (`controlCategories`); the row says which, the step's outcome keeps it
(`resolved.control`), and a dataset with none refuses with what to choose (`needs-control`).

A run is one program, `pair-distances`:

1. **Collect** the latent rows of the control and of each perturbation side by side, leaving out a row that is not finite.
2. **Measure** every pair of the control with itself and with each perturbation, and of each perturbation with itself.
3. **Draw**: for each permutation, one random order of the control's cells is read as growing prefixes, and gives the distance
   of a prefix of every size to the cells left, all at once. Each perturbation is compared with the prefix of its size.
4. **Finish**: p, Benjamini and Hochberg over the perturbations, the farthest first.

The codes are counted before the chain is laid out (`sizedBy`), so a price knows the pairs. It writes a data frame
(`uns['edistance']`) and how it was made (`uns['edistance_params']`).

### Decisions and why

- **One null for every perturbation.** Under the hypothesis a perturbation's cells are the control's, so what it is compared
  with is a draw of the control's own cells. pertpy deals each perturbation and the control out anew, which costs every pair
  of the two in every permutation and grows with the perturbations. One order of the control costs the pairs of its longest
  prefix, whatever the number of perturbations.
- **A distance is compared in units of its size.** Two samples of `n` and `m` cells of one law lie apart by a distance whose
  mean goes as `1/n + 1/m`. Divided by it the law no longer depends on the sizes, so a draw against the control's other cells
  speaks for a perturbation against all of them.
- **A prefix ends at half the control and at 4,096 cells.** Past half the draw is the smaller side. Past 4,096 the divided law
  no longer changes by what permutations can tell, and a permutation costs the square of the prefix.
- **p counts the observed cells as one more permutation**, so none is 0. The notes say when the permutations are too few for
  one perturbation alone to pass after the adjustment, and how many to take. More are not taken silently: they cost time.
- **The distances keep pertpy's own bias**: a cell is paired with itself, which draws a small group's distance up. The number
  is the published one, and the test counts the size in.
- **Several categories may be the control.** Libraries name their non-targeting guides one by one (`NTg1`, `NTg2`), and one of
  them alone is too few cells.
- **No option for replicates here.** A permutation within replicates asks another question than the distance's height answers.
  The guide says to look at each replicate through Cells.
- **Bars the test does not tell from the control are gray and stay**: a screen's reader looks for the target that did not
  work. Past 40 perturbations the plot draws the farthest 40, and any that are asked for; the table has all.
- *Weighed against:* pertpy's own scheme (the pairs of a permutation times the perturbations); distances compared undivided
  (half the control against its other half lies farther apart by chance than a perturbation of that size does from all of it, so
  the p of a large perturbation comes out too large); distances to centroids (cheap,
  but a perturbation that only spreads its cells is lost); Holm and Šidák's adjustment (pertpy's default, which controls the
  chance of any false one; a screen asks for a list).

### Measurements that justify it

- **Against pertpy 1.4.0**, Papalexi et al. (2021), 20,729 cells, 25 targets and `NT` (2,386 cells), 50 components:

  | Permutations | Distance, largest relative difference | p, largest difference | Adjusted p under 0.05, here and pertpy |
  | --- | --- | --- | --- |
  | 1,000 | 5.2e-8 | 0.015 | 17 and 16 |
  | 10,000 | 5.2e-8 | 0.011 | 16 and 16, the same |
- **The divided law and the size.** 4,000 draws of a made pool of 24,000 cells in 50 columns, each read at nine sizes: the share
  of the draws that lie over the threshold 8,192 cells give at 0.05 is 0.044 to 0.052 at every size from 10 cells up (0.005 is
  chance), and 0.043 at 3 cells, so the test errs to the safe side there.
- **Time and memory against pertpy**, the same cells on eight cores of an EPYC 9745. pertpy: 1.4 s for the distances, 9.7 s for
  the test with 1,000 permutations and 84 s with 10,000, 3.2 GiB at its peak.

- **The page**, Chromium on eight cores of an EPYC 9745 (six workers): Papalexi et al. (2021), then made screens of 50
  components. Each cell gives the run with shared memory, then with buffers handed over.

  | Cells, perturbations, control's cells | Permutations | Time, s | Priced, s | Memory counted, MB |
  | --- | --- | --- | --- | --- |
  | 20,729, 25, 2,386 | 1,000 | 2.8 (2.8) | 2.3 (2.5) | 28 (89) |
  |  | 10,000 | 20.1 (20.5) | 22.6 (23.2) | 28 (89) |
  | 100,000, 200, 8,000 | 1,000 | 3.2 (2.9) | 2.6 (2.8) | 120 (368) |
  |  | 10,000 | 4.6 (5.4) | 5.2 (5.9) | 120 (368) |
  | 1,000,000, 2,000, 50,000 | 1,000 | 112 (114) | 127 (132) | 608 (2,965) |
  |  | 10,000 | 110 (115) | 113 (117) | 608 (2,965) |

  No frame of a run is longer than 34 ms. At a million cells the time is the pairs of every cell with every cell of the control,
  50 billion; the permutations are 2 s of it. Handed over, each worker holds the latent space.

### Known limits and open items

- **The cells of one replicate can pass for an effect.** Nothing here models the replicates.
- A few perturbations of 100,000 cells each make the pairs grow with their square; the price says so before the run.
- A screen of many guides in each cell has no one category a cell, and does not fit.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The control: the option, its Automatic, its refusals | `methods/shared.js` `CONTROL_OPTION`, `SCREEN_REFUSALS`; `candidates.js` `automaticControl`; `field-roles.js` | `field-roles`, `compute-resolve-contract`, `analysis-options-schema-contract`; browser `compute-perturbation.spec` |
| The distances and the test | `numerics/programs/pair-distances.js`, `kernels/edistance.js` | `numerics-perturbation`, `compute-validation-edistance`, `numerics-programs` |
| The plot and its table | `app/compute/diagnostics.js` `perturbation-strength` | `compute-diagnostics-contract`; browser `compute-first-class-perturbation.spec` |
| The references | `scripts/generate-perturbation-reference.py`, `generate-perturbation-fixtures.py` | |

(compute-record-mixscape)=
## Perturbed cells: the neighbors, the genes, the classes

### What it does now

The control is the one option of every method of a screen; the replicates are a field, the sample's by its name when left to
Automatic, or none. A run is a chain in two parts:

1. **Cells** (`screen-cells`): which cells are compared, the control's or a perturbation's, each of one replicate; what is left
   out is counted by its reason.
2. **Genes** (`changed-genes`): the Wilcoxon test of every gene of every perturbation against the control, as scanpy's
   `rank_genes_groups` with a reference gives it, a pass over the whole matrix. A gene is changed at an adjusted p under
   `pval_cutoff` and a log2 fold change of `logfc_threshold` or more either way.
3. **Neighbors** (`nearest-references`): of the control's cells and of the perturbations that change enough genes, each cell's
   20 nearest of the control in its replicate.
4. **Classes** (`mixture-classes`): one more pass, of the changed genes alone. The signature of a cell in a gene (what its
   neighbors hold on average before the log, logged, less what it holds), the scores along the direction from the control to
   the perturbed, and the two normal distributions, the control's fixed; again with the cells found until none changes.

How many perturbations change genes sizes the second part, so it is laid out after the first (`chain.js`, `second`), and the
price before a run says "up to". It writes the class, the class without the perturbation, the chance, a table of the
perturbations and how it was made.

### Decisions and why

- **Every cell of the control is compared**, in place of an approximate search. The control is a small part of a screen, so
  the pairs are few beside the matrix's entries, and the neighbors are the ones the paper means.
- **The fit starts from the two groups' own means.** pertpy starts two centers at two cells it draws. A draw can settle on
  another answer: of Papalexi et al. (2021) with exact neighbors, MYC (76 changed genes) has every cell perturbed by seeds 0
  and 2 and none by seed 1, and none from the means. A start from what is known, the control's mean and the perturbation's,
  draws nothing, needs no seed, and gives the same classes at every run.
- **The signature is made for the changed genes alone.** pertpy makes it for every gene of every cell, a dense matrix of the
  screen. The classes read none of the others.
- **The control's values are ordered once a gene**, and each perturbation's cells placed among them: the test costs the
  matrix's entries, not the control's cells once for every perturbation.
- **A cell that is not perturbed keeps its perturbation's name** (`STAT1 NP`). pertpy writes plain `NP` where fewer than
  `min_de_genes` cells stay perturbed, which mixes the cells of several targets in one category.
- **The chance's column is always `mixscape_class_p_ko`**, whatever a perturbed cell is called, so code that reads it need not
  know the label.
- **A perturbation that changes too few genes is an answer, not an error**: its cells are not perturbed at a chance of 0, and
  its row says how many genes it changes. The result says how many such there are and why.
- **The table holds perturbations, not cells.** pertpy keeps each cell's score in `uns['mixscape']`; the classes and the
  chance already say it by cell, and a screen is read by perturbation.
- **A replicate with fewer than two cells of the control compares nothing**, and its cells have no class: with none there is
  no neighbor, and one has no spread. Compared with another replicate's they would carry what the option is there to take out.
- **The perturbed cells are chosen by the genes they change**, so the texts say that a test of them against the control ranks
  genes and does not weigh them.
- *Weighed against:* neighborhoods, as Milo's, in place of single cells (another question); the search of the neighbors graph
  tool (its lists are of all cells, the control's among them too few); a matrix of signatures as a layer (dense, the size of
  the dataset many times over, and read by nothing here).

### Measurements that justify it

- **Against pertpy 1.4.0**, Papalexi et al. (2021), 20,729 cells, 18,649 genes, 25 targets, three replicates, the neighbors
  of each replicate. The genes of every target are the same, gene by gene. The cells of the targets with the same class:

  | Compared | Cells alike |
  | --- | --- |
  | Here and pertpy, seed 0 | 99.89 % |
  | Here and pertpy, seed 1 | 99.60 % |
  | pertpy's seeds 0 and 1 | 99.59 % |
  | Here and pertpy with exact neighbors and a start from the groups' means | 100 %, every chance within 5e-7 |
- **On the tests' cut** (2,000 cells, 1,200 genes) every class equals that of pertpy with exact neighbors and a start from the
  means, whole, by the neighbors of each replicate and by the classes of each, and every chance lies within 1e-4.
- **Time and memory against pertpy**, the whole screen: pertpy takes 73 s for the signature the first time and 13 s once
  compiled, 46 to 56 s for the classes, and 12.8 GiB at its peak, on eight cores of an EPYC 9745. In the page, on
  six workers of the same eight cores, the method takes 12.6 s the first time, which reads the file, and 4.7 s then, with
  570 MB counted; its chain takes 21 s on one thread.
- **The programs**, eight threads of an EPYC 9745, 100,000 cells, 5,000 genes, 84 million entries, 200 targets, 8,000 cells of
  the control, three replicates with their own classes (450 groups that change 59,460 genes together); shared memory, then
  buffers handed over:

  | Program | Read by cells, s | Read by genes, s |
  | --- | --- | --- |
  | `screen-cells` | 0.01 (0.01) | 0.01 (0.01) |
  | `changed-genes` | 2.32 (3.54) | 1.58 (1.89) |
  | `nearest-references` | 0.39 (0.40) | 0.39 (0.38) |
  | `mixture-classes` | 1.58 (2.33) | 1.92 (1.73) |

- **The page**, Chromium on eight cores of an EPYC 9745 (six workers), the made screens of 5,000 genes and three replicates, 40 %
  of whose perturbations work; the store is read from the machine's own disk. Each cell gives the run with shared memory, then
  with buffers handed over. A first run is priced before the browser was measured.

  | Cells, perturbations, control's cells | Run | Time, s | Priced, s | Memory counted, MB |
  | --- | --- | --- | --- | --- |
  | 100,000, 200, 8,000 | the first, which reads the file | 9.9 (10.2) | 8.1 (8.5) | 552 (745) |
  |  | the second | 4.3 (4.5) | 4.9 (5.1) | 552 (745) |
  | 1,000,000, 2,000, 50,000 | the first | 151 (156) | 79 (82) | 2,973 (4,457) |
  |  | the second | 144 (158) | 142 | 2,973 (4,457) |

  No frame is longer than 50 ms. Of the 200 perturbations 80 work, and 80 are found to have perturbed cells; of the 2,000,
  800 and 800. At a million cells the matrix is not held, and reading it twice from the store is over half of the time; the gang's
  programs take 65 s, the changed genes 41 s of them.

### Known limits and open items

- **One guide a cell.** A screen of many guides in each cell has no one category a cell, and does not fit.
- **The neighbors cost the control's cells times the cells compared.** A control of several hundred thousand cells makes them
  the longest step; the price says so before the run.
- **The second pass reads the genes no perturbation changes too**: a pass is cut before the run knows which change.
- **A small perturbation is not told.** The genes are found by a test over all its cells, so few cells, or few of them
  perturbed, change too few genes for Mixscape to begin.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The words, the options, the code a run shows | `methods/mixscape.js` | `compute-methods-contract`, `compute-method-lines-contract` |
| The chain, what is written, its refusals | `kernels/mixscape.js`, `kernels/screen.js` | `compute-validation-mixscape`, `compute-awkward-data` |
| The four programs | `numerics/programs/screen-cells.js`, `changed-genes.js`, `nearest-references.js`, `mixture-classes.js`; the test's own arithmetic `numerics/rank-test.js` | `numerics-perturbation`, `numerics-programs` |
| The plot and its table | `app/compute/diagnostics.js` `perturbed-cells` | `compute-diagnostics-contract`; browser `compute-first-class-perturbation.spec` |
| The references | `scripts/generate-perturbation-reference.py`, `generate-perturbation-fixtures.py` | |
